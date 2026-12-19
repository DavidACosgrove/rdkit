//
// Copyright (C) David Cosgrove 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <iterator>
#include <ranges>
#include <string>
#include <vector>

#include <boost/unordered/unordered_flat_map.hpp>
#include <boost/unordered/unordered_flat_set.hpp>

#include "GraphMol/FileParsers/MolWriters.h"
#include "GraphMol/GaussianShape/GaussianShape.h"
#include "GraphMol/MolTransforms/MolTransforms.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthon.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthonsGrid.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearch_details.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceShapeSearcher2.h"

namespace RDKit {
namespace SynthonSpaceSearch {

// Tolerance for close dummy/attachment atoms. 2/3 A, squared.
constexpr double clusterThreshold = 0.5;
constexpr double mergeTolerance = 1.5;
constexpr double gridSpacing = 0.5;

SynthonSpaceShapeSearcher2::SynthonSpaceShapeSearcher2(
    const ROMol &query, const SynthonSpaceSearchParams &params,
    SynthonSpace *space)
    : SynthonSpaceShapeSearcher(query, params, space) {}

namespace {
void findDummyAtoms(const GaussianShape::ShapeInput &shape,
                    std::array<unsigned int, 4> &dummyAtomNums,
                    unsigned int &numDummyAtoms,
                    std::array<unsigned int, 4> &dummyIsotopeNums,
                    std::array<unsigned int, 4> &dummyAttachAtoms) {
  auto shapeMol = shape.shapeToMol();
  numDummyAtoms = 0;
  for (const auto &atom : shapeMol->atoms()) {
    if (atom->getAtomicNum() == 0) {
      dummyAtomNums[numDummyAtoms] = atom->getIdx();
      dummyIsotopeNums[numDummyAtoms] = atom->getIsotope();
      for (const auto nbr : shapeMol->atomNeighbors(atom)) {
        // There should only be 1 neighbour
        dummyAttachAtoms[numDummyAtoms] = nbr->getIdx();
      }
      numDummyAtoms++;
    }
  }
}

double squareDist(const double *p1, const double *p2) {
  return (p1[0] - p2[0]) * (p1[0] - p2[0]) + (p1[1] - p2[1]) * (p1[1] - p2[1]) +
         (p1[2] - p2[2]) * (p1[2] - p2[2]);
}

double meanSquareDistance(const details::OverlaidSynthon &ov1,
                          const details::OverlaidSynthon &ov2) {
  double sqDist = 0.0;
  const auto &kdCds = ov1.dummyCoords.data();
  const auto &kaCds = ov1.attachCoords.data();
  const auto &ldCds = ov2.dummyCoords.data();
  const auto &laCds = ov2.attachCoords.data();
  for (unsigned int m = 0, n = 0; m < ov1.synthon->getNumDummies();
       ++m, n += 3) {
    sqDist += squareDist(ldCds + n, kdCds + n);
    sqDist += squareDist(laCds + n, kaCds + n);
  }
  const auto &dCent = ov1.centroid.data();
  const auto &lCent = ov2.centroid.data();
  sqDist += squareDist(dCent, lCent);
  sqDist /= static_cast<double>(1 + 2 * ov1.synthon->getNumDummies());
  return sqDist;
}

std::vector<std::vector<size_t>> clusterOverlayDummyAtoms(
    std::vector<std::unique_ptr<details::OverlaidSynthon>> &allOvDetails,
    double clusterThreshold) {
  std::vector<std::vector<size_t>> dummyClusters(1, std::vector<size_t>(1, 0));
  for (size_t k = 1; k < allOvDetails.size(); ++k) {
    bool droppedIt = false;
    for (size_t l = 0; l < dummyClusters.size(); ++l) {
      double sqDist = meanSquareDistance(
          *allOvDetails[dummyClusters[l].front()], *allOvDetails[k]);
      if (sqDist < clusterThreshold) {
        droppedIt = true;
        dummyClusters[l].push_back(k);
      }
      if (droppedIt) {
        break;
      }
    }
    if (!droppedIt) {
      dummyClusters.push_back(std::vector<size_t>(1, k));
    }
  }
  std::ranges::sort(dummyClusters, [](const auto &a, const auto &b) -> bool {
    return a.size() > b.size();
  });
  // std::cout << "Number of dummy clusters : " << dummyClusters.size() << "
  // from "
  //           << allOvDetails.size()
  //           << " total sizes : " << dummyClusters.front().size() << " to "
  //           << dummyClusters.back().size() << std::endl;
  return dummyClusters;
}

void pruneOverlaidSynthons(
    std::vector<std::unique_ptr<details::OverlaidSynthon>> &allOvDetails) {
  // Sort them in descending score order so that the best scoring overlays are
  // always at the start of a cluster.
  std::ranges::sort(allOvDetails, [](const auto &a, const auto &b) -> bool {
    return a->score > b->score;
  });
  auto dummyClusters = clusterOverlayDummyAtoms(allOvDetails, clusterThreshold);
  std::vector<std::unique_ptr<details::OverlaidSynthon>> tmpAllOvDetails;
  for (const auto &cluster : dummyClusters) {
    tmpAllOvDetails.emplace_back(std::move(allOvDetails[cluster.front()]));
  }
  allOvDetails = std::move(tmpAllOvDetails);
}

void addOverlaidSynthonsToGrids(
    std::vector<std::unique_ptr<details::OverlaidSynthon>> &allOvDetails,
    details::OverlaidSynthonsGrid &dummyGrid) {
  for (const auto &od : allOvDetails) {
    dummyGrid.addSynthon(od.get());
  }
}

// Check that the dummy atoms and associated attachment atoms are
// all within required proximity to each other.
bool checkSynthonAttachmentsForProximity(
    const boost::container::small_vector<const details::OverlaidSynthon *,
                                         MAX_CONNECTOR_NUM> &possHitSynthons,
    double tolerance) {
  for (const auto &possSynth1 : possHitSynthons) {
    for (const auto &possSynth2 : possHitSynthons) {
      if (possSynth2 == possSynth1) {
        continue;
      }
      for (unsigned int i = 0; i < possSynth1->synthon->getNumDummies(); ++i) {
        for (unsigned int j = 0; j < possSynth2->synthon->getNumDummies();
             ++j) {
          if (possSynth1->dummyIsotopeNums[i] ==
              possSynth2->dummyIsotopeNums[j]) {
            if (squareDist(possSynth1->dummyCoords.data() + 3 * i,
                           possSynth2->attachCoords.data() + 3 * j) >=
                    tolerance ||
                squareDist(possSynth1->attachCoords.data() + 3 * i,
                           possSynth2->dummyCoords.data() + 3 * j) >=
                    tolerance) {
              return false;
            }
          }
        }
      }
    }
  }
  return true;
}

// Returns an empty pointer if there isn't a valid hit in possHitSynthons.
void buildPossibleHit(
    boost::container::small_vector<const details::OverlaidSynthon *,
                                   MAX_CONNECTOR_NUM> &possHitSynthons,
    const std::shared_ptr<SynthonSet> &reaction,
    std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  // std::cout << "build possible hit for :: ";
  // for (const auto &ps : possHitSynthons) {
  //   std::cout << ps << " : ";
  // }
  // std::cout << std::endl;
  // Not all dummy atom positions will necessarily have been checked, e.g.
  // in multi-dentate synthons in rings.
  if (!checkSynthonAttachmentsForProximity(possHitSynthons, mergeTolerance)) {
    return;
  }

  // It's a lot easier if the synthons are consistently ordered.
  std::ranges::sort(possHitSynthons, [](const auto &a, const auto &b) -> bool {
    return a->synthonSetNum < b->synthonSetNum;
  });
  boost::container::small_vector<std::unique_ptr<ROMol>, MAX_CONNECTOR_NUM>
      prodBits;
  std::vector<const ROMol *> prodBitsPtrs;
  std::vector<const std::string *> synthNames;
  double totScore = 0.0;
  const auto &synthons = reaction->getSynthons();
  // std::cout << "This poss hit : ";
  for (const auto &possSynth : possHitSynthons) {
    auto synthMol = possSynth->getOverlaidSynthonMol();
    // std::cout << possSynth << " : ";
    prodBitsPtrs.emplace_back(synthMol.get());
    prodBits.emplace_back(std::move(synthMol));
    synthNames.push_back(
        &synthons[possSynth->synthonSetNum][possSynth->synthonNum].first);
    totScore += possSynth->score;
  }
  // std::cout << std::endl;
  // If a synthon has more than 1 dummy atom it will appear in the grid more
  // than once so only keep one instance of each combination.
  auto prodName = details::buildProductName(reaction->getId(), synthNames);
  bool foundIt = false;
  for (const auto &ps : possHits) {
    if (ps->ovSynthons == possHitSynthons) {
      foundIt = true;
      break;
    }
  }
  if (!foundIt) {
    auto newHit = std::make_unique<PossibleHit>(
        std::move(prodBits), possHitSynthons, prodName, totScore,
        &(reaction->getId()), synthNames);
    possHits.push_back(std::move(newHit));
  }
}

// Expand the possible hits in possHitSynths
void buildHitsFromSynthons(
    boost::container::small_vector<const details::OverlaidSynthon *,
                                   MAX_CONNECTOR_NUM> &possHitSynths,
    const details::OverlaidSynthonsGrid &dummyGrid, size_t numSynthonSets,
    const GaussianShape::ShapeInput &queryShape,
    const std::shared_ptr<SynthonSet> &reaction,
    const SynthonSpaceSearchParams &params,
    std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  const auto &ovSynth = *possHitSynths.back();
  // std::cout << "buildHitsFromSynthons : " << possHitSynths.size() << " :: ";
  // for (const auto &ps : possHitSynths) {
  //   std::cout << ps << " : ";
  // }
  // std::cout << std::endl;
  boost::dynamic_bitset<> doneSynthSets(MAX_CONNECTOR_NUM + 1);
  for (const auto &ov : possHitSynths) {
    doneSynthSets.set(ov->synthonSetNum);
  }

  for (unsigned int i = 0; i < ovSynth.synthon->getNumDummies(); ++i) {
    const auto *attachAtCds = ovSynth.attachCoords.data() + 3 * i;
    const auto isotopeNum = ovSynth.dummyIsotopeNums[i];
    const auto attachGridPt = dummyGrid.getGridPointIndex(attachAtCds);
    // std::cout << attachGridPt << std::endl;
    if (attachGridPt == -1) {
      std::cout << "AWOOGA : " << attachGridPt << std::endl;
      continue;
    }
    const auto &attachSynths = dummyGrid.getGridPointContents(
        attachGridPt,
        static_cast<unsigned int>(0.5 + mergeTolerance / gridSpacing));
    // std::cout << attachSynths.size() << " at offset "
    //           << static_cast<unsigned int>(0.5 + mergeTolerance /
    //           gridSpacing)
    //           << std::endl;
    if (!attachSynths.empty()) {
      unsigned int ii = 0;
      for (const auto &attSynths : attachSynths) {
        for (const auto &attachSynth : *attSynths) {
          if (!doneSynthSets[attachSynth->synthonSetNum]) {
            boost::container::small_vector<const details::OverlaidSynthon *,
                                           MAX_CONNECTOR_NUM>
                nextPossHitSynths(possHitSynths);
            for (unsigned int j = 0; j < attachSynth->synthon->getNumDummies();
                 ++j) {
              if (attachSynth->dummyIsotopeNums[j] == isotopeNum) {
                if (squareDist(ovSynth.dummyCoords.data() + 3 * i,
                               attachSynth->attachCoords.data() + 3 * j) <
                        mergeTolerance &&
                    squareDist(ovSynth.attachCoords.data() + 3 * i,
                               attachSynth->dummyCoords.data() + 3 * j) <
                        mergeTolerance) {
                  if (std::ranges::find(nextPossHitSynths, attachSynth) ==
                      nextPossHitSynths.end()) {
                    nextPossHitSynths.push_back(attachSynth);
                  }
                }
              }
            }
            if (nextPossHitSynths.size() == numSynthonSets) {
              buildPossibleHit(nextPossHitSynths, reaction, possHits);
            } else if (nextPossHitSynths.size() > possHitSynths.size()) {
              // std::cout << "recurse for " << ii << std::endl;
              buildHitsFromSynthons(nextPossHitSynths, dummyGrid,
                                    numSynthonSets, queryShape, reaction,
                                    params, possHits);
            }
          }
        }
      }
      ++ii;
    }
  }
}

void buildHits(details::OverlaidSynthonsGrid &dummyGrid, size_t numSynthonSets,
               const GaussianShape::ShapeInput &queryShape,
               const std::shared_ptr<SynthonSet> &reaction,
               const SynthonSpaceSearchParams &params,
               std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  // For every grid point in the dummyGrid.  If there are synthons
  // at that point
  //   For each synthon in set number 0
  //     For each attach atom on the synthon
  //       Find the nearest grid point to that attach atom, and ones
  //       near it
  //         For each synthon on that grid point in synthon set 1
  //         If its matching dummy is close to the attach atom,
  //         AND its attach atom is close to the first synthon's dummy
  //         it's a potential match.
  for (std::uint64_t i = 0; i < dummyGrid.getGridSize(); ++i) {
    const auto &synths0 = dummyGrid.getGridPointContents(i);
    if (!synths0) {
      continue;
    }
    for (size_t j = 0; j < synths0->size(); ++j) {
      const auto synth = (*synths0)[j];
      if (synth->synthonSetNum == 0) {
        boost::container::small_vector<const details::OverlaidSynthon *,
                                       MAX_CONNECTOR_NUM>
            possSynthHit(1, synth);
        buildHitsFromSynthons(possSynthHit, dummyGrid, numSynthonSets,
                              queryShape, reaction, params, possHits);
      }
    }
  }
}

void placeSynthonsOnGrid(
    const std::shared_ptr<SynthonSet> &reaction,
    const std::unique_ptr<SynthonShapeInput> &queryShape,
    std::vector<std::unique_ptr<details::OverlaidSynthon>> &allOvDetails,
    details::OverlaidSynthonsGrid &dummyGrid) {
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAtomNums;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyIsotopeNums;
  unsigned int numDummyAtoms = 0;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAttachAtoms;
  GaussianShape::ShapeOverlayOptions ovOpts;
  ovOpts.startMode = GaussianShape::StartMode::ROTATE_45_FRAGMENT;
  ovOpts.optimMode = GaussianShape::OptimMode::SHAPE_PLUS_COLOR;
  ovOpts.simAlpha = 0.05;
  ovOpts.simBeta = 0.95;

  auto numSynthonSets = reaction->getSynthons().size();
  // std::cout << "Synthon connectors : " << numSynthonSets << " :: ";
  // for (const auto &scp : reaction->getSynthonConnectorPatterns()) {
  //   std::cout << scp << " : ";
  // }
  // std::cout << std::endl;

  for (size_t i = 0; i < numSynthonSets; ++i) {
    const auto synthonSet = reaction->getSynthons()[i];
    for (size_t m = 0; m < synthonSet.size(); ++m) {
      const auto &[synthonName, synthon] = synthonSet[m];
      // if (synthonName != "1-1" && synthonName != "2-2" &&
      //     synthonName != "3-1") {
      //   continue;
      // }
      std::cout << "doing " << i << " : " << synthonName << " : "
                << synthon->getSmiles() << std::endl;
      auto synthShapes = synthon->getShapes().get();
      GaussianShape::ShapeInput synthShapeCp(synthShapes->getShapes());
      std::vector<std::unique_ptr<details::OverlaidSynthon>> theseOvDetails;

      findDummyAtoms(synthShapeCp, dummyAtomNums, numDummyAtoms,
                     dummyIsotopeNums, dummyAttachAtoms);
      for (unsigned int j = 0; j < synthShapeCp.getNumShapes(); ++j) {
        synthShapeCp.setActiveShape(j);
        RDGeom::Transform3D xform;
        // allOvs returns the combo score and transformation for each of
        // the start points that did the 2nd cycle of optimisation.
        std::vector<std::pair<double, RDGeom::Transform3D>> allOvs;
        (void)GaussianShape::AlignShape(queryShape->getShapes(), synthShapeCp,
                                        &xform, ovOpts, &allOvs);
        for (auto &allOv : allOvs) {
          auto thisOv = std::make_unique<details::OverlaidSynthon>(
              synthon, i, m, j, dummyAtomNums, dummyAttachAtoms,
              dummyIsotopeNums, allOv.first, allOv.second);
          theseOvDetails.emplace_back(std::move(thisOv));
        }
      }
      pruneOverlaidSynthons(theseOvDetails);
      std::ranges::sort(theseOvDetails,
                        [](const auto &a, const auto &b) -> bool {
                          return a->score > b->score;
                        });
      // for (const auto &ov : theseOvDetails) {
      //   const auto m = ov->getOverlaidSynthonMol();
      //   std::cout << "r\"" << MolToCXSmiles(*m) << "\"," << std::endl;
      // }
      addOverlaidSynthonsToGrids(theseOvDetails, dummyGrid);
      allOvDetails.insert(allOvDetails.end(),
                          std::make_move_iterator(theseOvDetails.begin()),
                          std::make_move_iterator(theseOvDetails.end()));
    }
  }
}

std::vector<std::unique_ptr<PossibleHit>> processReaction(
    const std::shared_ptr<SynthonSet> &reaction,
    const std::unique_ptr<SynthonShapeInput> &queryShape,
    const SynthonSpaceSearchParams &params) {
  // Grid that will store the OverlaidSynthon objects, with the
  // OverlaidSynthons being at the grid point nearest their dummy atom.
  // The same OverlaidSynthon object may appear more than
  // once in a grid if there is more than one dummy atom.
  // std::cout << "Making grid for "
  //           << MolToSmiles(*queryShape->getShapes().shapeToMol()) <<
  //           std::endl;
  details::OverlaidSynthonsGrid dummyGrid(queryShape->getShapes(), gridSpacing);
  // allOvDetails must stay alive until the end of the function, as the grid
  // just holds pointers to the OverlaidSynthon objects it holds.
  std::vector<std::unique_ptr<details::OverlaidSynthon>> allOvDetails;

  placeSynthonsOnGrid(reaction, queryShape, allOvDetails, dummyGrid);
  std::vector<std::unique_ptr<PossibleHit>> possHits;
  buildHits(dummyGrid, reaction->getSynthons().size(), queryShape->getShapes(),
            reaction, params, possHits);
  // std::cout << "Number of possible hits : " << possHits.size() << std::endl;

  std::ranges::sort(possHits, [](const auto &a, const auto &b) -> bool {
    return a->score > b->score;
  });
  // for (const auto &ph : possHits) {
  //   std::cout << "Poss hit : " << ph->molName << ": " << ph->score << " : ";
  //   for (const auto &os : ph->ovSynthons) {
  //     std::cout << os << " ";
  //   }
  //   std::cout << std::endl;
  // }
  return possHits;
}

}  // namespace

SearchResults SynthonSpaceShapeSearcher2::search(ThreadMode threadMode) {
  auto queryCp = std::make_unique<RWMol>(getQuery(), false, -1);
  std::vector<GaussianShape::CustomFeature> allFeatures;
  buildQueryShape(*queryCp, allFeatures);

  auto reactionNames = getSpace()->getReactionNames();
  std::vector<std::unique_ptr<ROMol>> molHits;
  const TimePoint *endTime = nullptr;
  TimePoint endTimePt;
  if (getParams().timeOut > 0) {
    endTimePt = Clock::now() + std::chrono::seconds(getParams().timeOut);
    endTime = &endTimePt;
  }
  bool timedOut = false;
  std::uint64_t totHits = 0;

  for (const auto &reactionName : reactionNames) {
    std::cout << "doing " << reactionName << std::endl;
    const auto &reaction = getSpace()->getReaction(reactionName);
    auto possHits = processReaction(reaction, getQueryShape(), getParams());
    auto theseMolHits = buildMolHits(possHits);
    molHits.reserve(molHits.size() + theseMolHits.size());
    molHits.insert(molHits.end(), std::make_move_iterator(theseMolHits.begin()),
                   std::make_move_iterator(theseMolHits.end()));
  }
  std::ranges::sort(molHits, [](const std::unique_ptr<ROMol> &a,
                                const std::unique_ptr<ROMol> &b) {
    return a->getProp<double>("Similarity") > b->getProp<double>("Similarity");
  });
  timedOut = timedOut || details::checkTimeOut(endTime);
  return SearchResults{std::move(molHits), getBestHitFound(), totHits, timedOut,
                       false};
}

std::vector<std::unique_ptr<SynthonSpaceHitSet>>
SynthonSpaceShapeSearcher2::searchFragSet(
    const std::vector<std::shared_ptr<ROMol>> &fragSet,
    const SynthonSet &reaction) const {
  std::vector<std::unique_ptr<SynthonSpaceHitSet>> results;
  return results;
}

namespace {
std::unique_ptr<ROMol> buildMolFromPossibleHit(const PossibleHit &possHit,
                                               int randomSeed,
                                               uint64_t timeOut) {
  std::vector<const ROMol *> tmpMolBits;
  std::ranges::transform(
      possHit.molBits, std::back_inserter(tmpMolBits),
      [](const auto &a) -> const ROMol * { return a.get(); });
  auto prod = details::buildProduct3D(tmpMolBits, randomSeed, timeOut);
  return prod;
}

}  // namespace
std::vector<std::unique_ptr<ROMol>> SynthonSpaceShapeSearcher2::buildMolHits(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  std::vector<std::unique_ptr<ROMol>> hitMols;
  // possHits may contain multiple instances of the same synthon
  // combination, derived from different overlays onto the query.
  // Overlay them all onto the query and keep the best scoring one
  // for the next stage.
  boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>> bestInitHits;
  for (const auto &pHit : possHits) {
    std::cout << "Looking at poss hit " << pHit->molName << std::endl;
    if (getParams().bestHit &&
        bestInitHits.find(pHit->molName) != bestInitHits.end()) {
      // We've already built an example of this, we're going to do the
      // conformation expansion on it, so don't bother with any more.
      std::cout << "Not doing any more of " << pHit->molName << std::endl;
      continue;
    }
    auto prod = buildMolFromPossibleHit(*pHit, getParams().randomSeed,
                                        getParams().timeOut);
    if (!prod) {
      continue;
    }
    std::unique_ptr<ROMol> scoredHit;
    std::array<double, 3> scores{-1.0, -1.0, -1.0};
    if (scoreInitialHit(*prod, *pHit->reactionId, pHit->synthonNames, scores,
                        scoredHit)) {
      if (!scoredHit) {
        scoredHit.reset(new ROMol(*prod));
      }
      if (const auto &it = bestInitHits.find(prod->getName());
          it == bestInitHits.end()) {
        std::cout << " got a hit for it" << std::endl;
        bestInitHits.insert(
            std::make_pair(prod->getName(), std::move(scoredHit)));
      } else {
        it->second = std::move(scoredHit);
      }
    } else {
      // if doing bestHit, shove it in bestInitHits so we don't try another
      // of the same name
      if (getParams().bestHit) {
        std::cout << " keeping it anyway, because of bestHit" << std::endl;
        bestInitHits.insert(std::make_pair(prod->getName(), std::move(prod)));
      }
    }
  }
  // At this point we have all the products that could be zipped together
  // into a molecule and overlaid onto the query to give a hit within all
  // the cutoffs.  If doing bestHit, then all the potential products
  // need to go through bestScoreAllConfs to see if they come up
  // with something better.  If not doing bestHit, these are good enough
  // so only pass through bestScoreAllConfs those that aren't in bestInitHits.
  // possHits might contain duplicates, but we only need to do one for
  // each name for bestScoreAllConfs.
  boost::unordered_flat_map<std::string, PossibleHit *> possHitNames;
  for (const auto &pHit : possHits) {
    possHitNames.insert(std::make_pair(pHit->molName, pHit.get()));
  }
  for (const auto &[hitName, pHit] : possHitNames) {
    if (const auto &it = bestInitHits.find(hitName); it == bestInitHits.end()) {
      // We need to build and do this one.
      std::cout << hitName << " is missing" << std::endl;
      auto prod = buildMolFromPossibleHit(*pHit, getParams().randomSeed,
                                          getParams().timeOut);
      if (prod) {
        double bestSim = getParams().similarityCutoff;
        bool foundHit = bestScoreAllConfs(*prod, *pHit->reactionId,
                                          pHit->synthonNames, bestSim);
        std::cout << foundHit << " and " << bestSim << std::endl;
        if (foundHit) {
          bestInitHits.insert(std::make_pair(prod->getName(), std::move(prod)));
        }
      }
    } else {
      // We have something.  If bestHit, try and better it.
      if (getParams().bestHit) {
        std::cout << "trying to better " << hitName << std::endl;
        auto prod = std::make_unique<ROMol>(*it->second);
        double bestSim = getParams().similarityCutoff;
        bool foundHit = bestScoreAllConfs(*prod, *pHit->reactionId,
                                          pHit->synthonNames, bestSim);
        std::cout << foundHit << " and " << prod->getProp<double>("Similarity")
                  << std::endl;
        if (foundHit && prod->getProp<double>("Similarity") >
                            it->second->getProp<double>("Similarity")) {
          it->second = std::move(prod);
        } else if (it->second->getProp<double>("Similarity") <
                   getParams().similarityCutoff) {
          // The new isn't acceptable, so if the original is below the cutoff,
          // reject it.
          it->second.reset();
        }
      } else {
        std::cout << hitName << " got init score "
                  << it->second->getProp<double>("Similarity") << std::endl;
      }
    }
  }

  hitMols.reserve(bestInitHits.size());
  auto nonNullHits =
      bestInitHits |
      std::views::filter(
          [](std::pair<const std::string, std::unique_ptr<ROMol>> &p) -> bool {
            return static_cast<bool>(p.second);
          });
  for (auto &hit : nonNullHits) {
    std::cout << "final answer : " << hit.first << " : "
              << hit.second->getProp<double>("Similarity") << std::endl;
    hitMols.emplace_back(std::move(hit.second));
  }
  std::ranges::sort(hitMols,
                    [](const std::unique_ptr<ROMol> &a,
                       const std::unique_ptr<ROMol> &b) -> bool {
                      return a->getProp<double>("Similarity") >
                             b->getProp<double>("Similarity");
                    });
  return hitMols;
}

}  // namespace SynthonSpaceSearch
}  // namespace RDKit