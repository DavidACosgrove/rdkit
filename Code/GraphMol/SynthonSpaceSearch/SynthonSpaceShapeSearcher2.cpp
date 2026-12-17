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
  std::cout << "Number of dummy clusters : " << dummyClusters.size() << " from "
            << allOvDetails.size()
            << " total sizes : " << dummyClusters.front().size() << " to "
            << dummyClusters.back().size() << std::endl;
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
    const std::vector<const details::OverlaidSynthon *> &possHitSynthons,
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
    std::vector<const details::OverlaidSynthon *> &possHitSynthons,
    const std::shared_ptr<SynthonSet> &reaction,
    boost::unordered_flat_map<std::string, std::unique_ptr<PossibleHit>>
        &possHits) {
  // Not all dummy atom positions will necessarily have been checked, e.g.
  // in multi-dentate synthons in rings.
  if (!checkSynthonAttachmentsForProximity(possHitSynthons, mergeTolerance)) {
    return;
  }

  // It's a lot easier if the synthons are consistently ordered.
  std::ranges::sort(possHitSynthons, [](const auto &a, const auto &b) -> bool {
    return a->synthonSetNum < b->synthonSetNum;
  });
  std::vector<std::unique_ptr<ROMol>> prodBits;
  std::vector<const ROMol *> prodBitsPtrs;
  std::vector<const std::string *> synthNames;
  double totScore = 0.0;
  const auto &synthons = reaction->getSynthons();
  for (const auto &possSynth : possHitSynthons) {
    auto synthMol = possSynth->getOverlaidSynthonMol();
    prodBitsPtrs.emplace_back(synthMol.get());
    prodBits.emplace_back(std::move(synthMol));
    synthNames.push_back(
        &synthons[possSynth->synthonSetNum][possSynth->synthonNum].first);
    totScore += possSynth->score;
  }
  auto prodName = details::buildProductName(reaction->getId(), synthNames);
  if (const auto &it = possHits.find(prodName); it != possHits.end()) {
    if (totScore > it->second->score) {
      auto newHit =
          std::make_unique<PossibleHit>(std::move(prodBits), prodName, totScore,
                                        &(reaction->getId()), synthNames);
      it->second = std::move(newHit);
    }
  } else {
    auto newHit =
        std::make_unique<PossibleHit>(std::move(prodBits), prodName, totScore,
                                      &(reaction->getId()), synthNames);
    possHits.insert(std::make_pair(prodName, std::move(newHit)));
  }
}

// Expand the possible hits in possHitSynths
void buildHitsFromSynthons(
    std::vector<const details::OverlaidSynthon *> &possHitSynths,
    const details::OverlaidSynthonsGrid &dummyGrid, size_t numSynthonSets,
    const GaussianShape::ShapeInput &queryShape,
    const std::shared_ptr<SynthonSet> &reaction,
    const SynthonSpaceSearchParams &params,
    boost::unordered_flat_map<std::string, std::unique_ptr<PossibleHit>>
        &possHits) {
  const auto &ovSynth = *possHitSynths.back();
  boost::dynamic_bitset<> doneSynthSets(MAX_CONNECTOR_NUM + 1);
  for (const auto &ov : possHitSynths) {
    doneSynthSets.set(ov->synthonSetNum);
  }

  for (unsigned int i = 0; i < ovSynth.synthon->getNumDummies(); ++i) {
    const auto *attachAtCds = ovSynth.attachCoords.data() + 3 * i;
    const auto isotopeNum = ovSynth.dummyIsotopeNums[i];
    const auto attachGridPt = dummyGrid.getGridPointIndex(attachAtCds);
    if (attachGridPt == -1) {
      std::cout << "AWOOGA : " << attachGridPt << std::endl;
      continue;
    }
    const auto &attachSynths = dummyGrid.getGridPointContents(
        attachGridPt,
        static_cast<unsigned int>(0.5 + mergeTolerance / gridSpacing));
    if (attachSynths.size()) {
      for (const auto &attSynths : attachSynths) {
        for (const auto &attachSynth : *attSynths) {
          if (!doneSynthSets[attachSynth->synthonSetNum]) {
            std::vector<const details::OverlaidSynthon *> nextPossHitSynths(
                possHitSynths);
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
              buildHitsFromSynthons(nextPossHitSynths, dummyGrid,
                                    numSynthonSets, queryShape, reaction,
                                    params, possHits);
            }
          }
        }
      }
    }
  }
}

void buildHits(
    details::OverlaidSynthonsGrid &dummyGrid, size_t numSynthonSets,
    const GaussianShape::ShapeInput &queryShape,
    const std::shared_ptr<SynthonSet> &reaction,
    const SynthonSpaceSearchParams &params,
    boost::unordered_flat_map<std::string, std::unique_ptr<PossibleHit>>
        &possHits) {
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
        std::vector<const details::OverlaidSynthon *> possSynthHit(1, synth);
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
  std::cout << "Synthon connectors : " << numSynthonSets << " :: ";
  for (const auto &scp : reaction->getSynthonConnectorPatterns()) {
    std::cout << scp << " : ";
  }
  std::cout << std::endl;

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
      for (const auto &ov : theseOvDetails) {
        const auto m = ov->getOverlaidSynthonMol();
        std::cout << "r\"" << MolToCXSmiles(*m) << "\"," << std::endl;
      }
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
  std::cout << "Making grid for "
            << MolToSmiles(*queryShape->getShapes().shapeToMol()) << std::endl;
  details::OverlaidSynthonsGrid dummyGrid(queryShape->getShapes(), gridSpacing);
  // allOvDetails must stay alive until the end of the function, as the grid
  // just holds pointers to the OverlaidSynthon objects it holds.
  std::vector<std::unique_ptr<details::OverlaidSynthon>> allOvDetails;

  placeSynthonsOnGrid(reaction, queryShape, allOvDetails, dummyGrid);
  boost::unordered_flat_map<std::string, std::unique_ptr<PossibleHit>> possHits;
  buildHits(dummyGrid, reaction->getSynthons().size(), queryShape->getShapes(),
            reaction, params, possHits);
  std::cout << "Number of possible hits : " << possHits.size() << std::endl;

  std::vector<std::unique_ptr<PossibleHit>> sortedPossHits;
  sortedPossHits.reserve(possHits.size());
  auto move_begin = std::make_move_iterator(possHits.begin());
  auto move_end = std::make_move_iterator(possHits.end());

  for (auto it = move_begin; it != move_end; ++it) {
    sortedPossHits.push_back(std::move(it->second));
  }
  std::ranges::sort(sortedPossHits, [](const auto &a, const auto &b) -> bool {
    return a->score > b->score;
  });
  return sortedPossHits;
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

std::vector<std::unique_ptr<ROMol>> SynthonSpaceShapeSearcher2::buildMolHits(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  std::vector<std::unique_ptr<ROMol>> hitMols;
  for (const auto &pHit : possHits) {
    std::vector<const ROMol *> tmpMolBits;
    std::ranges::transform(
        pHit->molBits, std::back_inserter(tmpMolBits),
        [](const auto &a) -> const ROMol * { return a.get(); });
    auto prod = details::buildProduct3D(tmpMolBits, getParams().randomSeed,
                                        getParams().timeOut);
    if (verifyHit(*prod, *pHit->reactionId, pHit->synthonNames)) {
      hitMols.push_back(std::move(prod));
    }
  }
  return hitMols;
}

}  // namespace SynthonSpaceSearch
}  // namespace RDKit