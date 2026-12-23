//
// Copyright (C) David Cosgrove 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <algorithm>
#include <atomic>
#include <future>
#include <iterator>
#include <ranges>
#include <string>
#include <vector>

#include <boost/unordered/unordered_flat_set.hpp>

#include "GraphMol/FileParsers/MolWriters.h"
#include "GraphMol/GaussianShape/GaussianShape.h"
#include "GraphMol/MolTransforms/MolTransforms.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthon.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthonsGrid.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearch_details.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceShapeSearcher2.h"
#include "RDGeneral/RDThreads.h"

#include <boost/mpl/pair.hpp>

namespace RDKit {
namespace SynthonSpaceSearch {
constexpr double clusterThreshold = 0.5;
constexpr double mergeTolerance = 1.0;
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
  double const cTSq = clusterThreshold * clusterThreshold;
  for (size_t k = 1; k < allOvDetails.size(); ++k) {
    bool droppedIt = false;
    for (size_t l = 0; l < dummyClusters.size(); ++l) {
      double sqDist = meanSquareDistance(
          *allOvDetails[dummyClusters[l].front()], *allOvDetails[k]);
      if (sqDist < cTSq) {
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
  for (const auto &possSynth : possHitSynthons) {
    auto synthMol = possSynth->getOverlaidSynthonMol();
    prodBitsPtrs.emplace_back(synthMol.get());
    prodBits.emplace_back(std::move(synthMol));
    synthNames.push_back(
        &synthons[possSynth->synthonSetNum][possSynth->synthonNum].first);
    totScore += possSynth->score;
  }
  // Take the average of the total score so 2 and 3 synthon cases can be
  // compared directly.
  totScore /= possHitSynthons.size();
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
    const details::OverlaidSynthonsGrid &dummyGrid,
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
  const double mTSq = mergeTolerance * mergeTolerance;
  for (unsigned int i = 0; i < ovSynth.synthon->getNumDummies(); ++i) {
    const auto *attachAtCds = ovSynth.attachCoords.data() + 3 * i;
    const auto isotopeNum = ovSynth.dummyIsotopeNums[i];
    const auto attachGridPt = dummyGrid.getGridPointIndex(attachAtCds);
    // std::cout << attachGridPt << std::endl;
    if (attachGridPt == -1) {
      std::cout << "AWOOGA : " << attachGridPt << std::endl;
      std::cout << MolToCXSmiles(*ovSynth.getOverlaidSynthonMol()) << std::endl;
      std::cout << ovSynth.synthonSetNum << " : " << ovSynth.synthonNum
                << "   score = " << ovSynth.score << std::endl;
      std::cout << "coords : " << attachAtCds[3 * i] << ", "
                << attachAtCds[3 * i + 1] << ", " << attachAtCds[3 * i + 2]
                << " ::  i = " << i << std::endl;
      continue;
    }
    const auto &attachSynths = dummyGrid.getGridPointContents(
        attachGridPt,
        static_cast<unsigned int>(0.5 + mergeTolerance / gridSpacing));
    if (!attachSynths.empty()) {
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
                        mTSq &&
                    squareDist(ovSynth.attachCoords.data() + 3 * i,
                               attachSynth->dummyCoords.data() + 3 * j) <
                        mTSq) {
                  if (std::ranges::find(nextPossHitSynths, attachSynth) ==
                      nextPossHitSynths.end()) {
                    nextPossHitSynths.push_back(attachSynth);
                  }
                }
              }
            }
            if (nextPossHitSynths.size() == reaction->getSynthons().size()) {
              buildPossibleHit(nextPossHitSynths, reaction, possHits);
            } else if (nextPossHitSynths.size() > possHitSynths.size()) {
              buildHitsFromSynthons(nextPossHitSynths, dummyGrid, queryShape,
                                    reaction, params, possHits);
            }
          }
        }
      }
    }
  }
}

void buildHitsAtGridPoint(const details::OverlaidSynthonsGrid &dummyGrid,
                          const std::uint64_t gridPointNum,
                          const GaussianShape::ShapeInput &queryShape,
                          const std::shared_ptr<SynthonSet> &reaction,
                          const SynthonSpaceSearchParams &params,
                          std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  const auto &synths0 = dummyGrid.getGridPointContents(gridPointNum);
  if (!synths0) {
    return;
  }
  for (size_t j = 0; j < synths0->size(); ++j) {
    const auto synth = (*synths0)[j];
    if (synth->synthonSetNum == 0) {
      boost::container::small_vector<const details::OverlaidSynthon *,
                                     MAX_CONNECTOR_NUM>
          possSynthHit(1, synth);
      buildHitsFromSynthons(possSynthHit, dummyGrid, queryShape, reaction,
                            params, possHits);
    }
  }
}

void buildHitsPart(const details::OverlaidSynthonsGrid &dummyGrid,
                   const GaussianShape::ShapeInput &queryShape,
                   const std::shared_ptr<SynthonSet> &reaction,
                   const SynthonSpaceSearchParams &params,
                   std::atomic<std::int64_t> &mostRecentGridPoint,
                   std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  const std::int64_t lastGridPoint = dummyGrid.getGridSize();
  while (true) {
    const std::int64_t nextGridPoint = ++mostRecentGridPoint;
    if (nextGridPoint >= lastGridPoint) {
      break;
    }
    buildHitsAtGridPoint(dummyGrid, nextGridPoint, queryShape, reaction, params,
                         possHits);
  }
}

void buildHits(const details::OverlaidSynthonsGrid &dummyGrid,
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
  const unsigned int numThreads = getNumThreadsToUse(params.numThreads);
  std::cout << "buildHits : NumThreads: " << numThreads << std::endl;
  if (numThreads == 1) {
    for (std::uint64_t i = 0; i < dummyGrid.getGridSize(); ++i) {
      buildHitsAtGridPoint(dummyGrid, i, queryShape, reaction, params,
                           possHits);
    }
  } else {
    std::atomic<std::int64_t> mostRecentGridPoint = -1;
    std::vector<std::future<void>> threads;
    std::vector<std::vector<std::unique_ptr<PossibleHit>>> tmpPossHits(
        numThreads);
    for (unsigned int i = 0; i < numThreads; ++i) {
      threads.emplace_back(
          std::async(std::launch::async, buildHitsPart, std::ref(dummyGrid),
                     std::ref(queryShape), std::ref(reaction), std::ref(params),
                     std::ref(mostRecentGridPoint), std::ref(tmpPossHits[i])));
    }
    for (auto &fut : threads) {
      fut.get();
    }
    for (size_t i = 0; i < tmpPossHits.size(); ++i) {
      possHits.insert(possHits.end(),
                      std::make_move_iterator(tmpPossHits[i].begin()),
                      std::make_move_iterator(tmpPossHits[i].end()));
    }
  }
}

// Take the range of synthons given and overlay them onto the grid.
void placeSynthonsOnGrid(
    const std::unique_ptr<SynthonShapeInput> &queryShape,
    const std::vector<std::pair<std::string, Synthon *>> &synthons,
    const size_t synthonSetNum, const size_t startSynthon,
    const size_t stopSynthon, const GaussianShape::ShapeOverlayOptions &ovOpts,
    const double simThresh, AllOverLaidSynthons &overlaidSynthons,
    std::mutex &overlaidSynthonsMutex,
    std::unique_ptr<details::OverlaidSynthonsGrid> &dummyGrid) {
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAtomNums;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyIsotopeNums;
  unsigned int numDummyAtoms = 0;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAttachAtoms;

  for (size_t m = startSynthon; m < stopSynthon; ++m) {
    const auto &[synthonName, synthon] = synthons[m];
    if (const auto &it = overlaidSynthons.find(synthon);
        it == overlaidSynthons.end()) {
      auto synthShapes = synthon->getShapes().get();
      if (!synthShapes) {
        continue;
      }
      GaussianShape::ShapeInput synthShapeCp(synthShapes->getShapes());
      std::vector<std::unique_ptr<details::OverlaidSynthon>> theseOvDetails;

      findDummyAtoms(synthShapeCp, dummyAtomNums, numDummyAtoms,
                     dummyIsotopeNums, dummyAttachAtoms);
      for (unsigned int j = 0; j < synthShapeCp.getNumShapes(); ++j) {
        synthShapeCp.setActiveShape(j);
        if (queryShape->getShapes().maxPossibleSimilarity(synthShapeCp,
                                                          ovOpts) < simThresh) {
          continue;  // No point doing this one.
        }
        RDGeom::Transform3D xform;
        // allOvs returns the combo score and transformation for each of
        // the start points that did the 2nd cycle of optimisation.
        std::vector<std::pair<double, RDGeom::Transform3D>> allOvs;
        (void)GaussianShape::AlignShape(queryShape->getShapes(), synthShapeCp,
                                        &xform, ovOpts, &allOvs);
        for (auto &[score, xform] : allOvs) {
          if (score >= simThresh) {
            auto thisOv = std::make_unique<details::OverlaidSynthon>(
                synthon, synthonSetNum, m, j, dummyAtomNums, dummyAttachAtoms,
                dummyIsotopeNums, score, xform);
            theseOvDetails.emplace_back(std::move(thisOv));
          }
        }
      }
      if (!theseOvDetails.empty()) {
        pruneOverlaidSynthons(theseOvDetails);
        std::ranges::sort(theseOvDetails,
                          [](const auto &a, const auto &b) -> bool {
                            return a->score > b->score;
                          });
        addOverlaidSynthonsToGrids(theseOvDetails, *dummyGrid);
      }
      {
        std::lock_guard lock{overlaidSynthonsMutex};
        overlaidSynthons.insert(
            std::make_pair(synthon, std::move(theseOvDetails)));
      }
    } else {
      addOverlaidSynthonsToGrids(it->second, *dummyGrid);
    }
  }
}

void placeSynthonsOnGridThreadedPart(
    const std::unique_ptr<SynthonShapeInput> &queryShape,
    const std::vector<std::pair<std::string, Synthon *>> &synthons,
    const size_t synthonSetNum,
    const GaussianShape::ShapeOverlayOptions &ovOpts, const double simThresh,
    std::atomic<std::int64_t> &mostRecentSynthon,
    AllOverLaidSynthons &overlaidSynthons, std::mutex &overlaidSynthonsMutex,
    std::unique_ptr<details::OverlaidSynthonsGrid> &tmpGrid) {
  const std::int64_t lastSynthon = synthons.size();
  while (true) {
    const std::int64_t nextSynthon = ++mostRecentSynthon;
    if (nextSynthon >= lastSynthon) {
      break;
    }
    placeSynthonsOnGrid(queryShape, synthons, synthonSetNum, nextSynthon,
                        nextSynthon + 1, ovOpts, simThresh, overlaidSynthons,
                        overlaidSynthonsMutex, tmpGrid);
  }
}

void placeSynthonsOnGridThreaded(
    const std::unique_ptr<SynthonShapeInput> &queryShape,
    const std::vector<std::pair<std::string, Synthon *>> &synthons,
    const size_t synthonSetNum,
    const GaussianShape::ShapeOverlayOptions &ovOpts, const int numThreads,
    const double simThresh, const details::OverlaidSynthonsGrid &dummyGrid,
    AllOverLaidSynthons &overlaidSynthons, std::mutex &overlaidSynthonsMutex,
    std::vector<std::unique_ptr<details::OverlaidSynthonsGrid>> &tmpGrids) {
  unsigned int numX, numY, numZ;
  dummyGrid.getGridSizes(numX, numY, numZ);
  std::atomic<std::int64_t> mostRecentSynthon = -1;
  std::vector<std::future<void>> threads;
  for (int i = 0; i < numThreads; ++i) {
    tmpGrids.emplace_back(std::make_unique<details::OverlaidSynthonsGrid>(
        dummyGrid.getOrigin(), dummyGrid.getSpacing(), numX, numY, numZ));
  }
  for (int i = 0; i < numThreads; ++i) {
    threads.emplace_back(
        std::async(std::launch::async, placeSynthonsOnGridThreadedPart,
                   std::ref(queryShape), std::ref(synthons), synthonSetNum,
                   std::ref(ovOpts), simThresh, std::ref(mostRecentSynthon),
                   std::ref(overlaidSynthons), std::ref(overlaidSynthonsMutex),
                   std::ref(tmpGrids[i])));
  }
  for (auto &fut : threads) {
    fut.get();
  }
}

void placeSynthonsOnGrid(const std::shared_ptr<SynthonSet> &reaction,
                         const std::unique_ptr<SynthonShapeInput> &queryShape,
                         AllOverLaidSynthons &overlaidSynthons,
                         std::mutex &overlaidSynthonsMutex, int numThreads,
                         const double simThresh,
                         details::OverlaidSynthonsGrid &dummyGrid) {
  GaussianShape::ShapeOverlayOptions ovOpts;
  ovOpts.startMode = GaussianShape::StartMode::ROTATE_45_FRAGMENT;
  ovOpts.optimMode = GaussianShape::OptimMode::SHAPE_PLUS_COLOR;
  ovOpts.simAlpha = 0.05;
  ovOpts.simBeta = 0.95;

  std::vector<std::unique_ptr<details::OverlaidSynthonsGrid>> tmpGrids;
  for (size_t i = 0; i < reaction->getSynthons().size(); ++i) {
    const auto synthonSet = reaction->getSynthons()[i];
    std::cout << " synthon set " << i << " : " << synthonSet.size()
              << std::endl;
    if (numThreads == 1) {
      unsigned int numX, numY, numZ;
      dummyGrid.getGridSizes(numX, numY, numZ);
      tmpGrids.emplace_back(std::make_unique<details::OverlaidSynthonsGrid>(
          dummyGrid.getOrigin(), dummyGrid.getSpacing(), numX, numY, numZ));
      placeSynthonsOnGrid(queryShape, synthonSet, i, 0, synthonSet.size(),
                          ovOpts, simThresh, overlaidSynthons,
                          overlaidSynthonsMutex, tmpGrids.front());
    } else {
      placeSynthonsOnGridThreaded(queryShape, synthonSet, i, ovOpts, numThreads,
                                  simThresh, dummyGrid, overlaidSynthons,
                                  overlaidSynthonsMutex, tmpGrids);
    }
  }

  dummyGrid.mergeGrid(*tmpGrids.front());
  for (size_t i = 1; i < tmpGrids.size(); ++i) {
    dummyGrid.mergeGrid(*tmpGrids[i]);
  }
}

std::vector<std::unique_ptr<PossibleHit>> processReaction(
    const std::shared_ptr<SynthonSet> &reaction,
    const std::unique_ptr<SynthonShapeInput> &queryShape,
    const SynthonSpaceSearchParams &params,
    AllOverLaidSynthons &overlaidSynthons, std::mutex &overlaidSynthonsMutex) {
  // Grid that will store the OverlaidSynthon objects, with the
  // OverlaidSynthons being at the grid point nearest their dummy atom.
  // The same OverlaidSynthon object may appear more than
  // once in a grid if there is more than one dummy atom.
  // std::cout << "Making grid for "
  //           << MolToSmiles(*queryShape->getShapes().shapeToMol()) <<
  //           std::endl;
  details::OverlaidSynthonsGrid dummyGrid(queryShape->getShapes(), gridSpacing);

  double simThresh = params.similarityCutoff - params.fragSimilarityAdjuster;
  const unsigned int numThreads = getNumThreadsToUse(params.numThreads);
  std::cout << "processReaction " << reaction->getId()
            << "  NumThreads: " << numThreads << std::endl;
  placeSynthonsOnGrid(reaction, queryShape, overlaidSynthons,
                      overlaidSynthonsMutex, numThreads, simThresh, dummyGrid);
  std::vector<std::unique_ptr<PossibleHit>> possHits;
  buildHits(dummyGrid, queryShape->getShapes(), reaction, params, possHits);
  // std::cout << "Number of possible hits : " << possHits.size() <<
  // std::endl;

  std::ranges::sort(possHits, [](const auto &a, const auto &b) -> bool {
    return a->score > b->score;
  });
  // for (const auto &ph : possHits) {
  //   std::cout << "Poss hit : " << ph->molName << ": " << ph->score << " :
  //   "; for (const auto &os : ph->ovSynthons) {
  //     std::cout << os << " ";
  //   }
  //   std::cout << std::endl;
  // }
  return possHits;
}

}  // namespace

SearchResults SynthonSpaceShapeSearcher2::search(ThreadMode) {
  auto queryCp = std::make_unique<RWMol>(getQuery(), false, -1);
  std::vector<GaussianShape::CustomFeature> allFeatures;
  buildQueryShape(*queryCp, allFeatures);

  auto reactionNames = getSpace()->getReactionNames();
  const TimePoint *endTime = nullptr;
  TimePoint endTimePt;
  if (getParams().timeOut > 0) {
    endTimePt = Clock::now() + std::chrono::seconds(getParams().timeOut);
    endTime = &endTimePt;
  }
  bool timedOut = false;
  std::uint64_t totHits = 0;

  std::vector<std::unique_ptr<PossibleHit>> possHits;
  unsigned ii = 0;
  for (const auto &reactionName : reactionNames) {
    std::cout << "doing " << reactionName << " : " << ii << std::endl;
    const auto &reaction = getSpace()->getReaction(reactionName);
    std::mutex overlaidSynthonsMutex;
    auto thesePossHits =
        processReaction(reaction, getQueryShape(), getParams(),
                        d_overlaidSynthons, overlaidSynthonsMutex);
    std::vector<std::unique_ptr<PossibleHit>> tmpHits;
    tmpHits.reserve(possHits.size() + thesePossHits.size());
    std::merge(std::make_move_iterator(possHits.begin()),
               std::make_move_iterator(possHits.end()),
               std::make_move_iterator(thesePossHits.begin()),
               std::make_move_iterator(thesePossHits.end()),
               std::back_inserter(tmpHits),
               [](const auto &a, const auto &b) -> bool {
                 return a->score > b->score;
               });
    possHits = std::move(tmpHits);
    std::cout << "Number of possible hits : " << possHits.size() << std::endl;
    if (!possHits.empty()) {
      std::cout << "Approx scores between " << possHits.front()->score
                << " and " << possHits.back()->score << std::endl;
    }
    ++ii;
    if (ii == 3) {
      break;
    }
  }
  std::cout << "Number of possible hits : " << possHits.size() << std::endl;
  // if (possHits.size() > 100) {
  //   possHits.erase(possHits.begin() + 100, possHits.end());
  //   std::cout << "TRuncated Number of possible hits : " << possHits.size()
  //             << std::endl;
  // }
  auto molHits = buildMolHits(possHits);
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
    const std::vector<std::shared_ptr<ROMol>> &, const SynthonSet &) const {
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

void updateBestInitHits(
    std::unique_ptr<ROMol> &&mol, std::mutex &bestInitHitsMutex,
    boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
        &bestInitHits) {
  const std::string molName = mol->getName();
  std::lock_guard lock{bestInitHitsMutex};
  if (const auto &it = bestInitHits.find(molName); it == bestInitHits.end()) {
    bestInitHits.insert(std::make_pair(molName, std::move(mol)));
  } else {
    if (mol->getProp<double>("Similarity") >
        it->second->getProp<double>("Similarity")) {
      it->second = std::move(mol);
    }
  }
}
}  // namespace

void SynthonSpaceShapeSearcher2::initialProcessPossHits(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits,
    boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
        &bestInitHits) {
  const unsigned int numThreads = getNumThreadsToUse(getParams().numThreads);

  if (numThreads == 1) {
    // std::uint64_t ii = 0;
    for (const auto &pHit : possHits) {
      // std::cout << "Looking at poss hit " << pHit->molName
      //           << " score = " << pHit->score << " :: " << ii++ << " of "
      //           << possHits.size() << std::endl;
      initialProcessPossHit(*pHit, bestInitHits);
    }
  } else {
    initialProcessPossHitsThreaded(possHits, numThreads, bestInitHits);
  }
}

void SynthonSpaceShapeSearcher2::initialProcessPossHit(
    const PossibleHit &possHit,
    boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
        &bestInitHits) {
  if (getParams().bestHit &&
      bestInitHits.find(possHit.molName) != bestInitHits.end()) {
    // We've already built an example of this, we're going to do the
    // conformation expansion on it, so don't bother with any more.
    return;
  }
  auto prod = buildMolFromPossibleHit(possHit, getParams().randomSeed,
                                      getParams().timeOut);
  if (!prod) {
    return;
  }
  std::unique_ptr<ROMol> scoredHit;
  std::array<double, 3> scores{-1.0, -1.0, -1.0};
  if (scoreInitialHit(*prod, *possHit.reactionId, possHit.synthonNames, scores,
                      scoredHit)) {
    if (!scoredHit) {
      scoredHit.reset(new ROMol(*prod));
    }
    updateBestInitHits(std::move(scoredHit), d_bestInitHitsMutex, bestInitHits);
  } else {
    // Put it into bestInitHits with the similarity as it is, so we
    // can decide later whether to try a bit harder to find a hit from
    // it.
    prod->setProp<double>("Similarity", scores[0]);
    updateBestInitHits(std::move(prod), d_bestInitHitsMutex, bestInitHits);
  }
}

void SynthonSpaceShapeSearcher2::initialProcessPossHitsPart(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits,
    std::atomic<std::int64_t> &mostRecentPossHit,
    boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
        &bestInitHits) {
  const std::int64_t lastPossHit = possHits.size();
  while (true) {
    const std::int64_t nextPossHit = ++mostRecentPossHit;
    if (nextPossHit && !(nextPossHit % 100)) {
      std::cout << "nextPossHit: " << nextPossHit << " of " << lastPossHit
                << std::endl;
    }
    if (nextPossHit >= lastPossHit) {
      break;
    }
    initialProcessPossHit(*possHits[nextPossHit], bestInitHits);
  }
}

void SynthonSpaceShapeSearcher2::initialProcessPossHitsThreaded(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits,
    unsigned int numThreads,
    boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
        &bestInitHits) {
  std::atomic<std::int64_t> mostRecentPossHit = -1;
  std::vector<std::future<void>> threads;
  std::cout << "initialProcessPossHitsThreaded : " << numThreads << std::endl;
  for (unsigned int i = 0; i < numThreads; ++i) {
    threads.emplace_back(
        std::async(std::launch::async,
                   &SynthonSpaceShapeSearcher2::initialProcessPossHitsPart,
                   std::ref(*this), std::ref(possHits),
                   std::ref(mostRecentPossHit), std::ref(bestInitHits)));
  }
  for (auto &fut : threads) {
    fut.get();
  }
}

void SynthonSpaceShapeSearcher2::finalProcessPossHits(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits,
    boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
        &&bestInitHits,
    std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>>
        &refinedHits) {
  // Get unique named possHits, because at this point we just need the name
  // for the possible hit and the reaction and synthons it came from.
  boost::unordered_flat_map<std::string, PossibleHit *> possHitNames;
  for (const auto &pHit : possHits) {
    possHitNames.insert(std::make_pair(pHit->molName, pHit.get()));
  }
  const double simCutoff =
      getParams().similarityCutoff - getParams().approxSimilarityAdjuster;

  // It's easier to do it in parallel from a vector, as looking things
  // up and changing things in an unordered_flat_map isn't threadsafe.
  // So throw everything into a vector and put it back at the end.
  refinedHits.reserve(possHitNames.size());

  for (const auto &[pHitName, pHit] : possHitNames) {
    const auto &it = bestInitHits.find(pHitName);
    refinedHits.emplace_back(std::make_pair(pHit, std::move(it->second)));
  }
  bestInitHits.clear();  // so we're safe
  std::cout << "refined hits size : " << refinedHits.size() << std::endl;
  const unsigned int numThreads = getNumThreadsToUse(getParams().numThreads);
  if (numThreads == 1) {
    for (auto &[pHit, mol] : refinedHits) {
      finalProcessPossHit(*pHit, simCutoff, mol);
    }
  } else {
    finalProcessPossHitsThreaded(numThreads, simCutoff, refinedHits);
  }
}

void SynthonSpaceShapeSearcher2::finalProcessPossHit(
    const PossibleHit &possHit, const double simCutoff,
    std::unique_ptr<ROMol> &hit) {
  auto hitSim = hit->getProp<double>("Similarity");
  if (getParams().bestHit ||
      (hitSim >= simCutoff && hitSim < getParams().similarityCutoff)) {
    auto prod = std::make_unique<ROMol>(*hit);
    double bestSim = getParams().similarityCutoff;
    bool foundHit = bestScoreAllConfs(*prod, *possHit.reactionId,
                                      possHit.synthonNames, bestSim);
    if (foundHit && prod->getProp<double>("Similarity") >
                        hit->getProp<double>("Similarity")) {
      // If the prod is better than what we had, update it.
      std::lock_guard lock{d_bestInitHitsMutex};
      hit = std::move(prod);
    } else if (prod->getProp<double>("Similarity") <
               getParams().similarityCutoff) {
      // The new isn't acceptable, so if the original is below the cutoff,
      // reject it.
      hit.reset();
    }
  } else if (hitSim < getParams().similarityCutoff) {
    hit.reset();
  }
}

void SynthonSpaceShapeSearcher2::finalProcessPossHitsThreaded(
    unsigned int numThreads, const double simCutoff,
    std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>>
        &refinedHits) {
  std::atomic<std::int64_t> mostRecentPossHit = -1;
  std::vector<std::future<void>> threads;
  std::cout << "finalProcessPossHitsThreaded : " << numThreads << std::endl;
  for (unsigned int i = 0; i < numThreads; ++i) {
    threads.emplace_back(std::async(
        std::launch::async,
        &SynthonSpaceShapeSearcher2::finalProcessPossHitsPart, std::ref(*this),
        simCutoff, std::ref(mostRecentPossHit), std::ref(refinedHits)));
  }
  for (auto &fut : threads) {
    fut.get();
  }
}

void SynthonSpaceShapeSearcher2::finalProcessPossHitsPart(
    const double simCutoff, std::atomic<std::int64_t> &mostRecentPossHit,
    std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>>
        &refinedHits) {
  const std::int64_t lastPossHit = refinedHits.size();
  while (true) {
    const std::int64_t nextPossHit = ++mostRecentPossHit;
    if (nextPossHit && !(nextPossHit % 100)) {
      std::cout << "nextPossHit: " << nextPossHit << " of " << lastPossHit
                << std::endl;
    }
    if (nextPossHit >= lastPossHit) {
      break;
    }
    finalProcessPossHit(*refinedHits[nextPossHit].first, simCutoff,
                        refinedHits[nextPossHit].second);
  }
}

std::vector<std::unique_ptr<ROMol>> SynthonSpaceShapeSearcher2::buildMolHits(
    const std::vector<std::unique_ptr<PossibleHit>> &possHits) {
  std::vector<std::unique_ptr<ROMol>> hitMols;
  // possHits may contain multiple instances of the same synthon
  // combination, derived from different overlays onto the query.
  // Overlay them all onto the query and keep the best scoring one
  // for the next stage.
  boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>> bestInitHits;
  initialProcessPossHits(possHits, bestInitHits);
  // At this point we have a product for each unique molecule name in possHits
  // with a similarity value.  Now see about refining them.  They will
  // always be refined if bestHit is true.  If it isn't, only refine the
  // ones where the similarity is >= similarityCutoff -
  // approxSimilarityAdjuster and < similarityCutoff i.e. it's a reasonable
  // similarity but not quite good enough.
  std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>> refinedHits;
  finalProcessPossHits(possHits, std::move(bestInitHits), refinedHits);

  hitMols.reserve(refinedHits.size());
  auto nonNullHits =
      refinedHits |
      std::views::filter(
          [](std::pair<PossibleHit *, std::unique_ptr<ROMol>> &p) -> bool {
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