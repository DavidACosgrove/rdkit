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

#include "GraphMol/FileParsers/MolWriters.h"
#include "GraphMol/GaussianShape/GaussianShape.h"
#include "GraphMol/MolTransforms/MolTransforms.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthon.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthonsGrid.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearch_details.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceShapeSearcher2.h"

namespace RDKit {
namespace SynthonSpaceSearch {

// Details of an overlay of a Synthon onto the query.
// struct OvDetails {
//   unsigned int shapeNum;
//   std::array<double, 12> dummyCoords;
//   std::array<double, 12> attachCoords;
//   double score;
//   RDGeom::Transform3D xform;
// };

constexpr double tolerance = 0.44;  // 2/3 A, squared.
SynthonSpaceShapeSearcher2::SynthonSpaceShapeSearcher2(
    const ROMol &query, const SynthonSpaceSearchParams &params,
    SynthonSpace *space)
    : SynthonSpaceSearcher(query, params, space) {}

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
      std::cout << "isotope num : " << atom->getIsotope() << std::endl;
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
  auto dummyClusters = clusterOverlayDummyAtoms(allOvDetails, tolerance);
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

// Returns an empty pointer if there isn't a valid hit in possHitSynths.
std::unique_ptr<ROMol> buildPossibleHit(
    const std::vector<const details::OverlaidSynthon *> &possHitSynths,
    const SynthonSpaceSearchParams &params) {
  std::vector<std::unique_ptr<ROMol>> prodBits;
  std::vector<const ROMol *> prodBitsPtrs;
  for (const auto &possSynth : possHitSynths) {
    auto synthMol = possSynth->getOverlaidSynthonMol();
    prodBitsPtrs.emplace_back(synthMol.get());
    prodBits.emplace_back(std::move(synthMol));
  }
  auto prod =
      details::buildProduct3D(prodBitsPtrs, params.randomSeed, params.timeOut);
  std::cout << "Product : " << MolToCXSmiles(*prod) << std::endl;
  return prod;
  // Not all dummy atom positions will necessarily have been checked, e.g.
  // in multi-dentate synthons in rings.
}

// Expand the possible hits in possHitSynths
void buildHitsFromSynthons(
    std::vector<const details::OverlaidSynthon *> &possHitSynths,
    const details::OverlaidSynthonsGrid &dummyGrid, size_t numSynthonSets,
    const SynthonSpaceSearchParams &params) {
  std::cout << "Building from " << possHitSynths.size() << std::endl;
  const auto &ovSynth = *possHitSynths.back();
  for (const auto &ov : possHitSynths) {
    std::cout << "  Synthon : " << ov->synthonSetNum << " : " << ov->synthonNum
              << " : " << ov->synthon->getNumDummies() << " : " << ov->score
              << " :: " << ovSynth.dummyCoords[0] << ", " << ov->dummyCoords[1]
              << ", " << ov->dummyCoords[2]
              << " :: " << MolToCXSmiles(*ov->getOverlaidSynthonMol())
              << std::endl;
  }
  boost::dynamic_bitset<> doneSynthSets(MAX_CONNECTOR_NUM + 1);
  for (const auto &ov : possHitSynths) {
    doneSynthSets.set(ov->synthonSetNum);
  }

  for (unsigned int i = 0; i < ovSynth.synthon->getNumDummies(); ++i) {
    const auto *attachAtCds = ovSynth.attachCoords.data() + 3 * i;
    // std::cout << "attachAtCds : " << attachAtCds[3 * i] << ", "
    // << attachAtCds[3 * i + 1] << ", " << attachAtCds[3 * i + 2]
    // << std::endl;
    // std::cout << "grid origin : " << dummyGrid.getGridPointLoc(0)[0] << ", "
    // << dummyGrid.getGridPointLoc(0)[1] << ", "
    // << dummyGrid.getGridPointLoc(0)[2] << std::endl;
    // const auto gs = dummyGrid.getGridSize() - 1;
    // std::cout << "grid corner : " << dummyGrid.getGridPointLoc(gs)[0] << ", "
    // << dummyGrid.getGridPointLoc(gs)[1] << ", "
    // << dummyGrid.getGridPointLoc(gs)[2] << std::endl;

    const auto isotopeNum = ovSynth.dummyIsotopeNums[i];
    const auto attachGridPt = dummyGrid.getGridPointIndex(attachAtCds);
    if (attachGridPt == -1) {
      std::cout << "AWOOGA : " << attachGridPt << std::endl;
      continue;
    }
    std::cout << "ovSynth dummy " << i << " of "
              << ovSynth.synthon->getNumDummies() << " :: " << isotopeNum
              << std::endl;
    unsigned int ax, ay, az;
    dummyGrid.getGridIndices(attachGridPt, ax, ay, az);
    std::cout << "attach grid point : " << attachGridPt << " => " << ax << ", "
              << ay << ", " << az << std::endl;
    const auto &attachSynths = dummyGrid.getGridPointContents(attachGridPt, 1);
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
                        tolerance &&
                    squareDist(ovSynth.attachCoords.data() + 3 * i,
                               attachSynth->dummyCoords.data() + 3 * j) <
                        tolerance) {
                  if (std::ranges::find(nextPossHitSynths, attachSynth) ==
                      nextPossHitSynths.end()) {
                    nextPossHitSynths.push_back(attachSynth);
                  }
                }
              }
            }
            if (nextPossHitSynths.size() == numSynthonSets) {
              auto prod = buildPossibleHit(nextPossHitSynths, params);
            } else if (nextPossHitSynths.size() > possHitSynths.size()) {
              std::cout << "Recurse buildHitsFromSynthon" << std::endl;
              buildHitsFromSynthons(nextPossHitSynths, dummyGrid,
                                    numSynthonSets, params);
            }
          }
        }
      }
    }
  }
}

void buildHits(details::OverlaidSynthonsGrid &dummyGrid, size_t numSynthonSets,
               const SynthonSpaceSearchParams &params) {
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
  unsigned int ix, iy, iz;
  for (std::uint64_t i = 0; i < dummyGrid.getGridSize(); ++i) {
    const auto &synths0 = dummyGrid.getGridPointContents(i);
    if (!synths0) {
      continue;
    }
    dummyGrid.getGridIndices(i, ix, iy, iz);
    const auto dCds = dummyGrid.getGridPointLoc(i);
    std::cout << "Dummy point " << i << " : " << ix << ", " << iy << ", " << iz
              << " has " << synths0->size() << " synthons : " << dCds[0] << ", "
              << dCds[1] << ", " << dCds[2] << std::endl;
    for (size_t j = 0; j < synths0->size(); ++j) {
      const auto synth = (*synths0)[j];
      if (synth->synthonSetNum == 0) {
        std::vector<const details::OverlaidSynthon *> possSynthHit(1, synth);
        buildHitsFromSynthons(possSynthHit, dummyGrid, numSynthonSets, params);
      }
    }
  }
}

void processReaction(const std::shared_ptr<SynthonSet> &reaction,
                     const std::unique_ptr<SynthonShapeInput> &queryShape,
                     const SynthonSpaceSearchParams &params) {
  GaussianShape::ShapeOverlayOptions ovOpts;
  ovOpts.startMode = GaussianShape::StartMode::ROTATE_45_FRAGMENT;
  ovOpts.optimMode = GaussianShape::OptimMode::SHAPE_PLUS_COLOR;
  ovOpts.simAlpha = 0.05;
  ovOpts.simBeta = 0.95;

  // Grid that will store the OverlaidSynthon objects, with the
  // OverlaidSynthons being at the grid point nearest their dummy atom.
  // The same OverlaidSynthon object may appear more than
  // once in a grid if there is more than one dummy atom.
  std::cout << "Making grid for "
            << MolToSmiles(*queryShape->getShapes().shapeToMol()) << std::endl;
  details::OverlaidSynthonsGrid dummyGrid(queryShape->getShapes(), 0.5);

  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAtomNums;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyIsotopeNums;
  unsigned int numDummyAtoms = 0;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAttachAtoms;

  std::vector<std::unique_ptr<details::OverlaidSynthon>> allOvDetails;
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
      if (synthonName != "1-1" && synthonName != "2-1" &&
          synthonName != "3-1") {
        continue;
      }
      std::cout << "doing " << i << " : " << synthonName << " : "
                << synthon->getSmiles() << std::endl;
      auto synthShapes = synthon->getShapes().get();
      GaussianShape::ShapeInput synthShapeCp(synthShapes->getShapes());
      std::vector<std::unique_ptr<details::OverlaidSynthon>> theseOvDetails;

      findDummyAtoms(synthShapeCp, dummyAtomNums, numDummyAtoms,
                     dummyIsotopeNums, dummyAttachAtoms);
      std::cout << "num dummy atoms : " << numDummyAtoms << std::endl;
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
      for (const auto &od : theseOvDetails) {
        std::cout << od->synthonSetNum << " : " << "r\""
                  << MolToCXSmiles(*od->getOverlaidSynthonMol()) << "\","
                  << std::endl;
      }
      std::cout << "Adding to grid" << std::endl;
      addOverlaidSynthonsToGrids(theseOvDetails, dummyGrid);
      std::cout << "added" << std::endl;
      allOvDetails.insert(allOvDetails.end(),
                          std::make_move_iterator(theseOvDetails.begin()),
                          std::make_move_iterator(theseOvDetails.end()));
    }
  }

  buildHits(dummyGrid, numSynthonSets, params);
}

}  // namespace

SearchResults SynthonSpaceShapeSearcher2::search(ThreadMode threadMode) {
  auto queryCp = std::make_unique<RWMol>(getQuery(), false, -1);
  std::vector<GaussianShape::CustomFeature> allFeatures;
  buildQueryShape(*queryCp, allFeatures);

  auto reactionNames = getSpace()->getReactionNames();
  for (const auto &reactionName : reactionNames) {
    std::cout << "doing " << reactionName << std::endl;
    const auto &reaction = getSpace()->getReaction(reactionName);
    processReaction(reaction, dp_queryShape, getParams());
  }
  SearchResults results;
  return results;
}

std::vector<std::unique_ptr<SynthonSpaceHitSet>>
SynthonSpaceShapeSearcher2::searchFragSet(
    const std::vector<std::shared_ptr<ROMol>> &fragSet,
    const SynthonSet &reaction) const {
  std::vector<std::unique_ptr<SynthonSpaceHitSet>> results;
  return results;
}

void SynthonSpaceShapeSearcher2::buildQueryShape(
    const ROMol &mol, std::vector<GaussianShape::CustomFeature> &allFeatures) {
  BOOST_LOG(rdInfoLog) << "Generating query shapes for " << MolToSmiles(mol)
                       << std::endl;
  GaussianShape::findFeatures(mol.getConformer(), allFeatures);

  GaussianShape::ShapeInputOptions opts;
  opts.customFeatures.push_back(allFeatures);
  dp_queryShape = std::make_unique<SynthonShapeInput>(
      mol, -1, opts, getParams().shapeOverlayOptions);
  const auto &extremes = dp_queryShape->getShapes().calcExtremes();
  std::cout << "query shape : " << extremes[0] << ", " << extremes[1] << ", "
            << extremes[2] << ", " << extremes[3] << ", " << extremes[4] << ", "
            << extremes[5] << std::endl;
}

}  // namespace SynthonSpaceSearch
}  // namespace RDKit