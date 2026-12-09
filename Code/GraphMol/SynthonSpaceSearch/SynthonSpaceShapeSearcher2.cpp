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

SynthonSpaceShapeSearcher2::SynthonSpaceShapeSearcher2(
    const ROMol &query, const SynthonSpaceSearchParams &params,
    SynthonSpace *space)
    : SynthonSpaceSearcher(query, params, space) {}

namespace {
void findDummyAtoms(const GaussianShape::ShapeInput &shape,
                    std::array<unsigned int, 4> &dummyAtomNums,
                    unsigned int &numDummyAtoms,
                    std::array<unsigned int, 4> &dummyAttachAtoms) {
  auto shapeMol = shape.shapeToMol();
  numDummyAtoms = 0;
  for (const auto &atom : shapeMol->atoms()) {
    if (atom->getAtomicNum() == 0) {
      dummyAtomNums[numDummyAtoms] = atom->getIdx();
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
  for (unsigned int m = 0, n = 0; m < ov1.numDummyAtoms; ++m, n += 3) {
    sqDist += squareDist(ldCds + n, kdCds + n);
    sqDist += squareDist(laCds + n, kaCds + n);
  }
  const auto &dCent = ov1.centroid.data();
  const auto &lCent = ov2.centroid.data();
  sqDist += squareDist(dCent, lCent);
  sqDist /= static_cast<double>(1 + 2 * ov1.numDummyAtoms);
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
  auto dummyClusters = clusterOverlayDummyAtoms(allOvDetails, 0.44);
  std::vector<std::unique_ptr<details::OverlaidSynthon>> tmpAllOvDetails;
  for (const auto &cluster : dummyClusters) {
    tmpAllOvDetails.emplace_back(std::move(allOvDetails[cluster.front()]));
  }
  allOvDetails = std::move(tmpAllOvDetails);
}

void addOverlaidSynthonsToGrids(
    std::vector<std::unique_ptr<details::OverlaidSynthon>> &allOvDetails,
    details::OverlaidSynthonsGrid &dummyGrid,
    details::OverlaidSynthonsGrid &attachGrid) {
  int ii = 0;
  for (const auto &od : allOvDetails) {
    dummyGrid.addSynthon(od.get(), details::GridType::Dummy);
    attachGrid.addSynthon(od.get(), details::GridType::Attach);
    ++ii;
    // if (ii == 2) {
    //   break;
    // }
  }
}

void buildHits(details::OverlaidSynthonsGrid &dummyGrid,
               details::OverlaidSynthonsGrid &attachGrid) {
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
        std::cout << "  Synthon " << j << " : " << synth->synthonSetNum << " : "
                  << synth->synthonNum << " : " << synth->numDummyAtoms << " : "
                  << " :: " << synth->dummyCoords[0] << ", "
                  << synth->dummyCoords[1] << ", " << synth->dummyCoords[2]
                  << " :: " << MolToCXSmiles(*synth->getOverlaidSynthonMol())
                  << std::endl;
        for (unsigned int k = 0; k < synth->numDummyAtoms; ++k) {
          const auto *attachAtCds = synth->attachCoords.data() + 3 * k;
          const auto attachGridPt = dummyGrid.getGridPointIndex(attachAtCds);
          std::cout << "attachGrid Pt : " << attachGridPt << " at "
                    << attachAtCds[0] << ", " << attachAtCds[1] << ", "
                    << attachAtCds[2] << " dist from dummy : "
                    << squareDist(dCds.data(), attachAtCds) << std::endl;
          unsigned int ax, ay, az;
          dummyGrid.getGridIndices(attachGridPt, ax, ay, az);
          std::cout << "attach grid point : " << attachGridPt << " => " << ax
                    << ", " << ay << ", " << az << std::endl;
          const auto &attachSynths =
              dummyGrid.getGridPointContents(attachGridPt, 1);
          if (attachSynths.size()) {
            std::cout << " got " << attachSynths.size()
                      << " possible attachment sets" << std::endl;
            int iii = 0;
            for (const auto &attSynths : attachSynths) {
              for (const auto &attachSynth : *attSynths) {
                if (attachSynth->synthonSetNum == 1) {
                  // std::cout
                  //     << MolToCXSmiles(*attachSynth->getOverlaidSynthonMol())
                  //     << std::endl;
                  if (squareDist(synth->dummyCoords.data(),
                                 attachSynth->attachCoords.data()) < 0.25 &&
                      squareDist(synth->attachCoords.data(),
                                 attachSynth->dummyCoords.data()) < 0.25) {
                    std::cout << iii << " : " << attSynths->size()
                              << "  COULD be "
                              << attachSynth->synthon->getSmiles() << " :: "
                              << squareDist(synth->dummyCoords.data(),
                                            attachSynth->attachCoords.data())
                              << " and "
                              << squareDist(synth->attachCoords.data(),
                                            attachSynth->dummyCoords.data())
                              << std::endl;
                    std::cout
                        << MolToCXSmiles(*synth->getOverlaidSynthonMol())
                        << std::endl
                        << MolToCXSmiles(*attachSynth->getOverlaidSynthonMol())
                        << std::endl
                        << std::endl;
                    std::vector<const ROMol *> prodBits;
                    prodBits.push_back(synth->getOverlaidSynthonMol().get());
                    prodBits.push_back(
                        attachSynth->getOverlaidSynthonMol().get());
                    std::cout << prodBits.size() << " : " << prodBits.front()
                              << " : " << prodBits.back() << std::endl;
                    std::cout << MolToCXSmiles(*prodBits.front()) << std::endl;
                    std::cout << MolToCXSmiles(*prodBits.back()) << std::endl;
                    auto prod = details::buildProduct(prodBits);
                    std::cout << "Product : " << MolToCXSmiles(*prod)
                              << std::endl;
                  }
                }
              }
              ++iii;
            }
          }
        }
      }
    }
  }

#if 0
  for (std::uint64_t i = 0; i < dummyGrid.getGridSize(); ++i) {
    const auto &synths = dummyGrid.getGridPointContents(i);
    if (!synths) {
      continue;
    }
    unsigned int ix, iy, iz;
    attachGrid.getGridIndices(i, ix, iy, iz);

    const auto dCds = dummyGrid.getGridPointLoc(i);
    std::cout << "Dummy point " << i << " : " << ix << ", " << iy << ", " << iz
              << " has " << synths->size() << " synthons : " << dCds[0] << ", "
              << dCds[1] << ", " << dCds[2] << std::endl;
    for (size_t j = 0; j < synths->size(); ++j) {
      const auto synth = (*synths)[j];
      if (synth->synthonSetNum == 0) {
        std::cout << "  Synthon " << j << " : " << synth->synthonSetNum << " : "
                  << synth->synthonNum << " : " << synth->numDummyAtoms << " : "
                  << " :: " << synth->dummyCoords[0] << ", "
                  << synth->dummyCoords[1] << ", " << synth->dummyCoords[2]
                  << " :: " << MolToCXSmiles(*synth->getOverlaidSynthonMol())
                  << std::endl;
        std::cout << "sqDist : "
                  << squareDist(dCds.data(), synth->dummyCoords.data())
                  << std::endl;
        for (unsigned int k = 0; k < synth->numDummyAtoms; ++k) {
          const auto *attachAtCds = synth->attachCoords.data() + 3 * k;
          const auto attachGridPt = attachGrid.getGridPointIndex(attachAtCds);
          std::cout << "attachGrid Pt : " << attachGridPt << " at "
                    << attachAtCds[0] << ", " << attachAtCds[1] << ", "
                    << attachAtCds << " dist from dummy : "
                    << squareDist(dCds.data(), attachAtCds) << std::endl;
          unsigned int ax, ay, az;
          attachGrid.getGridIndices(attachGridPt, ax, ay, az);
          std::cout << "attach grid point : " << attachGridPt << " => " << ax
                    << ", " << ay << ", " << az << std::endl;
          const auto &attachSynths =
              dummyGrid.getGridPointContents(attachGridPt, 2);
          if (attachSynths.size()) {
            std::cout << " got " << attachSynths.size()
                      << " possible attachment sets" << std::endl;
          }
          for (const auto &attachSynths : attachSynths) {
            for (const auto &attachSynth : *attachSynths) {
              if (attachSynth->synthonSetNum == 1) {
                std::cout << MolToCXSmiles(
                                 *attachSynth->getOverlaidSynthonMol())
                          << std::endl;
                if (squareDist(synth->dummyCoords.data(),
                               attachSynth->attachCoords.data()) < 1.0 &&
                    squareDist(synth->attachCoords.data(),
                               attachSynth->dummyCoords.data()) < 1.0) {
                  std::cout << "  COULD be "
                            << attachSynth->synthon->getSmiles() << " :: "
                            << squareDist(synth->dummyCoords.data(),
                                          attachSynth->attachCoords.data())
                            << " and "
                            << squareDist(synth->attachCoords.data(),
                                          attachSynth->dummyCoords.data())
                            << std::endl;
                  std::cout
                      << MolToCXSmiles(*synth->getOverlaidSynthonMol())
                      << std::endl
                      << MolToCXSmiles(*attachSynth->getOverlaidSynthonMol())
                      << std::endl;
                }
              }
            }
          }
        }
      }
    }
  }
#endif
}

void processReaction(const std::shared_ptr<SynthonSet> &reaction,
                     const std::unique_ptr<SynthonShapeInput> &queryShape) {
  GaussianShape::ShapeOverlayOptions ovOpts;
  ovOpts.startMode = GaussianShape::StartMode::ROTATE_45_FRAGMENT;
  ovOpts.optimMode = GaussianShape::OptimMode::SHAPE_PLUS_COLOR;
  ovOpts.simAlpha = 0.05;
  ovOpts.simBeta = 0.95;

  // Two grids that will store the OverlaidSynthon objects, with the
  // OverlaidSynthons being at the grid point nearest their dummy atom and
  // attachment atoms.  The same OverlaidSynthon object may appear more than
  // once in a grid if there is more than one dummy atom.
  std::cout << "Making grids for "
            << MolToSmiles(*queryShape->getShapes().shapeToMol()) << std::endl;
  details::OverlaidSynthonsGrid dummyGrid(queryShape->getShapes(), 0.5);
  details::OverlaidSynthonsGrid attachGrid(queryShape->getShapes(), 0.5);

  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAtomNums;
  unsigned int numDummyAtoms = 0;
  std::array<unsigned int, MAX_CONNECTOR_NUM> dummyAttachAtoms;

  std::vector<std::unique_ptr<details::OverlaidSynthon>> allOvDetails;

  for (size_t i = 0; i < reaction->getSynthons().size(); ++i) {
    const auto synthonSet = reaction->getSynthons()[i];
    for (size_t m = 0; m < synthonSet.size(); ++m) {
      const auto &[synthonName, synthon] = synthonSet[m];
      // if (synthonName != "1-2" && synthonName != "2-1") {
      //   continue;
      // }
      std::cout << "doing " << i << " : " << synthonName << " : "
                << synthon->getSmiles() << std::endl;
      auto synthShapes = synthon->getShapes().get();
      GaussianShape::ShapeInput synthShapeCp(synthShapes->getShapes());
      std::vector<std::unique_ptr<details::OverlaidSynthon>> theseOvDetails;

      findDummyAtoms(synthShapeCp, dummyAtomNums, numDummyAtoms,
                     dummyAttachAtoms);
      std::cout << "num dummy atoms : " << numDummyAtoms << std::endl;
      for (unsigned int j = 0; j < synthShapeCp.getNumShapes(); ++j) {
        synthShapeCp.setActiveShape(j);
        RDGeom::Transform3D xform;
        // allOvs returns the combo score and transformation for each of
        // the start points that did the 2nd cycle of optimisation.
        std::vector<std::pair<double, RDGeom::Transform3D>> allOvs;
        (void)GaussianShape::AlignShape(queryShape->getShapes(), synthShapeCp,
                                        &xform, ovOpts, &allOvs);
        for (size_t k = 0; k < allOvs.size(); ++k) {
          auto thisOv = std::make_unique<details::OverlaidSynthon>(
              synthon, i, m, j, dummyAtomNums, dummyAttachAtoms, numDummyAtoms,
              allOvs[k].first, allOvs[k].second);
          theseOvDetails.emplace_back(std::move(thisOv));
        }
      }
      pruneOverlaidSynthons(theseOvDetails);
      for (const auto &od : theseOvDetails) {
        std::cout << "r\"" << MolToCXSmiles(*od->getOverlaidSynthonMol())
                  << "\"," << std::endl;
      }
      addOverlaidSynthonsToGrids(theseOvDetails, dummyGrid, attachGrid);
      allOvDetails.insert(allOvDetails.end(),
                          std::make_move_iterator(theseOvDetails.begin()),
                          std::make_move_iterator(theseOvDetails.end()));
    }
  }

  buildHits(dummyGrid, attachGrid);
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
    processReaction(reaction, dp_queryShape);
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