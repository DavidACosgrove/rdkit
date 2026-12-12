//
// Copyright (C) David Cosgrove 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include "GraphMol/SynthonSpaceSearch/OverlaidSynthon.h"

#include "GraphMol/MolTransforms/MolTransforms.h"

namespace RDKit {
namespace SynthonSpaceSearch {
namespace details {

OverlaidSynthon::OverlaidSynthon(
    const Synthon *synth, unsigned int synthSetNum, unsigned int synthNum,
    unsigned int shpNum,
    const std::array<unsigned int, MAX_CONNECTOR_NUM> &dAtoms,
    const std::array<unsigned int, MAX_CONNECTOR_NUM> &aAtoms,
    const std::array<unsigned int, MAX_CONNECTOR_NUM> &isoNums, double score,
    const RDGeom::Transform3D &xf)
    : synthon(synth),
      synthonSetNum(synthSetNum),
      synthonNum(synthNum),
      shapeNum(shpNum),
      dummyAtoms(dAtoms),
      dummyIsotopeNums(isoNums),
      attachAtoms(aAtoms),
      score(score),
      xform(xf) {
  std::array<double, 3 * MAX_CONNECTOR_NUM> tmpDummyCoords1;
  std::array<double, 3 * MAX_CONNECTOR_NUM> tmpAttachCoords1;
  const auto &shapeCoords = synth->getShapes()->getShapes().getCoords(shapeNum);
  for (unsigned int l = 0; l < synthon->getNumDummies(); ++l) {
    const unsigned int dNum = 3 * dummyAtoms[l];
    tmpDummyCoords1[3 * l] = shapeCoords[dNum];
    tmpDummyCoords1[3 * l + 1] = shapeCoords[dNum + 1];
    tmpDummyCoords1[3 * l + 2] = shapeCoords[dNum + 2];
    const unsigned int aNum = 3 * attachAtoms[l];
    tmpAttachCoords1[3 * l] = shapeCoords[aNum];
    tmpAttachCoords1[3 * l + 1] = shapeCoords[aNum + 1];
    tmpAttachCoords1[3 * l + 2] = shapeCoords[aNum + 2];
  }
  GaussianShape::applyTransformToShape(tmpDummyCoords1.data(),
                                       dummyCoords.data(),
                                       synthon->getNumDummies(), xform);
  GaussianShape::applyTransformToShape(tmpAttachCoords1.data(),
                                       attachCoords.data(),
                                       synthon->getNumDummies(), xform);
  std::array<double, 3> tmpCentroid{0.0, 0.0, 0.0};
  for (unsigned int l = 0;
       l < 3 * synth->getShapes()->getShapes().getNumAtoms(); l += 3) {
    tmpCentroid[0] += shapeCoords[l];
    tmpCentroid[1] += shapeCoords[l + 1];
    tmpCentroid[2] += shapeCoords[l + 2];
  }
  tmpCentroid[0] /=
      static_cast<double>(synth->getShapes()->getShapes().getNumAtoms());
  tmpCentroid[1] /=
      static_cast<double>(synth->getShapes()->getShapes().getNumAtoms());
  tmpCentroid[2] /=
      static_cast<double>(synth->getShapes()->getShapes().getNumAtoms());
  GaussianShape::applyTransformToShape(tmpCentroid.data(), centroid.data(), 1,
                                       xform);
}

std::unique_ptr<ROMol> OverlaidSynthon::getOverlaidSynthonMol() const {
  auto mol =
      synthon->getShapes()->getShapes().shapeToMol(false, true, shapeNum);
  MolTransforms::transformConformer(mol->getConformer(), xform);
  return mol;
}

}  // namespace details
}  // namespace SynthonSpaceSearch
}  // namespace RDKit
