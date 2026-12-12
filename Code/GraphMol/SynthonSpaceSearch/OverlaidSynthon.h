//
// Copyright (C) David Cosgrove 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

/*! \file OverlaidSynthon.h

 \brief contains a class for storing an overlay of synthons onto
        the query.
 */

#ifndef RDKIT_OVERLAIDSYNTHON_H
#define RDKIT_OVERLAIDSYNTHON_H

#include "GraphMol/SynthonSpaceSearch/Synthon.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearchHelpers.h"

namespace RDKit {
namespace SynthonSpaceSearch {
namespace details {
// This struct holds the details for a synthon that has been overlaid onto
// the query.  The transform moves the input synthon shape into the overlaid
// orientation.
struct OverlaidSynthon {
  OverlaidSynthon() = delete;
  OverlaidSynthon(const Synthon *synth, unsigned int synthSetNum,
                  unsigned int synthNum, unsigned int shpNum,
                  const std::array<unsigned int, MAX_CONNECTOR_NUM> &dAtoms,
                  const std::array<unsigned int, MAX_CONNECTOR_NUM> &aAtoms,
                  const std::array<unsigned int, MAX_CONNECTOR_NUM> &isoNums,
                  double score, const RDGeom::Transform3D &xf);
  OverlaidSynthon(const OverlaidSynthon &other) = delete;
  OverlaidSynthon(OverlaidSynthon &&) = delete;
  OverlaidSynthon &operator=(const OverlaidSynthon &) = delete;
  OverlaidSynthon &operator=(OverlaidSynthon &&) = delete;
  ~OverlaidSynthon() = default;

  const Synthon *synthon;
  unsigned int synthonSetNum;  // The number of the synthon set that this
  // synthon came from in this reaction.
  unsigned int synthonNum;  // The number of this synthon in the synthon set.
  unsigned int shapeNum;
  // The number of dummy atoms is held by synthon->numDummies
  std::array<unsigned int, MAX_CONNECTOR_NUM>
      dummyAtoms;  // The indices of the dummy atoms in the synthon shape
  std::array<unsigned int, MAX_CONNECTOR_NUM>
      dummyIsotopeNums;  // The isotope numbers of the dummy atoms
  std::array<unsigned int, MAX_CONNECTOR_NUM>
      attachAtoms;  // The indices of the atoms that the dummy atoms are
  // attached to
  // We are allowing for a maximum of MAX_CONNECTOR_NUM.
  std::array<double, 3 * MAX_CONNECTOR_NUM> dummyCoords;
  std::array<double, 3 * MAX_CONNECTOR_NUM> attachCoords;
  std::array<double, 3> centroid;
  double score;
  RDGeom::Transform3D xform;

  // Get molecule object in the overlaid orientation.
  std::unique_ptr<ROMol> getOverlaidSynthonMol() const;
};

}  // namespace details
}  // namespace SynthonSpaceSearch
}  // namespace RDKit

#endif  // RDKIT_OVERLAIDSYNTHON_H
