//
// Copyright (C) David Cosgrove 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

/*! \file OverlaidSynthonsGrid.h

 \brief contains a class for storing a grid of overlays of synthons onto
        the query.  Borrows extensively from UniformGrid3D.
 */

#ifndef RDKIT_OVERLAIDSYNTHONSGRID_H
#define RDKIT_OVERLAIDSYNTHONSGRID_H

#include <vector>

namespace RDKit {
class ROMol;

namespace SynthonSpaceSearch {
class ShapeInput;

namespace details {
struct OverlaidSynthon;

class OverlaidSynthonsGrid {
 public:
  OverlaidSynthonsGrid() = delete;
  // Only ever uses the active shape of the shape.
  OverlaidSynthonsGrid(GaussianShape::ShapeInput &shape, double spacing,
                       double padding = 4.0);
  // Make an empty grid of the given size.
  OverlaidSynthonsGrid(const double *origin, double spacing, unsigned int numX,
                       unsigned int numY, unsigned int numZ);
  OverlaidSynthonsGrid(const OverlaidSynthonsGrid &) = delete;
  OverlaidSynthonsGrid &operator=(const OverlaidSynthonsGrid &) = delete;
  OverlaidSynthonsGrid(OverlaidSynthonsGrid &&) = delete;
  OverlaidSynthonsGrid &operator=(OverlaidSynthonsGrid &&) = delete;
  ~OverlaidSynthonsGrid() = default;

  // Merge 2 grids of the same size, putting the contents into this.
  void mergeGrid(const OverlaidSynthonsGrid &other);

  std::uint64_t getGridSize() const { return d_numX * d_numY * d_numZ; }
  void getGridSizes(unsigned int &numX, unsigned int &numY,
                    unsigned int &numZ) const;

  const double *getOrigin() const { return d_origin; }
  double getSpacing() const { return d_spacing; }
  const std::unique_ptr<std::vector<const OverlaidSynthon *>> &
  getGridPointContents(std::uint64_t pointId) const;
  //! \brief get the contents at the grid point and +/- offset points either
  //! side.
  const std::vector<std::vector<const OverlaidSynthon *> *>
  getGridPointContents(std::uint64_t pointId, unsigned int offset) const;

  //! \brief Get the index of the grid point closest to point
  //!
  //! \return the integer index, -1 if the specified point is outside the grid
  std::int64_t getGridPointIndex(const double *point) const;

  //! \brief get the location of the specified grid point
  std::array<double, 3> getGridPointLoc(std::uint64_t pointId) const;

  //! \brief get the x, y, and z indices of a grid-point index
  //!
  void getGridIndices(std::uint64_t pointId, unsigned int &xi, unsigned int &yi,
                      unsigned int &zi) const;
  //! \brief get the index of the grid point given the x, y, z indices
  //!
  //! \return the integer value, -1 if the indices are outside the grid
  std::int64_t getGridIndex(unsigned int xi, unsigned int yi,
                            unsigned int zi) const;

  // Add the overlaid synthon to the grid.  It will possibly be added more
  // than once if it has more than 1 dummy atom.  It will only be added if
  // both the dummy and its corresponding attachment atom are in the grid.
  void addSynthon(const OverlaidSynthon *ovSynth);

 private:
  unsigned int d_numX, d_numY, d_numZ;
  double d_spacing{0.5};
  double d_origin[3];
  std::vector<std::unique_ptr<std::vector<const OverlaidSynthon *>>>
      d_overlaidSynthons;
};
}  // namespace details
}  // namespace SynthonSpaceSearch
}  // namespace RDKit
#endif  // RDKIT_OVERLAIDSYNTHONSGRID_H
