//
// Copyright (C) David Cosgrove 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include "GraphMol/FileParsers/MolWriters.h"
#include "GraphMol/GaussianShape/ShapeInput.h"
#include "GraphMol/SmilesParse/SmilesWrite.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthon.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthonsGrid.h"

namespace RDKit {
namespace SynthonSpaceSearch {
namespace details {

OverlaidSynthonsGrid::OverlaidSynthonsGrid(GaussianShape::ShapeInput &shape,
                                           double spacing, double padding)
    : d_spacing(spacing) {
  PRECONDITION(shape.getNumShapes() > 0,
               "Molecule must have at least 1 conformer.");
  double mins[3], maxs[3];
  auto extremes = shape.calcExtremes();
  const auto &cds = shape.getCoords();
  mins[0] = cds[3 * extremes[0]];
  mins[1] = cds[3 * extremes[1] + 1];
  mins[2] = cds[3 * extremes[2] + 2];
  maxs[0] = cds[3 * extremes[3]];
  maxs[1] = cds[3 * extremes[4] + 1];
  maxs[2] = cds[3 * extremes[5] + 2];
  std::cout << "shape extremes : " << mins[0] << " " << mins[1] << " "
            << mins[2] << " and " << maxs[0] << " " << maxs[1] << " " << maxs[2]
            << std::endl;

  d_origin[0] = mins[0] - padding;
  d_origin[1] = mins[1] - padding;
  d_origin[2] = mins[2] - padding;
  d_numX = 1 + (maxs[0] - mins[0] + 2 * padding) / d_spacing;
  d_numY = 1 + (maxs[1] - mins[1] + 2 * padding) / d_spacing;
  d_numZ = 1 + (maxs[2] - mins[2] + 2 * padding) / d_spacing;
  std::cout << "origin : " << d_origin[0] << ", " << d_origin[1] << ", "
            << d_origin[2] << std::endl;
  d_overlaidSynthons.resize(d_numX * d_numY * d_numZ);
}

OverlaidSynthonsGrid::OverlaidSynthonsGrid(const double *origin, double spacing,
                                           unsigned int numX, unsigned int numY,
                                           unsigned int numZ)
    : d_numX(numX), d_numY(numY), d_numZ(numZ), d_spacing(spacing) {
  d_origin[0] = origin[0];
  d_origin[1] = origin[1];
  d_origin[2] = origin[2];
  d_overlaidSynthons.resize(d_numX * d_numY * d_numZ);
}

void OverlaidSynthonsGrid::mergeGrid(const OverlaidSynthonsGrid &other) {
  // Check the sizes.  It's not very useful if they don't also have the
  // same origins and spacing, but not a catastrophic error.
  PRECONDITION(d_numX == other.d_numX && d_numY == other.d_numY &&
                   d_numZ == other.d_numZ,
               "Grids not same size.");
  for (size_t i = 0; i < d_numX * d_numY * d_numZ; ++i) {
    if (other.d_overlaidSynthons[i]) {
      if (!d_overlaidSynthons[i]) {
        d_overlaidSynthons[i] =
            std::make_unique<std::vector<const OverlaidSynthon *>>();
      }
      d_overlaidSynthons[i]->reserve(d_overlaidSynthons[i]->size() +
                                     other.d_overlaidSynthons[i]->size());
      d_overlaidSynthons[i]->insert(d_overlaidSynthons[i]->end(),
                                    other.d_overlaidSynthons[i]->begin(),
                                    other.d_overlaidSynthons[i]->end());
    }
  }
}

void OverlaidSynthonsGrid::getGridSizes(unsigned int &numX, unsigned int &numY,
                                        unsigned int &numZ) const {
  numX = d_numX;
  numY = d_numY;
  numZ = d_numZ;
}

const std::unique_ptr<std::vector<const OverlaidSynthon *>> &
OverlaidSynthonsGrid::getGridPointContents(std::uint64_t pointId) const {
  if (pointId >= d_numX * d_numY * d_numZ) {
    throw IndexErrorException(pointId);
  }
  return d_overlaidSynthons[pointId];
}

const std::vector<std::vector<const OverlaidSynthon *> *>
OverlaidSynthonsGrid::getGridPointContents(std::uint64_t pointId,
                                           unsigned int offset) const {
  if (pointId >= d_numX * d_numY * d_numZ) {
    throw IndexErrorException(pointId);
  }
  auto starter = [&offset](unsigned int a) -> unsigned int {
    return a < offset ? 0 : a - offset;
  };
  auto stopper = [&offset](unsigned int a, unsigned int num) -> unsigned int {
    return a + offset < num ? a + offset + 1 : num;
  };
  std::vector<std::vector<const OverlaidSynthon *> *> res;
  unsigned int xi, yi, zi;
  getGridIndices(pointId, xi, yi, zi);
  for (unsigned int i = starter(xi); i < stopper(xi, d_numX); ++i) {
    for (unsigned int j = starter(yi); j < stopper(yi, d_numY); ++j) {
      for (unsigned int k = starter(zi); k < stopper(zi, d_numZ); ++k) {
        auto gridPoint = getGridIndex(i, j, k);
        if (d_overlaidSynthons[gridPoint]) {
          // std::cout << i << ", " << j << ", " << k
          //           << " :: " << d_overlaidSynthons[gridPoint]->size()
          //           << std::endl;
          res.push_back(d_overlaidSynthons[gridPoint].get());
        }
      }
    }
  }
  return res;
}

std::int64_t OverlaidSynthonsGrid::getGridPointIndex(
    const double *point) const {
  std::array<double, 3> adjPoint{point[0] - d_origin[0], point[1] - d_origin[1],
                                 point[2] - d_origin[2]};
  adjPoint[0] /= d_spacing;
  adjPoint[1] /= d_spacing;
  adjPoint[2] /= d_spacing;
  int xi = static_cast<int>(floor(adjPoint[0] + 0.5));
  int yi = static_cast<int>(floor(adjPoint[1] + 0.5));
  int zi = static_cast<int>(floor(adjPoint[2] + 0.5));

  if ((xi < 0) || (xi >= static_cast<int>(d_numX))) {
    return -1;
  }
  if ((yi < 0) || (yi >= static_cast<int>(d_numY))) {
    return -1;
  }
  if ((zi < 0) || (zi >= static_cast<int>(d_numZ))) {
    return -1;
  }
  return (zi * d_numX * d_numY + yi * d_numX + xi);
}

std::array<double, 3> OverlaidSynthonsGrid::getGridPointLoc(
    std::uint64_t pointId) const {
  if (pointId >= d_numX * d_numY * d_numZ) {
    throw IndexErrorException(pointId);
  }
  std::array<double, 3> res;
  res[0] = d_origin[0] + (pointId % d_numX) * d_spacing;
  // the rounding here is intentional, we want the coordinates of a grid point
  res[1] =
      d_origin[1] +
      static_cast<double>((pointId % (d_numX * d_numY)) / d_numX) * d_spacing;
  res[2] = d_origin[2] +
           static_cast<double>(pointId / (d_numX * d_numY)) * d_spacing;

  return res;
}

void OverlaidSynthonsGrid::getGridIndices(std::uint64_t pointId,
                                          unsigned int &xi, unsigned int &yi,
                                          unsigned int &zi) const {
  if (pointId >= d_numX * d_numY * d_numZ) {
    throw IndexErrorException(pointId);
  }
  xi = pointId % d_numX;
  yi = (pointId % (d_numX * d_numY)) / d_numX;
  zi = pointId / (d_numX * d_numY);
}

std::int64_t OverlaidSynthonsGrid::getGridIndex(unsigned int xi,
                                                unsigned int yi,
                                                unsigned int zi) const {
  if (xi >= d_numX || yi >= d_numY || zi >= d_numZ) {
    return -1;
  }
  return (zi * d_numX * d_numY + yi * d_numX + xi);
}

void OverlaidSynthonsGrid::addSynthon(const OverlaidSynthon *ovSynth) {
  for (unsigned i = 0; i < ovSynth->synthon->getNumDummies(); ++i) {
    auto idx = getGridPointIndex(ovSynth->dummyCoords.data() + 3 * i);
    // If idx was -1, it was outside the grid and therefore not of interest.
    if (idx != -1) {
      // Also check the corresponding attach atom.  If that's not in the grid
      // it's also not a useful addition.
      auto attachIdx = getGridPointIndex(ovSynth->attachCoords.data() + 3 * i);
      if (attachIdx != -1) {
        if (!d_overlaidSynthons[idx]) {
          d_overlaidSynthons[idx] =
              std::make_unique<std::vector<const OverlaidSynthon *>>();
        }
        d_overlaidSynthons[idx]->push_back(ovSynth);
      }
    }
  }
}

}  // namespace details
}  // namespace SynthonSpaceSearch
}  // namespace RDKit