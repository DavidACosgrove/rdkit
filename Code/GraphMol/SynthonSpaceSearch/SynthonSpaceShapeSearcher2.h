//
// Copyright (C) David Cosgrove 2025.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

// This file declares a concrete class derived from SynthonSpaceSearcher
// that does shape similarity searching of the SynthonSpace using
// the GaussianShape module using a different algorithm form the
// original

#ifndef RDKIT_SYNTHONSPACESHAPESEARCHER2_H
#define RDKIT_SYNTHONSPACESHAPESEARCHER2_H

#include "RDGeneral/export.h"
#include "GraphMol/SynthonSpaceSearch/SynthonShapeInput.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearcher.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearchHelpers.h"

namespace RDKit {
namespace SynthonSpaceSearch {

class SynthonSpaceShapeSearcher2 : public SynthonSpaceSearcher {
 public:
  SynthonSpaceShapeSearcher2() = delete;
  SynthonSpaceShapeSearcher2(const ROMol &query,
                             const SynthonSpaceSearchParams &params,
                             SynthonSpace *space);

  SearchResults search(ThreadMode threadMode) override;
  std::vector<std::unique_ptr<SynthonSpaceHitSet>> searchFragSet(
      const std::vector<std::shared_ptr<ROMol>> &fragSet,
      const SynthonSet &reaction) const override;

 protected:
  double approxSimilarity(const SynthonSpaceHitSet *hitset,
                          const std::vector<size_t> &synthNums) const override {
    return 1.0;
  }

 private:
  // Shape for the query - only ever 1 conformer.
  std::unique_ptr<SynthonShapeInput> dp_queryShape;

  void buildQueryShape(const ROMol &mol,
                       std::vector<GaussianShape::CustomFeature> &allFeatures);
};
}  // namespace SynthonSpaceSearch
}  // namespace RDKit
#endif  // RDKIT_SYNTHONSPACESHAPESEARCHER2_H
