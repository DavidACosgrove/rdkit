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

#include <boost/container/small_vector.hpp>

#include "RDGeneral/export.h"
#include "GraphMol/SynthonSpaceSearch/SynthonShapeInput.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceShapeSearcher.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearchHelpers.h"

namespace RDKit {
namespace SynthonSpaceSearch {
namespace details {
struct OverlaidSynthon;
}
struct PossibleHit {
  PossibleHit(boost::container::small_vector<std::unique_ptr<ROMol>,
                                             MAX_CONNECTOR_NUM> &&mBits,
              boost::container::small_vector<const details::OverlaidSynthon *,
                                             MAX_CONNECTOR_NUM> &ovSynths,
              std::string mName, double sc, const std::string *rId,
              std::vector<const std::string *> &sNames)
      : molBits(std::move(mBits)),
        ovSynthons(ovSynths),
        molName(mName),
        score(sc),
        reactionId(rId),
        synthonNames(sNames) {}

  boost::container::small_vector<std::unique_ptr<ROMol>, MAX_CONNECTOR_NUM>
      molBits;
  boost::container::small_vector<const details::OverlaidSynthon *,
                                 MAX_CONNECTOR_NUM>
      ovSynthons;
  std::string molName;
  double score;
  const std::string *reactionId;
  std::vector<const std::string *> synthonNames;
};

class SynthonSpaceShapeSearcher2 : public SynthonSpaceShapeSearcher {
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
  std::vector<std::unique_ptr<ROMol>> buildMolHits(
      const std::vector<std::unique_ptr<PossibleHit>> &possHits);
};
}  // namespace SynthonSpaceSearch
}  // namespace RDKit
#endif  // RDKIT_SYNTHONSPACESHAPESEARCHER2_H
