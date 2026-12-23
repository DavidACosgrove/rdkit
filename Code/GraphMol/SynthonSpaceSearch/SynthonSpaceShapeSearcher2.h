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
#include <boost/unordered/unordered_flat_map.hpp>

#include "RDGeneral/export.h"
#include "GraphMol/SynthonSpaceSearch/SynthonShapeInput.h"
#include "GraphMol/SynthonSpaceSearch/OverlaidSynthon.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceShapeSearcher.h"
#include "GraphMol/SynthonSpaceSearch/SynthonSpaceSearchHelpers.h"

namespace RDKit {
namespace SynthonSpaceSearch {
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

using AllOverLaidSynthons = boost::unordered_flat_map<
    const Synthon *, std::vector<std::unique_ptr<details::OverlaidSynthon>>>;

class SynthonSpaceShapeSearcher2 : public SynthonSpaceShapeSearcher {
 public:
  SynthonSpaceShapeSearcher2() = delete;
  SynthonSpaceShapeSearcher2(const ROMol &query,
                             const SynthonSpaceSearchParams &params,
                             SynthonSpace *space);

  SearchResults search(ThreadMode) override;
  // This must be created even though it is never used in this derived
  // class.
  std::vector<std::unique_ptr<SynthonSpaceHitSet>> searchFragSet(
      const std::vector<std::shared_ptr<ROMol>> &,
      const SynthonSet &) const override;

 protected:
  double approxSimilarity(const SynthonSpaceHitSet *,
                          const std::vector<size_t> &) const override {
    return 1.0;
  }

 private:
  // This is for controlling additions to bestInitHits in processPossHit.
  mutable std::mutex d_bestInitHitsMutex;
  // For each synthon, all overlays of it onto the query.  So that we only
  // do each overlay once no matter how many times the synthon appears in
  // reactions.
  AllOverLaidSynthons d_overlaidSynthons;

  std::vector<std::unique_ptr<ROMol>> buildMolHits(
      const std::vector<std::unique_ptr<PossibleHit>> &possHits);

  void initialProcessPossHits(
      const std::vector<std::unique_ptr<PossibleHit>> &possHits,
      boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
          &bestInitHits);
  void initialProcessPossHit(
      const PossibleHit &possHit,
      boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
          &bestInitHits);
  void initialProcessPossHitsThreaded(
      const std::vector<std::unique_ptr<PossibleHit>> &possHits,
      unsigned int numThreads,
      boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
          &bestInitHits);
  void initialProcessPossHitsPart(
      const std::vector<std::unique_ptr<PossibleHit>> &possHits,
      std::atomic<std::int64_t> &mostRecentPossHit,
      boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
          &bestInitHits);

  void finalProcessPossHits(
      const std::vector<std::unique_ptr<PossibleHit>> &possHits,
      boost::unordered_flat_map<std::string, std::unique_ptr<ROMol>>
          &&bestInitHits,
      std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>>
          &refinedHits);
  void finalProcessPossHit(const PossibleHit &possHit, const double simCutoff,
                           std::unique_ptr<ROMol> &hit);
  void finalProcessPossHitsThreaded(
      unsigned int numThreads, const double simCutoff,
      std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>>
          &refinedHits);
  void finalProcessPossHitsPart(
      const double simCutoff, std::atomic<std::int64_t> &mostRecentPossHit,
      std::vector<std::pair<PossibleHit *, std::unique_ptr<ROMol>>>
          &refinedHits);
};
}  // namespace SynthonSpaceSearch
}  // namespace RDKit
#endif  // RDKIT_SYNTHONSPACESHAPESEARCHER2_H
