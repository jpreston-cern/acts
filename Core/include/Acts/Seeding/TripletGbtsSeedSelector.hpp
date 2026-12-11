// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/SeedContainer.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsSeedFit.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/TripletGbtsNodes.hpp"
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"
#include "Acts/Seeding/detail/TripletGbtsGraphTypes.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Acts::Experimental {

/// The seeds of the triplet GBTS graph (`TripletGbtsGraphBuilder`).
///
/// The seed candidates are found as GBTS finds them in its own graph
/// (`GraphBasedTrackSeeder`): from every edge, the best path inwards through
/// the links, fitted with the GBTS tracking filter. The selection is the
/// triplet graph's own. Its graph is dense, its links carry the quality of the
/// grid triplet they were made from, and a three space point seed of it was
/// already fitted and cut on, so it keeps a few triplets per middle space
/// point, calls a candidate a clone only against a single better one, and cuts
/// on the triplet quality.
///
/// The pixel space points of a path are searched inwards first, and its strip
/// space points then picked up outwards from the outermost pixel, with the
/// state the pixels gave (`GbtsTrackingFilter::update`, stepping outwards):
/// the pixel chains do not depend on a fit started in the strips, and the
/// strips are calibrated with a direction the pixels set. Chains of strips
/// alone are searched inwards, and end at their innermost strip edge.
class TripletGbtsSeedSelector {
 public:
  struct Config {
    // The path search, as `GraphBasedTrackSeeder::Config` has it.

    /// Longest chain of edges followed; edges in longer chains are left out.
    std::uint32_t maxChainLength = 15;
    /// Fewest edges on a path that make a seed: 2 for seeds of three space
    /// points.
    std::uint32_t minSeedLevel = 3;

    /// Field (Bz, Br) the tracking filter bends the paths in, and the
    /// radiation lengths it scatters them by, per step. The triplet graph's
    /// edges are not bin links of the geometry, so they share these; the
    /// defaults are those of a `GbtsBinConnection`.
    std::array<float, 2> magneticField = {2 * UnitConstants::T, 0.f};
    /// See `magneticField`.
    float radLen = 0.025f;
    /// If set, each filter step takes the field and radiation lengths of this
    /// geometry's bin link between the eta bins of its two nodes, filled for
    /// example with `GbtsGeometry::fillLinkFieldAndMaterial`, and
    /// `magneticField` and `radLen` where the geometry has no such link.
    std::shared_ptr<const GbtsGeometry> linkGeometry;
    /// A seed of pixel and strip space points, 4 or more, whose innermost
    /// space point has a chi2 (edgeFrameY plus z) above this against a fit of
    /// the others loses it, and that fit becomes the seed's: the innermost
    /// space point of such a seed is the one most often of another particle.
    /// The check refits the seed out-to-in, so it needs the seed fits
    /// (`createSeeds` with `outputFits`). 0 off.
    float maxInnermostChi2 = 0.f;

    // Seed splitting: a candidate of `minSplitSeedSize` to `maxSplitSeedSize`
    // space points below `maxSeedSplitEta` whose triplets disagree in
    // curvature by `maxInvRadDiff` or more is written as two seeds, without
    // its first and without its middle space point.

    /// See above; 0 switches the splitting off.
    float maxSeedSplitEta = 0.6;
    /// See above.
    std::uint32_t minSplitSeedSize = 4;
    /// See above.
    std::uint32_t maxSplitSeedSize = 5;
    /// See above.
    float maxInvRadDiff = 0.7e-2 / UnitConstants::m;

    /// A candidate is a clone when a single better candidate that was kept
    /// holds more than this fraction of its space points. Unlike the GBTS
    /// clone removal, better candidates between them do not count: in the
    /// dense triplet graph that removes a true three space point seed whenever
    /// two unrelated better candidates take one of its space points each.
    float hitShareThreshold = 0.49;

    /// Keep at most this many three space point candidates per middle node,
    /// those whose helix through the three passes closest to the interaction
    /// region in z (|z0|), before the clone removal. The filter's quality
    /// barely tells a true triplet from a fake one, which this does better.
    /// Zero for no limit.
    std::uint32_t maxTripletsPerMiddleNode = 0;
    /// Also drop a three space point candidate that shares any space point
    /// with a kept better candidate of four or more: most often the same
    /// track, seeded again from a piece of it.
    bool dropTripletsSharingLonger = false;
    /// The minimum triplet quality of a seed of three space points per bin of
    /// its lever arm (the radial distance from its inner to its outer space
    /// point), the bin edges in `tripletQualityLeverEdges` and one value per
    /// bin in `minTripletQualityPerLever`; no cut outside the edges, none if
    /// empty. Applied after the clone removal, in which such a seed still
    /// takes part. Most such seeds find no track, the low quality ones least
    /// often, and a triplet with a long lever arm needs a higher quality to be
    /// worth following.
    std::vector<float> tripletQualityLeverEdges;
    /// See `tripletQualityLeverEdges`.
    std::vector<float> minTripletQualityPerLever;

    /// A path with both pixel and strip space points but fewer than
    /// `mixedFewPixels` pixel ones needs at least `mixedMinStrips` strip ones:
    /// one or two loosely constrained strip points line up by chance, and
    /// nearly every such short path finds no track. 0 switches it off.
    std::uint32_t mixedMinStrips = 0;
    /// See `mixedMinStrips`.
    std::uint32_t mixedFewPixels = 4;
  };

  /// @param config The configuration
  /// @param logger Logging instance
  explicit TripletGbtsSeedSelector(
      const Config& config,
      std::unique_ptr<const Logger> logger =
          getDefaultLogger("TripletGbtsSeedSelector", Logging::Level::INFO));

  /// Create the seeds of a triplet graph.
  /// @param nodes The nodes of the graph
  /// @param graph The graph, ordered outside in
  /// @param filter Tracking filter fitting the paths
  /// @param outputSeeds Container the seeds are added to
  /// @param outputFits Fit of the tracking filter to each seed written, if not
  ///        null
  void createSeeds(
      const TripletGbtsNodes& nodes, const detail::TripletGbtsGraph& graph,
      const GbtsTrackingFilter& filter, SeedContainer& outputSeeds,
      std::vector<std::optional<GbtsSeedFit>>* outputFits = nullptr) const;

  /// @return The configuration
  const Config& config() const { return m_cfg; }

 private:
  /// A fitted path: the filter's state and the path's edges from its head
  /// inwards.
  struct FittedPath {
    detail::GbtsEdgeState state;
    std::vector<std::uint32_t> edges;
  };

  /// A path made a seed candidate.
  struct SeedCandidate {
    /// Graph nodes of the path, innermost first.
    std::vector<SpacePointIndex> nodes;
    /// Edges of the path, the head edge first.
    std::vector<std::uint32_t> edges;
    /// Minus the filter's score per space point: lower is better.
    float quality{};
    /// cot(theta) of the fit.
    float cotTheta{};
    /// Written as two seeds, see `maxSeedSplitEta`.
    bool forSeedSplitting{};
    /// Not written.
    bool rejected{};
    /// The fit, at the innermost node, if asked for.
    std::optional<GbtsSeedFit> fit;
  };

  /// The candidates of an event.
  struct SeedCandidates {
    /// The candidates, in the order of their head edges.
    std::vector<SeedCandidate> candidates;
    /// (quality, index into `candidates`), the best first.
    std::vector<std::pair<float, std::uint32_t>> ranking;
  };

  /// The chain lengths of a graph's edges.
  struct ChainLevels {
    /// Length of the longest chain from an edge outwards, the edge included;
    /// above `maxChainLength` for an edge left out.
    std::vector<std::uint32_t> level;
    /// The most edges on a chain from an edge inwards to a root, stepping one
    /// level up at a time, the edge included; 0 for an edge left out.
    std::vector<std::uint32_t> edgesToRoot;
  };

  /// @param graph The graph, ordered outside in
  /// @return The chain lengths of its edges
  ChainLevels chainLevels(const detail::TripletGbtsGraph& graph) const;

  /// The best fitted path per head edge: the pixels inwards and the strips
  /// outwards, with the `mixedMinStrips` cut.
  /// @param nodeView View of the nodes
  /// @param graph The graph, ordered outside in
  /// @param filter Tracking filter fitting the paths
  /// @return The fitted paths, in the order of their head edges
  std::vector<FittedPath> findPaths(const detail::GbtsNodeView& nodeView,
                                    const detail::TripletGbtsGraph& graph,
                                    const GbtsTrackingFilter& filter) const;

  /// The candidates of the fitted paths, ranked, with their fits at the
  /// innermost node if asked for.
  /// @param nodeView View of the node positions and layers
  /// @param graph The graph, ordered outside in
  /// @param filter Tracking filter, which fitted the paths
  /// @param paths The fitted paths
  /// @param withFits Whether to make the candidates' fits
  /// @return The candidates and their ranking
  SeedCandidates makeSeedCandidates(const detail::GbtsNodeView& nodeView,
                                    const detail::TripletGbtsGraph& graph,
                                    const GbtsTrackingFilter& filter,
                                    std::vector<FittedPath> paths,
                                    bool withFits) const;

  /// The curvature of the circle through three nodes.
  float estimateCurvature(const detail::GbtsNodeView& nodeView,
                          const std::array<SpacePointIndex, 3>& nodes) const;

  /// Reject the three space point candidates beyond
  /// `maxTripletsPerMiddleNode` on their middle node, and take them out of
  /// the ranking.
  void capTripletsPerMiddleNode(const detail::GbtsNodeView& nodeView,
                                std::uint32_t nNodes,
                                SeedCandidates& candidates) const;

  /// Reject the clones (`hitShareThreshold`, `dropTripletsSharingLonger`).
  void markClonesPairwise(std::uint32_t nNodes,
                          SeedCandidates& candidates) const;

  /// Per candidate, whether it is a seed of three space points below the
  /// triplet quality cut.
  std::vector<bool> belowTripletQuality(const detail::GbtsNodeView& nodeView,
                                        const detail::TripletGbtsGraph& graph,
                                        const SeedCandidates& candidates) const;

  /// Write the candidates not rejected, in the order of their ranking.
  void writeSeeds(const SeedCandidates& candidates,
                  std::span<const SpacePointIndex> spacePointIndices,
                  SeedContainer& outputSeeds,
                  std::vector<std::optional<GbtsSeedFit>>* outputFits) const;

  const Logger& logger() const { return *m_logger; }

  Config m_cfg;

  /// The field and material of every step of the tracking filter, from
  /// `Config::magneticField` and `Config::radLen`
  GbtsBinLink m_link;
  /// The bin links of `Config::linkGeometry` by (inner bin, outer bin)
  std::unordered_map<std::uint64_t, const GbtsBinLink*> m_binLinks;

  /// The field and material of a filter step between two nodes
  /// @param nodeView View of the node positions and layers
  /// @param inner Inner node of the step
  /// @param outer Outer node of the step
  /// @return The bin link of `Config::linkGeometry`, or `m_link`
  const GbtsBinLink& linkFor(const detail::GbtsNodeView& nodeView,
                             SpacePointIndex inner,
                             SpacePointIndex outer) const;
  std::unique_ptr<const Logger> m_logger;
};

}  // namespace Acts::Experimental
