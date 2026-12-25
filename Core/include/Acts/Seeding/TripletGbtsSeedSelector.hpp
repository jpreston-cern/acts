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

/// Makes the seeds of the triplet GBTS graph (`TripletGbtsGraphBuilder`).
///
/// As in `GraphBasedTrackSeeder`, the candidate of an edge is its best path
/// inwards, fitted with the GBTS tracking filter. Pixels are searched inwards
/// first, and the strips then picked up outwards from the outermost pixel;
/// chains of strips alone are searched inwards.
///
/// The selection is its own, as the graph is dense: a few triplets per middle
/// space point, and a clone is judged against a single better candidate.
class TripletGbtsSeedSelector {
 public:
  struct Config {
    // The path search, as `GraphBasedTrackSeeder::Config` has it.

    /// Longest chain of edges followed; edges in longer chains are left out.
    std::uint32_t maxChainLength = 15;
    /// Fewest edges on a path that make a seed: 2 for seeds of three space
    /// points.
    std::uint32_t minSeedLevel = 3;

    /// Field (Bz, Br) and radiation lengths of every step of the tracking
    /// filter, unless `linkGeometry` gives them.
    std::array<float, 2> magneticField = {2 * UnitConstants::T, 0.f};
    /// See `magneticField`.
    float radLen = 0.025f;
    /// If set, each filter step takes the field and radiation lengths of this
    /// geometry's bin link between its two nodes, where there is one (see
    /// `GbtsGeometry::fillLinkFieldAndMaterial`).
    std::shared_ptr<const GbtsGeometry> linkGeometry;

    // The fits of the seeds of 4 or more space points, which need the seed
    // fits (`createSeeds` with `outputFits`).

    /// Calibrate a seed's strip space points again with the direction of its
    /// fit, and refit it with them.
    bool recalibrateStrips = false;

    /// A candidate is a clone when a single better one that was kept holds more
    /// than this fraction of its space points. Better candidates do not add up:
    /// in this dense graph two unrelated ones often share one point each.
    float hitShareThreshold = 0.49f;
    /// Write each head edge's second best path of at least this many space
    /// points after all other seeds, uncut, as a backup for the track finding.
    /// 0 for off.
    std::uint32_t secondBestMinSize = 0;

    /// Keep at most this many three space point candidates per middle node, the
    /// best ranked (path score), before the clone removal. Zero for no limit.
    std::uint32_t maxTripletsPerMiddleNode = 0;

    /// A path of both kinds with fewer than `mixedFewPixels` pixel space points
    /// needs at least this many strip ones, as one or two line up by chance. 0
    /// for off.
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
  ///        null, at the seed's innermost space point: a seed searched
  ///        inwards, of pixel or of strip space points alone, has its
  ///        search's fit; one of both, whose strips the search picks up
  ///        outwards, a refit out-to-in over all its space points, the chi2
  ///        cuts off, and none if the refit fails or the seed has fewer than
  ///        4 space points
  /// @param outputNumSecondBest If given, the number of second best paths,
  ///        the last seeds written
  void createSeeds(
      const TripletGbtsNodes& nodes, const detail::TripletGbtsGraph& graph,
      const GbtsTrackingFilter& filter, SeedContainer& outputSeeds,
      std::vector<std::optional<GbtsSeedFit>>* outputFits = nullptr,
      std::size_t* outputNumSecondBest = nullptr) const;

  /// @return The configuration
  const Config& config() const { return m_cfg; }

 private:
  class PathSearch;

  /// A fitted path: the filter's state and the path's edges from its head
  /// inwards.
  struct FittedPath {
    detail::GbtsEdgeState state;
    std::vector<std::uint32_t> edges;
    /// A head's second best path (`secondBestMinSize`).
    bool secondBest{};
  };

  /// A path made a seed candidate.
  struct SeedCandidate {
    /// Graph nodes of the path, innermost first.
    std::vector<SpacePointIndex> nodes;
    /// Edges of the path, the head edge first.
    std::vector<std::uint32_t> edges;
    /// Minus the filter's score per space point: lower is better.
    float seedQuality{};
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
    /// The same for the second best paths, written after all other seeds.
    std::vector<std::pair<float, std::uint32_t>> secondBestRanking;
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

  /// Reject the three space point candidates beyond
  /// `maxTripletsPerMiddleNode` on their middle node, and take them out of
  /// the ranking.
  void capTripletsPerMiddleNode(std::uint32_t nNodes,
                                SeedCandidates& candidates) const;

  /// Reject the clones (`hitShareThreshold`).
  void markClonesPairwise(std::uint32_t nNodes,
                          SeedCandidates& candidates) const;

  /// The grid triplet quality of the three space point candidates' one link,
  /// onto their fits (`GbtsSeedFit::tripletQuality`).
  static void attachTripletQuality(const detail::TripletGbtsGraph& graph,
                                   SeedCandidates& candidates);

  /// Write the candidates not rejected, in the order of their ranking.
  void writeSeeds(const SeedCandidates& candidates,
                  std::span<const SpacePointIndex> spacePointIndices,
                  SeedContainer& outputSeeds,
                  std::vector<std::optional<GbtsSeedFit>>* outputFits) const;

  /// An out-to-in refit of a seed over all its nodes, the chi2 cuts off.
  /// @param nodeView View of the node positions and layers
  /// @param filter Tracking filter
  /// @param nodes The seed's nodes, innermost first, at least 2
  /// @param directions Directions to calibrate the strip nodes with, if not
  ///        null
  /// @return The state at the innermost node, if every update went through
  ///         and its circle has not turned past the head's normal
  std::optional<detail::GbtsEdgeState> refit(
      const detail::GbtsNodeView& nodeView, const GbtsTrackingFilter& filter,
      std::span<const SpacePointIndex> nodes,
      const detail::GbtsStripDirections* directions) const;

  /// @param nodeView View of the node positions and layers
  /// @param nodes The seed's nodes, innermost first
  /// @param state A fit of the seed at its innermost node
  /// @return The fit's direction at each strip node, and its uncertainty
  detail::GbtsStripDirections stripDirections(
      const detail::GbtsNodeView& nodeView,
      std::span<const SpacePointIndex> nodes,
      const detail::GbtsEdgeState& state) const;

  /// @param filter The tracking filter the state is of
  /// @param state A filter state
  /// @param pathScore The seed's score in the search
  /// @return The seed fit of the state, at its node
  static GbtsSeedFit fitOf(const GbtsTrackingFilter& filter,
                           const detail::GbtsEdgeState& state, float pathScore);

  /// The field and material of a filter step between two nodes
  /// @param nodeView View of the node positions and layers
  /// @param inner Inner node of the step
  /// @param outer Outer node of the step
  /// @return The bin link of `Config::linkGeometry`, or `m_link`
  const GbtsBinLink& linkFor(const detail::GbtsNodeView& nodeView,
                             SpacePointIndex inner,
                             SpacePointIndex outer) const;

  /// @return The key of `m_binLinks` of a pair of eta bins
  static std::uint64_t binPairKey(std::uint32_t innerBin,
                                  std::uint32_t outerBin) {
    return (static_cast<std::uint64_t>(innerBin) << 32) | outerBin;
  }

  const Logger& logger() const { return *m_logger; }

  Config m_cfg;
  /// The field and material of every step of the tracking filter, from
  /// `Config::magneticField` and `Config::radLen`
  GbtsBinLink m_link;
  /// The bin links of `Config::linkGeometry` by (inner bin, outer bin)
  std::unordered_map<std::uint64_t, const GbtsBinLink*> m_binLinks;
  std::unique_ptr<const Logger> m_logger;
};

}  // namespace Acts::Experimental
