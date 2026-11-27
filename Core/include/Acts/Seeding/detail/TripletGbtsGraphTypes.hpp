// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/Types.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"

#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace Acts::Experimental::detail {

/// Maximum number of inner neighbour edges linked to per triplet graph edge.
/// The prompt graph keeps every neighbour; without the beamline constraint many
/// more triplets share a doublet, so the triplet graph caps them.
static constexpr std::uint32_t kTripletGbtsMaxEdgeNeighbours = 25;

//! [triplet edge]
/// A doublet at least one triplet passed through, which is all the graph
/// keeps: the two nodes. The links are held by the graph.
struct TripletGbtsEdge final {
  TripletGbtsEdge() = default;

  /// Constructor
  /// @param n1_ Inner node index
  /// @param n2_ Outer node index
  /// @param expEta_ exp(eta) of the edge, the first fit parameter
  TripletGbtsEdge(SpacePointIndex n1_, SpacePointIndex n2_, float expEta_)
      : n1{n1_}, n2{n2_}, expEta(expEta_) {}

  /// Inner node of the edge
  SpacePointIndex n1{kSpacePointIndexInvalid};
  /// Outer node of the edge
  SpacePointIndex n2{kSpacePointIndexInvalid};

  /// exp(eta) of the doublet, from the chord between its two nodes. All a
  /// triplet graph's edge knows about itself before a triplet fit.
  float expEta{};
};
//! [triplet edge]

/// The triplet graph: its edges and, per edge, the links to its inner
/// neighbours.
///
/// Every edge comes before its inner neighbours, so that one pass in edge
/// order sees an edge before the edges it links to.
struct TripletGbtsGraph {
  /// The graph edges, the doublets of the triplets.
  std::vector<TripletGbtsEdge> edgeStorage;

  /// The inner neighbours of edge `e` are `neighbours[neighbourOffsets[e]]` up
  /// to, not including, `neighbours[neighbourOffsets[e + 1]]`, in the order
  /// they were linked.
  std::vector<std::uint32_t> neighbourOffsets;
  /// Inner neighbour edges of all edges, see `neighbourOffsets`.
  std::vector<std::uint32_t> neighbours;
  /// Quality of the triplet each link of `neighbours` was made from, in the
  /// same order; NaN for a link not made from one. Empty if none was given.
  std::vector<float> linkQuality;

  /// Number of doublets in a triplet, all kept as edges.
  std::uint32_t nDoublets = 0;

  /// The inner neighbour edges of an edge
  /// @param edge Index of the edge in `edgeStorage`
  /// @return The indices of its inner neighbours
  std::span<const std::uint32_t> innerNeighbours(std::uint32_t edge) const {
    return std::span(neighbours)
        .subspan(neighbourOffsets[edge],
                 neighbourOffsets[edge + 1] - neighbourOffsets[edge]);
  }
};

/// Hand the edges and their links to the graph with every edge before the
/// edges it links to, the order the seeder reads it in. Edges in a closed loop
/// of links, and those only reached through one, are left out.
/// @param graph The graph, its edges in the order they were created
/// @param links The links as they were made, outer edge first
/// @param linkQuality Quality of each link, in the order of `links`, handed
///        to the graph as `linkQuality`; empty for none
/// @return The number of edges left out
std::uint32_t orderOutsideIn(
    TripletGbtsGraph& graph,
    const std::vector<std::pair<std::uint32_t, std::uint32_t>>& links,
    std::span<const float> linkQuality = {});

}  // namespace Acts::Experimental::detail
