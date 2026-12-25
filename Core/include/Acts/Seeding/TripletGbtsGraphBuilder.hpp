// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsGridTripletSearch.hpp"
#include "Acts/Seeding/TripletGbtsNodes.hpp"
#include "Acts/Seeding/detail/TripletGbtsGraphTypes.hpp"

#include <array>
#include <cstdint>

namespace Acts::Experimental {

/// Builds the large radius GBTS graph from grid triplets of the strip nodes.
///
/// Each distinct pair of space points in the triplets is an edge, and each
/// triplet links its outer edge to its inner one. The graph can be extended
/// into the pixel nodes. `TripletGbtsSeedSelector` makes the seeds from it.
///
/// Cheap to construct: make one per event.
class TripletGbtsGraphBuilder {
 public:
  /// Edge type of the graph
  using EdgeType = detail::TripletGbtsEdge;

  /// Window of the pixel nodes an edge may link to
  struct PixelWindow {
    /// Azimuthal window around the outer node of the new edge
    float phi = 0.06f * UnitConstants::rad;
    /// dz/dr match of the new edge to the edge: this plus `maxRelDeltaTau`
    /// times the edge's dz/dr
    float maxDeltaTau = 0.05f;
    /// See `maxDeltaTau`
    float maxRelDeltaTau = 0.05f;
  };

  /// Configuration of the graph builder
  struct Config {
    /// Most inner neighbours an edge links to, the best triplets first; 0 for
    /// no limit
    std::uint32_t maxInnerNeighbours = detail::kTripletGbtsMaxEdgeNeighbours;

    // The extension from the strip edges into the pixel nodes, and once more
    // from the new edges. The layer connection table decides which layers are
    // linked. No effect without pixel nodes.

    /// Smallest radial distance of a pixel node to the node it links to:
    /// closer pairs measure slope and curvature badly
    float pixelMinDeltaR = 10.f * UnitConstants::mm;
    /// Curvature match to the edge's triplets: this plus
    /// `pixelMaxRelCurvature` times the larger curvature
    float pixelMaxDeltaCurvature = 2e-4f / UnitConstants::mm;
    /// See `pixelMaxDeltaCurvature`
    float pixelMaxRelCurvature = 0.2f;
    /// Most pixel nodes linked to per edge, the best curvature match first
    std::uint32_t pixelMaxPerEdge = 5;
    /// Window of the edges at or above `pixelBarrelMaxAbsEta`
    PixelWindow pixelWindow;
    /// Window of the edges below `pixelBarrelMaxAbsEta`
    PixelWindow pixelWindowBarrel;
    /// Largest |eta|, from its own dz/dr, of a barrel edge; 0 for
    /// `pixelWindow` everywhere
    float pixelBarrelMaxAbsEta = 0.f;
  };

  /// Counts of the last graph built
  struct Stats {
    /// Grid triplets found
    std::uint32_t triplets = 0;
    /// Edges of the graph
    std::uint32_t edges = 0;
    /// Links of the graph
    std::uint32_t links = 0;
    /// Links dropped by `Config::maxInnerNeighbours`
    std::uint32_t linksOverCap = 0;
    /// Edges left out by the outside-in ordering, those in or behind a loop
    std::uint32_t edgesLeftOut = 0;
    /// Pixel extension links from a strip edge to a pixel to strip edge
    std::uint32_t pixelStripLinks = 0;
    /// Pixel extension links from a pixel to strip edge to a pixel edge
    std::uint32_t pixelPixelLinks = 0;
    /// Grid triplets dropped by the search's forward cut
    std::uint32_t tripletsForwardCut = 0;
  };

  /// @param config The configuration
  /// @param search The triplet search, which must outlive the builder
  /// @param geometry The GBTS geometry, whose layer connection table decides
  ///        which layers the graph links; must outlive the builder
  /// @param offset Subtracted from the node x and y positions for the search,
  ///        e.g. the beam spot when the nodes were not corrected for it
  /// @param stats Filled with the counts of the graph built, if not null
  TripletGbtsGraphBuilder(const Config& config,
                          const GbtsGridTripletSearch& search,
                          const GbtsGeometry& geometry,
                          std::array<float, 2> offset, Stats* stats = nullptr)
      : m_cfg(config),
        m_search(&search),
        m_geometry(&geometry),
        m_offset(offset),
        m_stats(stats) {}

  /// Search the triplets among the strip nodes and build the graph from them
  /// @param nodes The nodes; the strip ones enter the search in node order
  /// @param bFieldInZ The magnetic field along z, for the triplet search
  /// @return The graph, ordered outside in
  detail::TripletGbtsGraph buildTheGraph(const TripletGbtsNodes& nodes,
                                         float bFieldInZ) const;

 private:
  Config m_cfg;
  const GbtsGridTripletSearch* m_search = nullptr;
  const GbtsGeometry* m_geometry = nullptr;
  std::array<float, 2> m_offset{0.f, 0.f};
  Stats* m_stats = nullptr;
};

}  // namespace Acts::Experimental
