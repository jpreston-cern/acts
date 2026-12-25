// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/Types.hpp"
#include "Acts/Seeding/GbtsBinning.hpp"
#include "Acts/Seeding/GbtsEdge.hpp"
#include "Acts/Seeding/SpacePointKalmanFilter.hpp"
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/Utilities/CompilerAttributes.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace Acts::Experimental {

class GbtsGeometry;
class GraphBasedTrackSeeder;

/// Follows a chain of the GBTS edge graph inwards, node by node, with a
/// `SpacePointKalmanFilter` framed along the chain's head edge (edgeFrameY is
/// its y'), and holds the chi2 gates, the score and the q/pT and z0 cuts.
class GbtsTrackingFilter final {
 public:
  /// Configuration for the tracking filter.
  struct Config {
    /// Measurement uncertainty of a pixel node in edgeFrameY.
    float sigmaTransverse = 0.08 * Acts::UnitConstants::mm;
    /// Measurement uncertainty of a pixel node in z (barrel) or r (endcap).
    float sigmaLongitudinal = 0.25 * Acts::UnitConstants::mm;

    /// Across the strips; along them it follows from the node's strip.
    float sigmaTransverseStrip = 0.03 * Acts::UnitConstants::mm;

    /// Weight of the edgeFrameY chi2 in the score.
    float weightTransverse = 0.5;
    /// Weight of the z chi2 in the score.
    float weightLongitudinal = 0.5;

    /// Maximum delta chi2 in edgeFrameY.
    float maxDChi2Transverse = 5.0;
    /// Maximum delta chi2 in z.
    float maxDChi2Longitudinal = 6.0;

    /// Score a hit adds to a path before its weighted chi2 is subtracted.
    float addHit = 14.0;

    /// Softest track kept, as a fraction of `GbtsGraphBuilder::Config::minPt`.
    float minPtFraction = 0.5f;
    /// Initial variance of (y' (edgeFrameY), sin(phi), q/pT):
    /// - y' (edgeFrameY): 0.25 mm^2
    /// - sin(phi): 0.001
    /// - q/pT: 55.6 (e/GeV)^2
    std::array<float, 3> initialVarianceTransverse = {0.25f, 0.001f, 55.6f};
    /// Initial variance of (z, cot(theta)):
    /// - z: 1.5 mm^2
    /// - cot(theta): 0.001
    std::array<float, 2> initialVarianceLongitudinal = {1.5f, 0.001f};

    /// Calibrate a path's strip space points with the path's own direction,
    /// as the doublet stage and the seed parameter estimate do. A stored strip
    /// space point is where the two strips cross for a direction it does not
    /// know, which is up to about 20 mm off along the strip at low pT; fitted
    /// as stored, it biases the path's slope, and the filter then refuses true
    /// pixels further in.
    bool calibrateStrips = false;
    /// How far along a strip a calibrated crossing may land, as a multiple of
    /// the strip half-length, as `GbtsGraphBuilder::Config`.
    float maxStripLengthFraction = 1.1f;
    /// With `calibrateStrips`, the uncertainty of a calibrated strip node
    /// along its strip, in z on a barrel layer and r on an endcap disc, is the
    /// one of the stereo crossing instead of uniform over the strip: the two
    /// strips' resolution across them (`sigmaTransverseStrip`) over the stereo
    /// angle, and the crossing's shift with the uncertainty of the predicted
    /// direction it was calibrated with, never more than the uniform one. A
    /// node the calibration cannot place keeps the uniform one, and so does
    /// the node's uncertainty in edgeFrameY.
    bool useStereoStripError = false;
  };

  /// @param config Configuration for seed finder
  /// @param geometry GBTS geometry for layer information
  /// @param minPt `GbtsGraphBuilder::Config::minPt` of the graph builder
  /// @param logger Logging instance
  GbtsTrackingFilter(const Config& config,
                     const std::shared_ptr<const GbtsGeometry>& geometry,
                     float minPt,
                     std::unique_ptr<const Logger> logger = getDefaultLogger(
                         "GbtsTrackingFilter", Logging::Level::INFO));

  /// @return The configuration
  const Config& config() const { return m_cfg; }

  /// State at the outer node of a pair, looking inwards. The fit only reads
  /// the two nodes, so any graph's edge can start one.
  /// @param nodeView View of the node positions and layers
  /// @param inner Inner node of the head edge
  /// @param outer Outer node of the head edge
  /// @param directions If not null, the strip nodes it holds are calibrated
  ///        with its directions, here and in every update of the state; it must
  ///        outlive the state's updates
  /// @return Initial state
  detail::GbtsEdgeState initialize(
      const detail::GbtsNodeView& nodeView, SpacePointIndex inner,
      SpacePointIndex outer,
      const detail::GbtsStripDirections* directions = nullptr) const;

  /// @param state State at the last node
  /// @return Track parameters at the last node, moving as the fit does
  SpacePointKalmanFilterParameters parameters(
      const detail::GbtsEdgeState& state) const {
    return m_filter.parameters(state.filter);
  }

  /// Step the state from the node it was last updated with to a new node and
  /// update it with the new node. The step can go either way: inwards, as the
  /// seeder does along an edge, or outwards, so that a path fitted inwards can
  /// be extended outwards; the state stays in the frame of the chain's head
  /// edge. The step starts at the state's own point (the last node, calibrated
  /// along its strip for a strip node), so the caller chooses the order of a
  /// path's nodes, and the last node need not be a neighbour of `newNode` in
  /// the path.
  /// @param nodeView View of the node positions and layers
  /// @param newNode Node to update with
  /// @param link Field and material between the last node and `newNode`
  /// @param state State at the last node
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, SpacePointIndex newNode,
              const GbtsBinLink& link, detail::GbtsEdgeState& state) const;

  /// As `update`, but the new node is taken whatever its chi2: to refit a
  /// path that the search has already made.
  /// @param nodeView View of the node positions and layers
  /// @param newNode Node to update with
  /// @param link Field and material between the last node and `newNode`
  /// @param state State at the last node
  /// @return False if the node is rejected by one of the other cuts
  bool updateWithoutChi2Cuts(const detail::GbtsNodeView& nodeView,
                             SpacePointIndex newNode, const GbtsBinLink& link,
                             detail::GbtsEdgeState& state) const;

 private:
  // Only the seeder walks the edge graph.
  friend class GraphBasedTrackSeeder;

  /// Configuration for the tracking filter.
  Config m_cfg{};

  /// GBTS geometry for layer information
  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Filter on the nodes; its `maxQOverPt` is the largest |q/pT| kept, from
  /// `minPt` and `Config::minPtFraction`
  SpacePointKalmanFilter m_filter;

  /// Logging instance
  std::unique_ptr<const Logger> m_logger;

  /// Access the logging instance
  /// @return Logger reference
  const Logger& logger() const { return *m_logger; }

  /// Step the state to the inner node of the edge and update it with that node.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param state State at the outer node of the edge
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, const GbtsEdge& edge,
              detail::GbtsEdgeState& state) const;

  /// `update`, saying which cut failed on a rejection.
  /// @param nodeView View of the node positions and layers
  /// @param edge Edge whose inner node is added
  /// @param state State at the outer node of the edge
  /// @param failure Set to the failed cut on a rejection
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, const GbtsEdge& edge,
              detail::GbtsEdgeState& state,
              detail::GbtsCutFailure& failure) const;

  /// All updates, with the chi2 cuts only if `chi2Cuts`, and the failure
  /// reported only if `doProfile`.
  template <bool doProfile, bool chi2Cuts>
  ACTS_FLATTEN bool updateImpl(const detail::GbtsNodeView& nodeView,
                               SpacePointIndex newNode, const GbtsBinLink& link,
                               detail::GbtsEdgeState& state,
                               detail::GbtsCutFailure* failure) const;

  /// Node as the Kalman filter reads it, as stored.
  /// @param nodeView View of the node positions and layers
  /// @param index The node
  /// @return The input
  SpacePointKalmanFilterInput input(const detail::GbtsNodeView& nodeView,
                                    SpacePointIndex index) const;

  /// Move a strip node to where the path crosses its strips, see
  /// `Config::calibrateStrips`. A node that cannot be placed stays as stored.
  /// @param nodeView View of the node positions and layers
  /// @param index The node
  /// @param link Field and material between the last node and this one
  /// @param state State at the last node
  /// @param measured The node as stored, updated
  void calibrateStrip(const detail::GbtsNodeView& nodeView,
                      SpacePointIndex index, const GbtsBinLink& link,
                      const detail::GbtsEdgeState& state,
                      SpacePointKalmanFilterInput& measured) const;
};

}  // namespace Acts::Experimental
