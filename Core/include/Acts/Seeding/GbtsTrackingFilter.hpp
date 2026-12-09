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
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/detail/GbtsFilterTypes.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace Acts::Experimental {

class GbtsGeometry;
class GraphBasedTrackSeeder;

/// Kalman filter that follows a chain of the GBTS edge graph inwards, node by
/// node. Transverse: a circle in a frame with its x axis along the chain's head
/// edge, fitting the offset across that edge (edgeFrameY), the sine of the
/// direction against it and q/pT. Longitudinal: z linear in the transverse arc
/// length, fitting z and cot(theta).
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

  /// @return Largest |q/pT| kept, from `minPt` and `Config::minPtFraction`
  float maxQOverPt() const { return m_maxQOverPt; }

  /// Step the state from the node it is at to a new node and update it with
  /// the new node. The step can go either way: inwards, as the seeder does
  /// along an edge, or outwards, so that a path fitted inwards can be extended
  /// outwards; the state stays in the frame of the chain's head edge. The
  /// filter only reads the two nodes and the field and material of `link`, so
  /// the caller chooses the order of a path's nodes.
  /// @param nodeView View of the node positions and layers
  /// @param newNode Node to update with
  /// @param previousNode Node the state was last updated with: the node the
  ///        state is at, also when that is not a neighbour of `newNode` in the
  ///        path. The step starts at the state's own point, which is this
  ///        node calibrated along its strip for a strip node
  /// @param link Field and material between the two nodes
  /// @param state State at `previousNode`
  /// @return False if the node is rejected
  bool update(const detail::GbtsNodeView& nodeView, SpacePointIndex newNode,
              SpacePointIndex previousNode, const GbtsBinLink& link,
              detail::GbtsEdgeState& state) const;

  /// As `update`, but the new node is taken whatever its chi2, which is
  /// returned: to check a node against the rest of a path, as the innermost
  /// one of a seed against a fit of the others.
  /// @param nodeView View of the node positions and layers
  /// @param newNode Node to update with
  /// @param previousNode Node the state was last updated with, see `update`
  /// @param link Field and material between the two nodes
  /// @param state State at `previousNode`
  /// @param chi2 Set to the new node's chi2 in edgeFrameY and in z, if the
  ///        step gets as far as the measurement
  /// @return False if the node is rejected by one of the other cuts
  bool updateWithoutChi2Cuts(const detail::GbtsNodeView& nodeView,
                             SpacePointIndex newNode,
                             SpacePointIndex previousNode,
                             const GbtsBinLink& link,
                             detail::GbtsEdgeState& state,
                             std::array<float, 2>& chi2) const;

 private:
  // Only the seeder walks the edge graph.
  friend class GraphBasedTrackSeeder;

  /// Configuration for the tracking filter.
  Config m_cfg{};

  /// GBTS geometry for layer information
  std::shared_ptr<const GbtsGeometry> m_geometry;

  /// Largest |q/pT| kept, from `minPt` and `Config::minPtFraction`
  float m_maxQOverPt{};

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

  /// The update of `update` and `updateWithoutChi2Cuts`
  /// @param nodeView View of the node positions and layers
  /// @param newNode Node to update with
  /// @param link Field and material between the two nodes
  /// @param state State to update
  /// @param chi2 If not null, set to the new node's chi2, and the chi2 cuts
  ///        not applied
  /// @return False if the node is rejected
  bool updateImpl(const detail::GbtsNodeView& nodeView, SpacePointIndex newNode,
                  const GbtsBinLink& link, detail::GbtsEdgeState& state,
                  std::array<float, 2>* chi2) const;

  /// Get layer type from layer index
  /// @param layerIndex Layer index
  /// @return Layer type
  GbtsLayerType getLayerType(GbtsLayerIndex layerIndex) const;
};

}  // namespace Acts::Experimental
