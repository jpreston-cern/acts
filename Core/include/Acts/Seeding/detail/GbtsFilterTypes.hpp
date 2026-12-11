// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Seeding/GbtsEdge.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace Acts::Experimental::detail {

/// Frame rotated so that its x axis lies along the head edge of a chain.
struct GbtsEdgeFrame final {
  /// Cosine and sine of the direction of the head edge in x-y
  float cosAngle{1};
  float sinAngle{0};

  /// @param x Global x
  /// @param y Global y
  /// @return (edgeFrameX, edgeFrameY)
  std::array<float, 2> transformToEdgeFrame(const float x,
                                            const float y) const {
    return {x * cosAngle + y * sinAngle, -x * sinAngle + y * cosAngle};
  }

  /// @param edgeFrameX Coordinate along the head edge
  /// @param edgeFrameY Coordinate across the head edge
  /// @return (x, y)
  std::array<float, 2> transformToGlobal(const float edgeFrameX,
                                         const float edgeFrameY) const {
    return {edgeFrameX * cosAngle - edgeFrameY * sinAngle,
            edgeFrameX * sinAngle + edgeFrameY * cosAngle};
  }
};

/// Directions to calibrate strip nodes with in place of the one the filter
/// predicts at each, for example those of a fit of the whole path, and their
/// uncertainty, which the error along the strip then takes
/// (`GbtsTrackingFilter::Config::useStereoStripError`).
struct GbtsStripDirections final {
  /// A strip node and its direction
  struct Node {
    /// The strip node
    SpacePointIndex node{};
    /// Its direction, of any length and sign
    std::array<float, 3> direction{};
  };

  /// The strip nodes calibrated with a direction of their own
  std::vector<Node> nodes;
  /// Variance of the directions' azimuth
  float varPhi{};
  /// Variance of the directions' cot(theta)
  float varCotTheta{};

  /// @param node A node
  /// @return The node's direction, null if it has none
  const std::array<float, 3>* find(const SpacePointIndex node) const {
    for (const Node& n : nodes) {
      if (n.node == node) {
        return &n.direction;
      }
    }
    return nullptr;
  }
};

/// State of the GBTS tracking filter at the current node of a chain.
struct GbtsEdgeState final {
 public:
  GbtsEdgeState() = default;

  /// Initialize from a pair of nodes, at the outer one, looking inwards. The
  /// fit only reads the two nodes, so any graph's edge can start one.
  /// @param inner Inner node of the head edge
  /// @param outer Outer node of the head edge
  /// @param nodeView View of the node positions and layers
  /// @param initialTransverseVar Variance of (y' (edgeFrameY), sin(phi), q/pT)
  /// @param initialLongitudinalVar Variance of (z, cot(theta))
  /// @param calibrateStrips Start from the pair's strip ends calibrated with
  ///        the pair's own direction
  /// @param stripLengthFraction How far along a strip a calibrated crossing
  ///        may land, as a multiple of the strip half-length
  /// @param directions If not null, the strip nodes it holds are calibrated
  ///        with its directions, here and in every update of the state; it
  ///        must outlive the state's updates
  void initialize(SpacePointIndex inner, SpacePointIndex outer,
                  const GbtsNodeView& nodeView,
                  const std::array<float, 3>& initialTransverseVar,
                  const std::array<float, 2>& initialLongitudinalVar,
                  bool calibrateStrips = false,
                  float stripLengthFraction = 1.1f,
                  const GbtsStripDirections* directions = nullptr);

  /// @param edge Head edge of the chain
  /// @param nodeView View of the node positions and layers
  /// @param initialTransverseVar Variance of (y' (edgeFrameY), sin(phi), q/pT)
  /// @param initialLongitudinalVar Variance of (z, cot(theta))
  /// @param calibrateStrips Start from the edge's strip ends calibrated with
  ///        the edge's own direction
  /// @param stripLengthFraction How far along a strip a calibrated crossing
  ///        may land, as a multiple of the strip half-length
  void initialize(const GbtsEdge& edge, const GbtsNodeView& nodeView,
                  const std::array<float, 3>& initialTransverseVar,
                  const std::array<float, 2>& initialLongitudinalVar,
                  bool calibrateStrips = false,
                  float stripLengthFraction = 1.1f) {
    initialize(edge.n1, edge.n2, nodeView, initialTransverseVar,
               initialLongitudinalVar, calibrateStrips, stripLengthFraction);
  }

  /// Score of the chain so far
  float score{};

  /// (edgeFrameY, sin(phi) against the head edge, q/pT)
  std::array<float, 3> transverse{};
  /// (z, cot(theta))
  std::array<float, 2> longitudinal{};
  /// Covariance of `transverse`, upper triangle by rows: 00, 01, 02, 11, 12, 22
  std::array<float, 6> transverseCov{};
  /// Covariance of `longitudinal`, upper triangle by rows: 00, 01, 11
  std::array<float, 3> longitudinalCov{};
  /// Position of the state along the head edge
  float edgeFrameX{};
  /// Radius of the state
  float radius{};
  /// Global x of the point the state is at: its node, calibrated along the
  /// strip for a strip node, where the next step's transverse arc starts
  float x{};
  /// Global y of the point the state is at, see `x`
  float y{};
  /// Frame of the head edge
  GbtsEdgeFrame edgeFrame{};
  /// Directions the strip nodes are calibrated with, if not null, see
  /// `initialize`
  const GbtsStripDirections* stripDirections{};
};

}  // namespace Acts::Experimental::detail
