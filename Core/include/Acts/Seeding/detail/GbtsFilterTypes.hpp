// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/Types.hpp"
#include "Acts/Seeding/SpacePointKalmanFilter.hpp"

#include <array>
#include <vector>

namespace Acts::Experimental::detail {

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
  /// Score of the chain so far
  float score{};
  /// State of the space point Kalman filter, framed along the head edge
  SpacePointKalmanFilter::State filter;
  /// If not null, the strip nodes it holds are calibrated with its directions,
  /// in every update of the state, which it must outlive
  const GbtsStripDirections* stripDirections{};
};

}  // namespace Acts::Experimental::detail
