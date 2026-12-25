// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsTrackingFilter.hpp"

#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/detail/GbtsProfiler.hpp"
#include "Acts/SpacePointFormation/detail/StripSpacePointCalibrationImpl.hpp"
#include "Acts/Utilities/MathHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>

namespace Acts::Experimental {

GbtsTrackingFilter::GbtsTrackingFilter(
    const Config& config, const std::shared_ptr<const GbtsGeometry>& geometry,
    const float minPt, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_geometry(geometry),
      m_filter(
          {.sigmaTransverse = config.sigmaTransverse,
           .sigmaLongitudinal = config.sigmaLongitudinal,
           .sigmaTransverseStrip = config.sigmaTransverseStrip,
           .maxQOverPt = 1 / (minPt * config.minPtFraction),
           .initialVarianceTransverse = config.initialVarianceTransverse,
           .initialVarianceLongitudinal = config.initialVarianceLongitudinal}),
      m_logger(std::move(logger)) {}

SpacePointKalmanFilterInput GbtsTrackingFilter::input(
    const detail::GbtsNodeView& nodeView, const SpacePointIndex index) const {
  const detail::GbtsNodeProxy node = nodeView[index];
  const GbtsLayerType layerType =
      m_geometry->layerDescription(node.layer()).type;
  if (layerType != GbtsLayerType::Barrel &&
      layerType != GbtsLayerType::Endcap) {
    throw std::runtime_error("invalid layer type");
  }
  const auto* strip = nodeView.strip(index);
  return {.x = node.x(),
          .y = node.y(),
          .z = node.z(),
          .r = node.r(),
          .measuresR = layerType == GbtsLayerType::Endcap,
          .stripHalfVector = strip != nullptr
                                 ? std::optional(strip->outerHalfVector)
                                 : std::nullopt,
          .stripError = std::nullopt};
}

detail::GbtsEdgeState GbtsTrackingFilter::initialize(
    const detail::GbtsNodeView& nodeView, const SpacePointIndex inner,
    const SpacePointIndex outer,
    const detail::GbtsStripDirections* directions) const {
  // from the outer node of the head edge, inwards
  const SpacePointKalmanFilterInput innerNode = input(nodeView, inner);
  const SpacePointKalmanFilterInput outerNode = input(nodeView, outer);
  detail::GbtsEdgeState state{
      .score = 0,
      .filter = m_filter.initialize(outerNode, innerNode),
      .stripDirections = directions};

  const auto* innerStrip = nodeView.strip(inner);
  const auto* outerStrip = nodeView.strip(outer);
  if (!m_cfg.calibrateStrips ||
      (innerStrip == nullptr && outerStrip == nullptr)) {
    return state;
  }

  // as the graph builder: the chord turned by the pair's azimuth difference
  // gives each end's tangent
  const float cross = innerNode.x * outerNode.y - innerNode.y * outerNode.x;
  const float dot = innerNode.x * outerNode.x + innerNode.y * outerNode.y;
  const float turn = std::atan2(cross, dot);
  const float dx = outerNode.x - innerNode.x;
  const float dy = outerNode.y - innerNode.y;
  const float dz = outerNode.z - innerNode.z;

  const auto calibrate = [&](const SpacePointIndex index, const auto* strip,
                             const SpacePointKalmanFilterInput& node,
                             std::array<float, 3> direction) {
    const std::array<float, 3> stored = {node.x, node.y, node.z};
    if (strip == nullptr) {
      return stored;
    }
    if (directions != nullptr) {
      if (const auto* own = directions->find(index); own != nullptr) {
        direction = *own;
      }
    }
    std::array<float, 3> point{};
    return Acts::detail::calibrateOuterStripSpacePoint(
               direction, *strip, point, m_cfg.maxStripLengthFraction)
               ? point
               : stored;
  };
  const std::array<float, 3> innerPoint = calibrate(
      inner, innerStrip, innerNode, {dx + dy * turn, dy - dx * turn, dz});
  const std::array<float, 3> outerPoint = calibrate(
      outer, outerStrip, outerNode, {dx - dy * turn, dy + dx * turn, dz});

  // the longitudinal state from the calibrated ends; the transverse one stays
  // with the stored ones, whose chord defines the frame
  const float innerR = fastHypot(innerPoint[0], innerPoint[1]);
  const float outerR = fastHypot(outerPoint[0], outerPoint[1]);
  const float length =
      fastHypot(innerPoint[0] - outerPoint[0], innerPoint[1] - outerPoint[1]);
  SpacePointKalmanFilter::State& fs = state.filter;
  fs.radius = outerR;
  fs.x = outerPoint[0];
  fs.y = outerPoint[1];
  fs.longitudinal = {outerPoint[2], (innerPoint[2] - outerPoint[2]) /
                                        std::copysign(length, innerR - outerR)};
  return state;
}

void GbtsTrackingFilter::calibrateStrip(
    const detail::GbtsNodeView& nodeView, const SpacePointIndex index,
    const GbtsBinLink& link, const detail::GbtsEdgeState& state,
    SpacePointKalmanFilterInput& measured) const {
  const auto* strip = nodeView.strip(index);
  if (strip == nullptr) {
    return;
  }
  const SpacePointKalmanFilter::State& fs = state.filter;

  // The node goes where the path's direction crosses its strips: the direction
  // predicted at the node, or the node's own direction if the state has one
  // for it. The calibration does not depend on the direction's sign.
  const std::array<float, 3>* own = state.stripDirections != nullptr
                                        ? state.stripDirections->find(index)
                                        : nullptr;
  std::array<float, 3> direction{};
  if (own != nullptr) {
    direction = *own;
  } else {
    const float field =
        link.magneticField[0] - fs.longitudinal[1] * link.magneticField[1];
    const float step =
        measured.x * fs.cosFrame + measured.y * fs.sinFrame - fs.frameX;
    const float sinPhi = fs.transverse[1] + fs.transverse[2] * field * step;
    if (!(std::abs(sinPhi) < 1)) {
      return;
    }
    const float cosPhi = std::sqrt(1 - sinPhi * sinPhi);
    direction = {cosPhi * fs.cosFrame - sinPhi * fs.sinFrame,
                 cosPhi * fs.sinFrame + sinPhi * fs.cosFrame,
                 -fs.longitudinal[1]};
  }

  std::array<float, 3> point{};
  if (!Acts::detail::calibrateOuterStripSpacePoint(
          direction, *strip, point, m_cfg.maxStripLengthFraction)) {
    return;
  }
  measured.x = point[0];
  measured.y = point[1];
  measured.z = point[2];
  measured.r = fastHypot(point[0], point[1]);

  if (!m_cfg.useStereoStripError) {
    return;
  }
  // along = (d . A) / (d . B) in half-lengths, A = inner-to-outer separation x
  // inner half vector, B = inner x outer half vector, so that
  // d(along)/d(d) = (A - along B) / (d . B)
  const std::array<float, 3>& a =
      strip->innerToOuterSeparationCrossInnerHalfVector;
  const std::array<float, 3>& b = strip->innerCrossOuterHalfVector;
  const auto dot3 = [](const std::array<float, 3>& u,
                       const std::array<float, 3>& v) {
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  };
  const float dDotB = dot3(direction, b);
  if (dDotB == 0) {
    return;
  }
  const float along = dot3(direction, a) / dDotB;
  const std::array<float, 3> gradient = {(a[0] - along * b[0]) / dDotB,
                                         (a[1] - along * b[1]) / dDotB,
                                         (a[2] - along * b[2]) / dDotB};
  // d(direction)/d(phi) = (-dy, dx, 0); the direction's z is -cot(theta)
  const float dPhi = -direction[1] * gradient[0] + direction[0] * gradient[1];
  const float dCotTheta = -gradient[2];

  // Either strip off across itself by sigmaTransverseStrip moves the crossing
  // along the outer strip by that over sin(stereo), with |inner x outer| =
  // |inner| |outer| sin(stereo). The two strips of a pair are taken as equally
  // long: the calibration details keep the outer half vector only.
  const std::array<float, 3>& halfStrip = strip->outerHalfVector;
  const float intrinsic =
      std::numbers::sqrt2_v<float> * m_cfg.sigmaTransverseStrip *
      std::sqrt(dot3(halfStrip, halfStrip)) / std::sqrt(dot3(b, b));
  const float variance = intrinsic * intrinsic;
  if (own != nullptr) {
    // the direction does not come from the prediction, nor its uncertainty
    measured.stripError = {
        .variance = variance + dPhi * dPhi * state.stripDirections->varPhi +
                    dCotTheta * dCotTheta * state.stripDirections->varCotTheta};
  } else {
    measured.stripError = {
        .variance = variance, .dPhi = dPhi, .dCotTheta = dCotTheta};
  }
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state) const {
  return updateImpl<false, true>(
      nodeView, edge.n1, m_geometry->binLink(edge.linkIndex), state, nullptr);
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state,
                                detail::GbtsCutFailure& failure) const {
  return updateImpl<true, true>(
      nodeView, edge.n1, m_geometry->binLink(edge.linkIndex), state, &failure);
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const SpacePointIndex newNode,
                                const GbtsBinLink& link,
                                detail::GbtsEdgeState& state) const {
  return updateImpl<false, true>(nodeView, newNode, link, state, nullptr);
}

bool GbtsTrackingFilter::updateWithoutChi2Cuts(
    const detail::GbtsNodeView& nodeView, const SpacePointIndex newNode,
    const GbtsBinLink& link, detail::GbtsEdgeState& state) const {
  return updateImpl<false, false>(nodeView, newNode, link, state, nullptr);
}

template <bool doProfile, bool chi2Cuts>
bool GbtsTrackingFilter::updateImpl(const detail::GbtsNodeView& nodeView,
                                    const SpacePointIndex newNode,
                                    const GbtsBinLink& link,
                                    detail::GbtsEdgeState& state,
                                    detail::GbtsCutFailure* failure) const {
  // step to the new node, chi2 cuts and score, Kalman update, then the q/pT
  // and z0 cuts. The steps are signed and the frame is the head edge's, so the
  // same update goes inwards or outwards.
  SpacePointKalmanFilterInput measured = input(nodeView, newNode);
  if (m_cfg.calibrateStrips) {
    calibrateStrip(nodeView, newNode, link, state, measured);
  }
  const auto prediction = m_filter.predict(state.filter, measured,
                                           {.bz = link.magneticField[0],
                                            .br = link.magneticField[1],
                                            .radLen = link.radLen});
  if (!prediction.ok()) {
    if constexpr (doProfile) {
      *failure = {detail::GbtsCut::Filter::TurnedPastHeadFrame,
                  std::abs(prediction.error().sinPhi), 1.f};
    }
    return false;
  }

  const float chi2Y = prediction->chi2Transverse();
  const float chi2Z = prediction->chi2Longitudinal();
  if (chi2Cuts && !(chi2Y <= m_cfg.maxDChi2Transverse &&
                    chi2Z <= m_cfg.maxDChi2Longitudinal)) {
    if constexpr (doProfile) {
      if (!(chi2Y <= m_cfg.maxDChi2Transverse)) {
        *failure = {detail::GbtsCut::Filter::Chi2Transverse, chi2Y,
                    m_cfg.maxDChi2Transverse};
      } else {
        *failure = {detail::GbtsCut::Filter::Chi2Longitudinal, chi2Z,
                    m_cfg.maxDChi2Longitudinal};
      }
    }
    return false;
  }

  // GraphBasedTrackSeeder::extractBestPathPerEdge assumes a hit adds at most
  // addHit to the score
  state.score += m_cfg.addHit - chi2Y * m_cfg.weightTransverse -
                 chi2Z * m_cfg.weightLongitudinal;

  SpacePointKalmanFilter::State& fs = state.filter;
  fs = m_filter.apply(*prediction);
  const float maxQOverPt = m_filter.config().maxQOverPt;
  if (std::abs(fs.transverse[1]) >= 1 ||
      std::abs(fs.transverse[2]) > maxQOverPt) {
    if constexpr (doProfile) {
      if (std::abs(fs.transverse[1]) >= 1) {
        *failure = {detail::GbtsCut::Filter::TurnedPastHeadFrame,
                    std::abs(fs.transverse[1]), 1.f};
      } else {
        *failure = {detail::GbtsCut::Filter::QOverPt,
                    std::abs(fs.transverse[2]), maxQOverPt};
      }
    }
    return false;
  }

  // z - r * cot(theta)
  const float z0 = fs.longitudinal[0] - fs.radius * fs.longitudinal[1];
  const GbtsZ0Range& z0Range = m_geometry->z0Range();
  if (z0 < z0Range.min || z0 > z0Range.max) {
    if constexpr (doProfile) {
      *failure = {detail::GbtsCut::Filter::Z0, z0,
                  z0 < z0Range.min ? z0Range.min : z0Range.max};
    }
    return false;
  }
  return true;
}

}  // namespace Acts::Experimental
