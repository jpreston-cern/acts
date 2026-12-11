// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsTrackingFilter.hpp"

#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/SpacePointFormation/detail/StripSpacePointCalibrationImpl.hpp"
#include "Acts/Utilities/MathHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace {

/// Highland angle squared times p^2 for radiation lengths crossed, path length
/// included; no material does not scatter
float scatteringTimesP2(const float radLen) {
  if (radLen <= 0) {
    return 0.f;
  }
  const float highland =
      0.0136f * Acts::UnitConstants::GeV * (1 + 0.038f * std::log(radLen));
  return highland * highland * radLen;
}

/// Jacobian of a circle step in (edgeFrameY, sin(phi), q/pT), end by start:
/// the elements that are neither 0 nor 1. Y in the names is edgeFrameY.
struct CircleJacobian {
  float dYdSinPhi{};
  float dYdQOverPt{};
  float dSinPhidQOverPt{};
};

/// J C J^T, covariances as upper triangles by rows: 00, 01, 02, 11, 12, 22.
inline std::array<float, 6> transportCovariance(const std::array<float, 6>& cov,
                                                const CircleJacobian& jac) {
  // C J^T first, then J (C J^T)
  const float cjt00 = cov[0] + jac.dYdSinPhi * cov[1] + jac.dYdQOverPt * cov[2];
  const float cjt10 = cov[1] + jac.dYdSinPhi * cov[3] + jac.dYdQOverPt * cov[4];
  const float cjt20 = cov[2] + jac.dYdSinPhi * cov[4] + jac.dYdQOverPt * cov[5];
  const float cjt11 = cov[3] + jac.dSinPhidQOverPt * cov[4];
  const float cjt21 = cov[4] + jac.dSinPhidQOverPt * cov[5];
  return {cjt00 + jac.dYdSinPhi * cjt10 + jac.dYdQOverPt * cjt20,
          cjt10 + jac.dSinPhidQOverPt * cjt20,
          cjt20,
          cjt11 + jac.dSinPhidQOverPt * cjt21,
          cjt21,
          cov[5]};
}

}  // namespace

namespace Acts::Experimental::detail {

void detail::GbtsEdgeState::initialize(
    const SpacePointIndex inner, const SpacePointIndex outer,
    const detail::GbtsNodeView& nodeView,
    const std::array<float, 3>& initialTransverseVar,
    const std::array<float, 2>& initialLongitudinalVar,
    const bool calibrateStrips, const float stripLengthFraction,
    const GbtsStripDirections* directions) {
  score = 0;
  stripDirections = directions;

  // the state starts at the outer node of the head edge; edgeFrameX points
  // along the edge, inwards
  const detail::GbtsNodeProxy innerNode = nodeView[inner];
  const detail::GbtsNodeProxy outerNode = nodeView[outer];

  const float dx = innerNode.x() - outerNode.x();
  const float dy = innerNode.y() - outerNode.y();
  const float edgeLength = std::sqrt(dx * dx + dy * dy);

  edgeFrame = {.cosAngle = dx / edgeLength, .sinAngle = dy / edgeLength};

  radius = outerNode.r();
  x = outerNode.x();
  y = outerNode.y();
  const auto [outerEdgeFrameX, outerEdgeFrameY] =
      edgeFrame.transformToEdgeFrame(outerNode.x(), outerNode.y());
  edgeFrameX = outerEdgeFrameX;
  transverse[0] = outerEdgeFrameY;
  transverse[1] = 0;
  transverse[2] = 0;

  // cot(theta) over the chord of the edge, positive outwards
  longitudinal[0] = outerNode.z();
  longitudinal[1] = (innerNode.z() - outerNode.z()) /
                    std::copysign(edgeLength, innerNode.r() - outerNode.r());

  const auto* innerStrip = nodeView.strip(inner);
  const auto* outerStrip = nodeView.strip(outer);
  if (calibrateStrips && (innerStrip != nullptr || outerStrip != nullptr)) {
    // as the graph builder: the chord turned by the pair's azimuth difference
    // gives each end's tangent
    const float cross =
        innerNode.x() * outerNode.y() - innerNode.y() * outerNode.x();
    const float dot =
        innerNode.x() * outerNode.x() + innerNode.y() * outerNode.y();
    const float turn = std::atan2(cross, dot);
    const float ox = -dx;
    const float oy = -dy;
    const float dz = outerNode.z() - innerNode.z();
    std::array<float, 3> innerPoint = {innerNode.x(), innerNode.y(),
                                       innerNode.z()};
    std::array<float, 3> outerPoint = {outerNode.x(), outerNode.y(),
                                       outerNode.z()};
    std::array<float, 3> innerDirection = {ox + oy * turn, oy - ox * turn, dz};
    std::array<float, 3> outerDirection = {ox - oy * turn, oy + ox * turn, dz};
    if (directions != nullptr) {
      if (const auto* d = directions->find(inner); d != nullptr) {
        innerDirection = *d;
      }
      if (const auto* d = directions->find(outer); d != nullptr) {
        outerDirection = *d;
      }
    }
    std::array<float, 3> point{};
    if (innerStrip != nullptr &&
        Acts::detail::calibrateOuterStripSpacePoint(
            innerDirection, *innerStrip, point, stripLengthFraction)) {
      innerPoint = point;
    }
    if (outerStrip != nullptr &&
        Acts::detail::calibrateOuterStripSpacePoint(
            outerDirection, *outerStrip, point, stripLengthFraction)) {
      outerPoint = point;
    }
    // the longitudinal state from the calibrated ends; the transverse one
    // stays with the stored ones, whose chord defines the frame
    const float innerR = fastHypot(innerPoint[0], innerPoint[1]);
    const float outerR = fastHypot(outerPoint[0], outerPoint[1]);
    const float calibratedLength =
        fastHypot(innerPoint[0] - outerPoint[0], innerPoint[1] - outerPoint[1]);
    radius = outerR;
    x = outerPoint[0];
    y = outerPoint[1];
    longitudinal[0] = outerPoint[2];
    longitudinal[1] = (innerPoint[2] - outerPoint[2]) /
                      std::copysign(calibratedLength, innerR - outerR);
  }

  transverseCov = {initialTransverseVar[0], 0, 0,
                   initialTransverseVar[1], 0, initialTransverseVar[2]};
  longitudinalCov = {initialLongitudinalVar[0], 0, initialLongitudinalVar[1]};
}

}  // namespace Acts::Experimental::detail

namespace Acts::Experimental {

GbtsTrackingFilter::GbtsTrackingFilter(
    const Config& config, const std::shared_ptr<const GbtsGeometry>& geometry,
    const float minPt, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_geometry(geometry),
      m_maxQOverPt(1 / (minPt * config.minPtFraction)),
      m_logger(std::move(logger)) {}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const GbtsEdge& edge,
                                detail::GbtsEdgeState& state) const {
  return update(nodeView, edge.n1, edge.n2, m_geometry->binLink(edge.linkIndex),
                state);
}

bool GbtsTrackingFilter::update(const detail::GbtsNodeView& nodeView,
                                const SpacePointIndex newNode,
                                const SpacePointIndex /*previousNode*/,
                                const GbtsBinLink& link,
                                detail::GbtsEdgeState& state) const {
  return updateImpl(nodeView, newNode, link, state, nullptr);
}

bool GbtsTrackingFilter::updateWithoutChi2Cuts(
    const detail::GbtsNodeView& nodeView, const SpacePointIndex newNode,
    const SpacePointIndex /*previousNode*/, const GbtsBinLink& link,
    detail::GbtsEdgeState& state, std::array<float, 2>& chi2) const {
  return updateImpl(nodeView, newNode, link, state, &chi2);
}

bool GbtsTrackingFilter::updateImpl(const detail::GbtsNodeView& nodeView,
                                    const SpacePointIndex newNode,
                                    const GbtsBinLink& link,
                                    detail::GbtsEdgeState& state,
                                    std::array<float, 2>* chi2) const {
  // scattering at the previous node, prediction to the new node, chi2 cuts
  // and score, Kalman update, then the q/pT and z0 cuts. The steps are signed
  // and the frame is the head edge's, so the same update goes inwards (the
  // new node the inner one of the pair) or outwards.
  const detail::GbtsNodeProxy node = nodeView[newNode];

  // Highland scattering widens the direction in both planes
  const float cotTheta2 = state.longitudinal[1] * state.longitudinal[1];
  const float invSin2Theta = 1 + cotTheta2;
  // while var(q/pT) > maxQOverPt^2, scatter like the softest track kept
  float invPt = std::abs(state.transverse[2]);
  if (state.transverseCov[5] > m_maxQOverPt * m_maxQOverPt) {
    invPt = std::max(invPt, m_maxQOverPt);
  }
  const float scatteringVar = scatteringTimesP2(link.radLen) * invPt * invPt;
  const float sinPhiStart = state.transverse[1];
  const float cosPhiStart2 = 1 - sinPhiStart * sinPhiStart;
  // var(sin(phi)) += cos^2(phi) var(phi),
  // var(cot(theta)) += var(phi) / sin^2(theta)
  state.transverseCov[3] += scatteringVar * cosPhiStart2;
  state.longitudinalCov[2] += scatteringVar * invSin2Theta;

  // bending field of the edge's bin link, Bz - cot(theta) * Br
  const float stepField =
      link.magneticField[0] - state.longitudinal[1] * link.magneticField[1];

  float nodeX = node.x();
  float nodeY = node.y();
  float nodeZ = node.z();
  float radius = node.r();
  // with useStereoStripError, the derivatives of where a calibrated strip node
  // lands along its outer strip, in half-lengths, by phi and cot(theta)
  bool stereoStripError = false;
  float alongDPhi = 0;
  float alongDCot = 0;
  // the node calibrated with a direction of the state's `stripDirections`
  bool ownDirection = false;

  // A strip node goes where the path's direction crosses its strips: the
  // direction predicted at the node, in the frame of the head edge, and
  // cot(theta), or the node's own direction if the state has one for it. The
  // calibration does not depend on the direction's sign.
  if (m_cfg.calibrateStrips) {
    if (const auto* strip = nodeView.strip(newNode); strip != nullptr) {
      const std::array<float, 3>* own =
          state.stripDirections != nullptr
              ? state.stripDirections->find(newNode)
              : nullptr;
      const float storedStep =
          state.edgeFrame.transformToEdgeFrame(nodeX, nodeY)[0] -
          state.edgeFrameX;
      const float sinPhi =
          sinPhiStart + state.transverse[2] * stepField * storedStep;
      if (own != nullptr || std::abs(sinPhi) < 1) {
        std::array<float, 3> direction{};
        if (own != nullptr) {
          direction = *own;
          ownDirection = true;
        } else {
          const auto [directionX, directionY] =
              state.edgeFrame.transformToGlobal(std::sqrt(1 - sinPhi * sinPhi),
                                                sinPhi);
          direction = {directionX, directionY, -state.longitudinal[1]};
        }
        std::array<float, 3> point{};
        if (Acts::detail::calibrateOuterStripSpacePoint(
                direction, *strip, point, m_cfg.maxStripLengthFraction)) {
          nodeX = point[0];
          nodeY = point[1];
          nodeZ = point[2];
          radius = fastHypot(nodeX, nodeY);
          // along = (d . A) / (d . B), A = inner-to-outer separation x inner
          // half vector, B = inner x outer half vector, so that
          // d(along)/d(d) = (A - along B) / (d . B)
          if (m_cfg.useStereoStripError) {
            const std::array<float, 3>& a =
                strip->innerToOuterSeparationCrossInnerHalfVector;
            const std::array<float, 3>& b = strip->innerCrossOuterHalfVector;
            const float dDotB =
                direction[0] * b[0] + direction[1] * b[1] + direction[2] * b[2];
            if (dDotB != 0) {
              const float along = (direction[0] * a[0] + direction[1] * a[1] +
                                   direction[2] * a[2]) /
                                  dDotB;
              const std::array<float, 3> gradient = {
                  (a[0] - along * b[0]) / dDotB, (a[1] - along * b[1]) / dDotB,
                  (a[2] - along * b[2]) / dDotB};
              // d(direction)/d(phi) = (-dy, dx, 0); the direction's z is
              // -cot(theta)
              alongDPhi =
                  -direction[1] * gradient[0] + direction[0] * gradient[1];
              alongDCot = -gradient[2];
              stereoStripError = true;
            }
          }
        }
      }
    }
  }

  const auto [edgeFrameX, measuredY] =
      state.edgeFrame.transformToEdgeFrame(nodeX, nodeY);
  const float measuredZ = nodeZ;
  const float edgeFrameStep = edgeFrameX - state.edgeFrameX;
  // k = q/pT * B
  const float stepCurvature = state.transverse[2] * stepField;

  // sin(phi1) = sin(phi0) + q/pT * B * dx'; a track turning past 90 degrees to
  // the head edge is rejected
  const float dSinPhidQOverPt = stepField * edgeFrameStep;
  const float sinPhiEnd = sinPhiStart + state.transverse[2] * dSinPhidQOverPt;
  if (!(std::abs(sinPhiEnd) < 1)) {
    return false;
  }
  const float cosPhiStart = std::sqrt(cosPhiStart2);
  const float cosPhiEnd = std::sqrt(1 - sinPhiEnd * sinPhiEnd);
  // edgeFrameY moves along the mean direction, also for a straight line
  const float tanMeanPhi =
      (sinPhiStart + sinPhiEnd) / (cosPhiStart + cosPhiEnd);
  // (y' + dx' * tan(phi_mean), sin(phi1), q/pT)
  const std::array<float, 3> predictedTransverse = {
      state.transverse[0] + edgeFrameStep * tanMeanPhi, sinPhiEnd,
      state.transverse[2]};
  // Jacobian of the step
  const float halfStepSec2 =
      0.5f * edgeFrameStep * (1 + tanMeanPhi * tanMeanPhi);
  const std::array<float, 6> predictedTransverseCov = transportCovariance(
      state.transverseCov,
      {.dYdSinPhi = halfStepSec2 * (1 / cosPhiStart + 1 / cosPhiEnd),
       .dYdQOverPt = halfStepSec2 * dSinPhidQOverPt / cosPhiEnd,
       .dSinPhidQOverPt = dSinPhidQOverPt});

  // z follows the transverse arc, 2 asin(chord k / 2) / k to second order,
  // signed with the step in r. The chord starts where the state is, which a
  // strip calibration moves off the stored node: by up to a strip length in r
  // on an endcap disc.
  const float chord = fastHypot(nodeX - state.x, nodeY - state.y);
  const float arc =
      chord * (1 + chord * chord * stepCurvature * stepCurvature * (1.f / 24));
  const float arcStep = std::copysign(arc, radius - state.radius);

  // (z + cot(theta) * s, cot(theta))
  const std::array<float, 2> predictedLongitudinal = {
      state.longitudinal[0] + state.longitudinal[1] * arcStep,
      state.longitudinal[1]};
  // var(z) + 2 s cov(z, cot(theta)) + s^2 var(cot(theta)),
  // cov(z, cot(theta)) + s var(cot(theta)), var(cot(theta))
  const std::array<float, 3> predictedLongitudinalCov = {
      state.longitudinalCov[0] + 2 * state.longitudinalCov[1] * arcStep +
          arcStep * arcStep * state.longitudinalCov[2],
      state.longitudinalCov[1] + arcStep * state.longitudinalCov[2],
      state.longitudinalCov[2]};

  const float residualY = measuredY - predictedTransverse[0];
  const float residualZ = measuredZ - predictedLongitudinal[0];

  // measurement errors in y (edgeFrameY) and along the layer, sigmaZ (z in the
  // barrel, r in an endcap)
  const GbtsLayerType layerType = getLayerType(node.layer());
  float sigmaY = m_cfg.sigmaTransverse;
  float sigmaZ = m_cfg.sigmaLongitudinal;
  if (const auto* strip = nodeView.strip(node.index()); strip != nullptr) {
    // along its outer strip the node is uniform over the strip length
    constexpr float invSqrt3 = std::numbers::inv_sqrt3_v<float>;
    const std::array<float, 3>& halfStrip = strip->outerHalfVector;
    const float halfStripEdgeFrameY =
        state.edgeFrame.transformToEdgeFrame(halfStrip[0], halfStrip[1])[1];
    sigmaY =
        fastHypot(m_cfg.sigmaTransverseStrip, halfStripEdgeFrameY * invSqrt3);
    // in half-lengths of the outer strip
    float alongSigma = invSqrt3;
    if (stereoStripError) {
      // Either strip off across itself by sigmaTransverseStrip moves the
      // crossing along the outer strip by that over sin(stereo), with
      // |inner x outer| = |inner| |outer| sin(stereo). The two strips of a
      // pair are taken as equally long: the calibration details keep the
      // outer half vector only.
      const std::array<float, 3>& b = strip->innerCrossOuterHalfVector;
      const float halfLength =
          std::sqrt(halfStrip[0] * halfStrip[0] + halfStrip[1] * halfStrip[1] +
                    halfStrip[2] * halfStrip[2]);
      const float crossNorm =
          std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
      const float intrinsic = std::numbers::sqrt2_v<float> *
                              m_cfg.sigmaTransverseStrip * halfLength /
                              crossNorm;
      // the predicted direction's uncertainty, var(phi) = var(sin(phi)) /
      // cos^2(phi), or that of the node's own direction
      const float varPhi = ownDirection
                               ? state.stripDirections->varPhi
                               : predictedTransverseCov[3] /
                                     std::max(1e-6f, cosPhiEnd * cosPhiEnd);
      const float varCotTheta = ownDirection
                                    ? state.stripDirections->varCotTheta
                                    : predictedLongitudinalCov[2];
      alongSigma =
          std::min(invSqrt3, std::sqrt(intrinsic * intrinsic +
                                       alongDPhi * alongDPhi * varPhi +
                                       alongDCot * alongDCot * varCotTheta));
    }
    sigmaZ = (layerType == GbtsLayerType::Barrel
                  ? std::abs(halfStrip[2])
                  : fastHypot(halfStrip[0], halfStrip[1])) *
             alongSigma;
  }

  // variance of the measured z as scaledVarZ / rCosPsi2, so that the update
  // needs one division and stays finite at cos(psi) = 0
  float rCosPsi2 = 1;
  float scaledVarZ = sigmaZ * sigmaZ;
  if (layerType == GbtsLayerType::Endcap) {
    // an endcap node measures r, which turns into z with
    // dz/dr = cot(theta) / cos(psi), psi between the track and the radius
    const auto [directionX, directionY] =
        state.edgeFrame.transformToGlobal(cosPhiEnd, sinPhiEnd);
    const float rCosPsi = nodeX * directionX + nodeY * directionY;
    // sigmaZ * cot(theta) * r
    const float sigmaZTimesRCosPsi = sigmaZ * state.longitudinal[1] * radius;
    rCosPsi2 = rCosPsi * rCosPsi;
    scaledVarZ = sigmaZTimesRCosPsi * sigmaZTimesRCosPsi;
  } else if (layerType != GbtsLayerType::Barrel) {
    throw std::runtime_error("invalid layer type");
  }

  const float varY = sigmaY * sigmaY;
  const float invResidualVarY = 1.0f / (predictedTransverseCov[0] + varY);
  const float invResidualVarZScaled =
      1.0f / (rCosPsi2 * predictedLongitudinalCov[0] + scaledVarZ);
  const float invResidualVarZ = rCosPsi2 * invResidualVarZScaled;

  const float chi2Y = residualY * residualY * invResidualVarY;
  const float chi2Z = residualZ * residualZ * invResidualVarZ;
  if (chi2 != nullptr) {
    *chi2 = {chi2Y, chi2Z};
  } else if (!(chi2Y <= m_cfg.maxDChi2Transverse &&
               chi2Z <= m_cfg.maxDChi2Longitudinal)) {
    return false;
  }

  // GraphBasedTrackSeeder::extractBestPathPerEdge assumes a hit adds at most
  // addHit to the score
  state.score += m_cfg.addHit - chi2Y * m_cfg.weightTransverse -
                 chi2Z * m_cfg.weightLongitudinal;

  const std::array<float, 3> gainY = {
      invResidualVarY * predictedTransverseCov[0],
      invResidualVarY * predictedTransverseCov[1],
      invResidualVarY * predictedTransverseCov[2]};
  const std::array<float, 2> gainZ = {
      invResidualVarZ * predictedLongitudinalCov[0],
      invResidualVarZ * predictedLongitudinalCov[1]};

  for (std::uint32_t i = 0; i < 3; ++i) {
    state.transverse[i] = predictedTransverse[i] + gainY[i] * residualY;
  }
  // |sin(phi)| >= 1 or |q/pT| > maxQOverPt
  if (std::abs(state.transverse[1]) >= 1 ||
      std::abs(state.transverse[2]) > m_maxQOverPt) {
    return false;
  }
  for (std::uint32_t i = 0; i < 2; ++i) {
    state.longitudinal[i] = predictedLongitudinal[i] + gainZ[i] * residualZ;
  }

  // z - r * cot(theta)
  const float z0 = state.longitudinal[0] - radius * state.longitudinal[1];
  const GbtsZ0Range& z0Range = m_geometry->z0Range();
  if (z0 < z0Range.min || z0 > z0Range.max) {
    return false;
  }

  // C - K C for the measured first element; the measured row is scaled by
  // R / (C00 + R) instead of subtracted, which keeps its precision in float
  const float keepY = varY * invResidualVarY;
  state.transverseCov = {
      predictedTransverseCov[0] * keepY,
      predictedTransverseCov[1] * keepY,
      predictedTransverseCov[2] * keepY,
      predictedTransverseCov[3] - gainY[1] * predictedTransverseCov[1],
      predictedTransverseCov[4] - gainY[1] * predictedTransverseCov[2],
      predictedTransverseCov[5] - gainY[2] * predictedTransverseCov[2]};
  const float keepZ = scaledVarZ * invResidualVarZScaled;
  state.longitudinalCov = {
      predictedLongitudinalCov[0] * keepZ, predictedLongitudinalCov[1] * keepZ,
      predictedLongitudinalCov[2] - gainZ[1] * predictedLongitudinalCov[1]};
  state.edgeFrameX = edgeFrameX;
  state.radius = radius;
  state.x = nodeX;
  state.y = nodeY;
  return true;
}

GbtsLayerType GbtsTrackingFilter::getLayerType(
    const GbtsLayerIndex layerIndex) const {
  return m_geometry->layerDescription(layerIndex).type;
}

}  // namespace Acts::Experimental
