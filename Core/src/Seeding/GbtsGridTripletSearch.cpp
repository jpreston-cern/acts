// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/GbtsGridTripletSearch.hpp"

#include "Acts/EventData/SeedContainer.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>

namespace Acts::Experimental {

namespace {

using Inputs = GbtsGridTripletSearch::Inputs;

/// The input space points relative to the offset, by input index, which the
/// seeder's container keeps as `copiedFromIndex`
struct SearchPoints {
  std::vector<std::array<float, 2>> xy;
  std::vector<float> radius;
  std::vector<float> phi;
};

/// The seeder's space points: one range per grid bin, itself split into one
/// range per layer
struct BinnedSpacePoints {
  struct LayerRange {
    GbtsLayerIndex layer;
    SpacePointIndexRange range;
  };

  SpacePointContainer spacePoints;
  std::vector<SpacePointIndexRange> binRanges;
  std::vector<LayerRange> layerRanges;
  /// The layer ranges of bin b are `layerRanges[layerRangesBegin[b]]` up to
  /// `layerRanges[layerRangesBegin[b + 1]]`, in increasing layer
  std::vector<std::uint32_t> layerRangesBegin;

  std::span<const LayerRange> layerRangesOf(const std::size_t bin) const {
    return std::span(layerRanges)
        .subspan(layerRangesBegin[bin],
                 layerRangesBegin[bin + 1] - layerRangesBegin[bin]);
  }
};

/// Insert the inputs into the grid, each bin sorted by layer and radius
SearchPoints fillGrid(const Inputs& inputs, CylindricalSpacePointGrid& grid) {
  const auto nInputs = static_cast<std::uint32_t>(inputs.nodes.size());
  SearchPoints points;
  points.xy.resize(nInputs);
  points.radius.resize(nInputs);
  points.phi.resize(nInputs);
  for (std::uint32_t i = 0; i < nInputs; ++i) {
    const detail::GbtsNodePosition& p = inputs.positions[inputs.nodes[i]];
    const float x = p.x - inputs.offset[0];
    const float y = p.y - inputs.offset[1];
    points.xy[i] = {x, y};
    points.radius[i] = std::hypot(x, y);
    points.phi[i] = std::atan2(y, x);
    grid.insert(i, points.phi[i], p.z, points.radius[i]);
  }

  const auto layerOf = [&](const SpacePointIndex i) {
    return inputs.layers[inputs.nodes[i]];
  };
  for (std::size_t bin = 0; bin < grid.numberOfBins(); ++bin) {
    std::ranges::sort(
        grid.at(bin), [&](const SpacePointIndex a, const SpacePointIndex b) {
          const GbtsLayerIndex layerA = layerOf(a);
          const GbtsLayerIndex layerB = layerOf(b);
          return layerA != layerB ? layerA < layerB
                                  : points.radius[a] < points.radius[b];
        });
  }
  return points;
}

/// Copy the space points of the filled grid, bin by bin
BinnedSpacePoints makeSpacePoints(const Inputs& inputs,
                                  const SearchPoints& points,
                                  CylindricalSpacePointGrid& grid,
                                  const bool useStripDetails,
                                  const float varianceScale) {
  BinnedSpacePoints result;
  SpacePointContainer& spacePoints = result.spacePoints;
  spacePoints.createColumns(
      SpacePointColumns::CopiedFromIndex | SpacePointColumns::PackedXY |
      SpacePointColumns::PackedZR | SpacePointColumns::VarianceZ |
      SpacePointColumns::VarianceR);
  if (useStripDetails) {
    spacePoints.createColumns(SpacePointColumns::StripCalibrationDetails);
  }
  spacePoints.reserve(grid.numberOfSpacePoints());
  result.binRanges.reserve(grid.numberOfBins());
  result.layerRangesBegin.reserve(grid.numberOfBins() + 1);

  std::vector<BinnedSpacePoints::LayerRange>& layerRanges = result.layerRanges;
  for (std::size_t bin = 0; bin < grid.numberOfBins(); ++bin) {
    const auto begin = static_cast<std::uint32_t>(spacePoints.size());
    result.layerRangesBegin.push_back(
        static_cast<std::uint32_t>(layerRanges.size()));
    for (const SpacePointIndex i : grid.at(bin)) {
      const std::uint32_t node = inputs.nodes[i];
      const GbtsLayerIndex layer = inputs.layers[node];
      const auto index = static_cast<std::uint32_t>(spacePoints.size());
      if (layerRanges.size() == result.layerRangesBegin.back() ||
          layerRanges.back().layer != layer) {
        layerRanges.push_back({layer, {index, index}});
      }
      layerRanges.back().range.second = index + 1;

      auto sp = spacePoints.createSpacePoint();
      sp.copiedFromIndex() = i;
      sp.xy() = points.xy[i];
      sp.zr() =
          std::array<float, 2>{inputs.positions[node].z, points.radius[i]};
      sp.varianceZ() = varianceScale * inputs.variances[node][1];
      sp.varianceR() = varianceScale * inputs.variances[node][0];
      if (useStripDetails && !inputs.stripIndex.empty() &&
          inputs.stripIndex[node] != detail::kNoStrip) {
        OuterStripSpacePointCalibrationDetails details =
            inputs.strips[inputs.stripIndex[node]];
        details.outerCenter[0] -= inputs.offset[0];
        details.outerCenter[1] -= inputs.offset[1];
        sp.outerStripCalibrationDetails() = details;
      }
    }
    result.binRanges.emplace_back(
        begin, static_cast<std::uint32_t>(spacePoints.size()));
  }
  result.layerRangesBegin.push_back(
      static_cast<std::uint32_t>(layerRanges.size()));

  // derived once per space point, not for every doublet candidate
  if (useStripDetails) {
    DoubletSeedFinder::addDerivedStripCalibrationColumn(spacePoints);
  }
  return result;
}

/// The azimuthal-swing doublet cut, see `Config::doubletDPhiCut`
class DoubletSwingCut {
 public:
  DoubletSwingCut(const GbtsGridTripletSearch::Config& config,
                  const SearchPoints& points)
      : m_cfg(config), m_phi(points.phi), m_asinD0OverR(points.radius.size()) {
    for (std::size_t i = 0; i < m_asinD0OverR.size(); ++i) {
      m_asinD0OverR[i] = std::asin(std::min(
          1.f, m_cfg.doubletDPhiD0Max / std::max(points.radius[i], 1.f)));
    }
  }

  bool operator()(const ConstSpacePointProxy& middle,
                  const ConstSpacePointProxy& other, float /*cotTheta*/,
                  bool /*isBottomCandidate*/) const {
    constexpr float pi = std::numbers::pi_v<float>;
    const float rM = middle.zr()[1];
    const float rO = other.zr()[1];
    const auto iM = middle.copiedFromIndex();
    const auto iO = other.copiedFromIndex();
    float dPhi = m_phi[iO] - m_phi[iM];
    if (dPhi > pi) {
      dPhi -= 2.f * pi;
    } else if (dPhi < -pi) {
      dPhi += 2.f * pi;
    }
    // asin(d0 / r) falls with r, so the swing is the magnitude
    const float swing = std::abs(m_asinD0OverR[iO] - m_asinD0OverR[iM]);
    const float bound =
        m_cfg.doubletDPhiConst +
        m_cfg.doubletDPhiSlope * (std::max(rM, rO) - std::min(rM, rO)) +
        std::min(m_cfg.doubletDPhiCap, swing);
    return std::abs(dPhi) <= bound;
  }

 private:
  const GbtsGridTripletSearch::Config& m_cfg;
  const std::vector<float>& m_phi;
  std::vector<float> m_asinD0OverR;
};

/// @return The radial range of the space points, less the margins
std::pair<float, float> radialRange(const SpacePointContainer& spacePoints,
                                    const float minMargin,
                                    const float maxMargin) {
  float rMin = std::numeric_limits<float>::max();
  float rMax = std::numeric_limits<float>::lowest();
  for (const auto sp : spacePoints) {
    rMin = std::min(sp.zr()[1], rMin);
    rMax = std::max(sp.zr()[1], rMax);
  }
  return {std::floor(rMin / 2) * 2 + minMargin,
          std::floor(rMax / 2) * 2 - maxMargin};
}

}  // namespace

GbtsGridTripletSearch::GbtsGridTripletSearch(
    const Config& config, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_logger(std::move(logger)),
      m_filterLogger(m_logger->cloneWithSuffix("Filter")),
      m_seeder(m_logger->cloneWithSuffix("Finder")) {
  const std::size_t nZBins =
      m_cfg.grid.zBinEdges.empty() ? 0 : m_cfg.grid.zBinEdges.size() - 1;
  if (!m_cfg.middleRRanges.empty() && m_cfg.middleRRanges.size() != nZBins) {
    throw std::invalid_argument(
        "GbtsGridTripletSearch: middleRRanges needs one entry per z bin");
  }
}

void GbtsGridTripletSearch::findTriplets(
    const Inputs& inputs, const float bFieldInZ,
    std::vector<std::array<std::uint32_t, 3>>& triplets,
    std::vector<float>& quality, std::uint32_t* nForwardCut) const {
  CylindricalSpacePointGrid::Config gridCfg = m_cfg.grid;
  gridCfg.bFieldInZ = bFieldInZ;
  CylindricalSpacePointGrid grid(gridCfg, logger().cloneWithSuffix("Grid"));
  const SearchPoints points = fillGrid(inputs, grid);
  BinnedSpacePoints binned = makeSpacePoints(
      inputs, points, grid, m_cfg.useStripDetails, m_cfg.varianceScale);
  SpacePointContainer& spacePoints = binned.spacePoints;

  DoubletSeedFinder::Config bottomCfg = m_cfg.bottomDoublets;
  DoubletSeedFinder::Config topCfg = m_cfg.topDoublets;
  std::optional<DoubletSwingCut> swingCut;
  if (m_cfg.doubletDPhiCut) {
    swingCut.emplace(m_cfg, points);
    bottomCfg.experimentCuts.connect(*swingCut);
    topCfg.experimentCuts.connect(*swingCut);
  }
  const auto bottomFinder = DoubletSeedFinder::create(
      DoubletSeedFinder::DerivedConfig(bottomCfg, bFieldInZ));
  const auto topFinder = DoubletSeedFinder::create(
      DoubletSeedFinder::DerivedConfig(topCfg, bFieldInZ));
  const auto tripletFinder = TripletSeedFinder::create(
      TripletSeedFinder::DerivedConfig(m_cfg.triplets, bFieldInZ));

  BroadTripletSeedFilter::State filterState;
  BroadTripletSeedFilter::Cache filterCache;
  TripletSeeder::Cache cache;
  const BroadTripletSeedFilter filter(m_cfg.filter, filterState, filterCache,
                                      *m_filterLogger);

  std::pair<float, float> middleR{0.f, 0.f};
  if (m_cfg.middleRRanges.empty()) {
    middleR = radialRange(spacePoints, m_cfg.middleRMinMargin,
                          m_cfg.middleRMaxMargin);
  }
  // whether a doublet may go from the outer to the inner layer
  const auto connects = [&](const GbtsLayerIndex outer,
                            const GbtsLayerIndex inner) {
    return inputs
               .allowedPairs[static_cast<std::size_t>(outer) * inputs.nLayers +
                             inner] != 0;
  };

  std::vector<SpacePointContainer::ConstRange> bottomRanges;
  std::vector<SpacePointContainer::ConstRange> topRanges;
  SeedContainer seeds;
  for (const auto [bottom, middle, top] : grid.binnedGroup()) {
    if (middle >= binned.binRanges.size()) {
      throw std::runtime_error(
          "GbtsGridTripletSearch: the grid returned an unreasonable middle "
          "bin");
    }
    // all the middle space points of a group are in one z bin
    const SpacePointIndexRange& middleRange = binned.binRanges[middle];
    if (!m_cfg.middleRRanges.empty() &&
        middleRange.first != middleRange.second) {
      const std::vector<float>& zBinEdges = m_cfg.grid.zBinEdges;
      const float zM = spacePoints.at(middleRange.first).zr()[0];
      const auto edge = std::ranges::lower_bound(zBinEdges, zM);
      auto zBin = static_cast<std::size_t>(edge - zBinEdges.begin());
      zBin = zBin == 0 ? zBin : zBin - 1;
      middleR = {m_cfg.middleRRanges[zBin][0], m_cfg.middleRRanges[zBin][1]};
    }

    // each middle layer with the bottom and top layers it connects to
    for (const auto& m : binned.layerRangesOf(middle)) {
      bottomRanges.clear();
      topRanges.clear();
      for (const std::size_t b : bottom) {
        for (const auto& l : binned.layerRangesOf(b)) {
          if (connects(m.layer, l.layer)) {
            bottomRanges.push_back(spacePoints.range(l.range).asConst());
          }
        }
      }
      if (bottomRanges.empty()) {
        continue;
      }
      for (const std::size_t t : top) {
        for (const auto& l : binned.layerRangesOf(t)) {
          if (connects(l.layer, m.layer)) {
            topRanges.push_back(spacePoints.range(l.range).asConst());
          }
        }
      }
      if (topRanges.empty()) {
        continue;
      }
      m_seeder.createSeedsFromGroups(
          cache, *bottomFinder, *topFinder, *tripletFinder, filter, spacePoints,
          bottomRanges, spacePoints.range(m.range).asConst(), topRanges,
          middleR, seeds);
    }
  }

  // the triplets as nodes, without those the forward cut drops
  triplets.clear();
  quality.clear();
  triplets.reserve(seeds.size());
  quality.reserve(seeds.size());
  std::uint32_t nDropped = 0;
  for (const auto seed : seeds) {
    const auto indices = seed.spacePointIndices();
    std::array<std::array<float, 3>, 3> positions{};
    std::array<std::uint32_t, 3> triplet{};
    for (std::size_t k = 0; k < 3; ++k) {
      const auto sp = spacePoints.at(indices[k]);
      positions[k] = {sp.xy()[0], sp.xy()[1], sp.zr()[0]};
      triplet[k] = inputs.nodes[sp.copiedFromIndex()];
    }
    if (dropForward(positions,
                    spacePoints.at(indices[2]).zr()[1] -
                        spacePoints.at(indices[0]).zr()[1],
                    seed.quality())) {
      ++nDropped;
      continue;
    }
    triplets.push_back(triplet);
    quality.push_back(seed.quality());
  }
  if (nForwardCut != nullptr) {
    *nForwardCut = nDropped;
  }
}

bool GbtsGridTripletSearch::dropForward(
    const std::array<std::array<float, 3>, 3>& positions, const float lever,
    const float quality) const {
  if (!m_cfg.forwardCut.connected() || lever <= 0.f) {
    return false;
  }
  const float eta = std::asinh((positions[2][2] - positions[0][2]) / lever);
  return std::abs(eta) >= m_cfg.forwardCutMinAbsEta &&
         m_cfg.forwardCut(positions, quality);
}

}  // namespace Acts::Experimental
