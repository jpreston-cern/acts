// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/StripSpacePointCalibrationDetails.hpp"
#include "Acts/Seeding/BroadTripletSeedFilter.hpp"
#include "Acts/Seeding/CylindricalSpacePointGrid.hpp"
#include "Acts/Seeding/DoubletSeedFinder.hpp"
#include "Acts/Seeding/GbtsLayerDescription.hpp"
#include "Acts/Seeding/TripletSeedFinder.hpp"
#include "Acts/Seeding/TripletSeeder.hpp"
#include "Acts/Seeding/detail/GbtsGraphTypes.hpp"
#include "Acts/Utilities/Delegate.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace Acts::Experimental {

/// Finds triplets among GBTS graph nodes with the grid triplet seeder.
///
/// Const after construction, so it may run on several events at once.
class GbtsGridTripletSearch {
 public:
  /// A cut on a triplet, true to drop it: takes the (x, y, z) of its space
  /// points relative to `Inputs::offset`, bottom to top, and its quality (the
  /// seed filter's weight)
  using TripletCut =
      Delegate<bool(const std::array<std::array<float, 3>, 3>&, float)>;

  /// Configuration of the search
  struct Config {
    /// Space point grid; its `bFieldInZ` is set per event
    CylindricalSpacePointGrid::Config grid;
    /// Doublet finder from the middle space point to the bottom ones; its
    /// `experimentCuts` are set by the search itself
    DoubletSeedFinder::Config bottomDoublets;
    /// Doublet finder from the middle space point to the top ones, as
    /// `bottomDoublets`
    DoubletSeedFinder::Config topDoublets;
    /// Triplet finder
    TripletSeedFinder::Config triplets;
    /// Seed filter
    BroadTripletSeedFilter::Config filter;

    /// Fill the stereo pairs of the strip space points into the seeder's
    /// container, for the strip calibration of the doublets and the triplet
    /// strip checks
    bool useStripDetails = true;

    /// Radial range of the middle space points per z bin of the grid; empty to
    /// take the range of the space points themselves, less the two margins
    std::vector<std::array<float, 2>> middleRRanges;
    /// Margin above the smallest space point radius, see `middleRRanges`
    float middleRMinMargin = 10.f * UnitConstants::mm;
    /// Margin below the largest space point radius, see `middleRRanges`
    float middleRMaxMargin = 10.f * UnitConstants::mm;

    /// Scale applied to the space point variances before the triplet checks
    float varianceScale = 1.f;

    /// Cut on the azimuth between the two space points of a doublet, at most
    /// const + slope * deltaR + the largest swing an impact parameter of
    /// `doubletDPhiD0Max` allows, held to `doubletDPhiCap`
    bool doubletDPhiCut = false;
    /// Largest impact parameter of the swing cut
    float doubletDPhiD0Max = 0.f * UnitConstants::mm;
    /// Constant term of the swing cut
    float doubletDPhiConst = 0.015f * UnitConstants::rad;
    /// Curvature term of the swing cut per mm of radial distance
    float doubletDPhiSlope = 2e-4f * UnitConstants::rad / UnitConstants::mm;
    /// Largest impact parameter term of the swing cut
    float doubletDPhiCap = 10.f * UnitConstants::rad;

    /// Experiment specific cut of the triplets with |eta| (bottom to top) at or
    /// above `forwardCutMinAbsEta`, before they reach the graph. The callable
    /// must outlive the search and be thread safe.
    TripletCut forwardCut;
    /// See `forwardCut`.
    float forwardCutMinAbsEta = 1.4f;
  };

  /// The space points to search, as graph nodes
  struct Inputs {
    /// Packed (x, y, z, r) per node
    std::span<const detail::GbtsNodePosition> positions;
    /// (varianceR, varianceZ) per node
    std::span<const std::array<float, 2>> variances;
    /// The stereo pairs, reached through `stripIndex`
    std::span<const OuterStripSpacePointCalibrationDetails> strips;
    /// Index into `strips` per node, `detail::kNoStrip` for a node without a
    /// pair; empty when no node has one
    std::span<const std::uint32_t> stripIndex;
    /// The nodes searched, in the order they enter the grid
    std::span<const std::uint32_t> nodes;
    /// Subtracted from the node x and y positions (and the strip centres), e.g.
    /// an uncorrected beam spot
    std::array<float, 2> offset{0.f, 0.f};
    /// Layer per node
    std::span<const GbtsLayerIndex> layers;
    /// Layer pairs a doublet may connect, `nLayers` x `nLayers`, the outer
    /// layer first
    std::span<const std::uint8_t> allowedPairs;
    /// Number of layers of `allowedPairs`
    std::uint32_t nLayers = 0;
  };

  /// @param config The configuration
  /// @param logger The logger
  explicit GbtsGridTripletSearch(const Config& config,
                                 std::unique_ptr<const Logger> logger =
                                     getDefaultLogger("GbtsGridTripletSearch",
                                                      Logging::Level::INFO));

  /// Find the triplets of one event.
  /// @param inputs The nodes searched
  /// @param bFieldInZ The magnetic field along z
  /// @param triplets Filled with the triplets as nodes (bottom, middle, top),
  ///        in the order the seeder makes them
  /// @param quality Filled with the quality of each triplet
  /// @param nForwardCut If not null, set to the number of triplets dropped by
  ///        `Config::forwardCut`
  void findTriplets(const Inputs& inputs, float bFieldInZ,
                    std::vector<std::array<std::uint32_t, 3>>& triplets,
                    std::vector<float>& quality,
                    std::uint32_t* nForwardCut = nullptr) const;

  /// @return The configuration
  const Config& config() const { return m_cfg; }

 private:
  /// @param positions The (x, y, z) of a triplet's space points, bottom to top
  /// @param lever Radial distance from the bottom to the top one
  /// @param quality The triplet's quality
  /// @return Whether `Config::forwardCut` drops it
  bool dropForward(const std::array<std::array<float, 3>, 3>& positions,
                   float lever, float quality) const;

  const Logger& logger() const { return *m_logger; }

  Config m_cfg;
  std::unique_ptr<const Logger> m_logger;
  std::unique_ptr<const Logger> m_filterLogger;
  TripletSeeder m_seeder;
};

}  // namespace Acts::Experimental
