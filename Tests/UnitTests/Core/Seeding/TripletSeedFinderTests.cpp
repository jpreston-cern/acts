// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/Seeding/DoubletSeedFinder.hpp"
#include "Acts/Seeding/TripletSeedFinder.hpp"

#include <cmath>
#include <cstddef>
#include <set>
#include <utility>
#include <vector>

using namespace Acts::UnitLiterals;

namespace Acts::Test {

namespace {

constexpr float kMiddleR = 300_mm;
constexpr float kDeltaR = 100_mm;

// Index of the bottom and of the top space point of a triplet
using BottomTop = std::pair<SpacePointIndex, SpacePointIndex>;

// Adds a stereo strip space point in the x-z plane
SpacePointIndex addStripSpacePoint(SpacePointContainer& container, float r,
                                   float z) {
  const float halfY = 0.1_mm;
  const float halfZ = 10_mm;

  auto sp = container.createSpacePoint();
  sp.xy() = {r, 0};
  sp.zr() = {z, r};
  sp.varianceZ() = 1_mm;
  sp.varianceR() = 0;
  sp.outerStripCalibrationDetails() = {
      {r, 0, z}, {2_mm, 0, 0}, {0, halfY, halfZ}, {0, -halfY, halfZ}};
  return sp.index();
}

// cot(theta) of the doublets, in steps that do not divide the windows tested
std::vector<float> cotThetas(float step) {
  std::vector<float> values;
  for (float cotTheta = -6; cotTheta < 6; cotTheta += step) {
    values.push_back(cotTheta);
  }
  return values;
}

// The triplets found with every cut but the cot(theta) window wide open
std::set<BottomTop> findTriplets(float cotThetaDiffMax, float slope) {
  SpacePointContainer container(
      SpacePointColumns::PackedXY | SpacePointColumns::PackedZR |
      SpacePointColumns::VarianceZ | SpacePointColumns::VarianceR |
      SpacePointColumns::StripCalibrationDetails);
  const SpacePointIndex middle = addStripSpacePoint(container, kMiddleR, 0);

  // straight doublets in the frame of the middle space point, so u is the
  // inverse distance and v vanishes; the large error switches off the cut on
  // the calibrated cot(theta) difference
  const auto makeDoublets = [&](float step, float side) {
    DoubletsForMiddleSp doublets;
    for (const float cotTheta : cotThetas(step)) {
      const SpacePointIndex index = addStripSpacePoint(
          container, kMiddleR + side * kDeltaR, side * kDeltaR * cotTheta);
      doublets.emplace_back(index, cotTheta, 1 / kDeltaR, 1e6, side / kDeltaR,
                            0, side * kDeltaR, 0);
    }
    return doublets;
  };
  const DoubletsForMiddleSp bottoms = makeDoublets(0.37f, -1);
  const DoubletsForMiddleSp tops = makeDoublets(0.0531f, 1);

  TripletSeedFinder::Config config;
  config.useStripInfo = true;
  config.sortedByCotTheta = true;
  config.impactMax = 1_m;
  config.toleranceParam = 1e6;
  config.cotThetaDiffMax = cotThetaDiffMax;
  config.cotThetaDiffMaxSlope = slope;
  const auto finder =
      TripletSeedFinder::create(TripletSeedFinder::DerivedConfig(config, 2_T));

  const ConstSpacePointProxy spM = std::as_const(container)[middle];

  // both are filled in ascending cot(theta)
  std::set<BottomTop> triplets;
  DoubletsForMiddleSp::Range remainingTops = tops.range();
  for (const auto bottom : bottoms.range()) {
    TripletTopCandidates candidates;
    remainingTops = finder->createTripletTopCandidates(
        container, spM, bottom, remainingTops, candidates);
    for (TripletTopCandidates::Index i = 0; i < candidates.size(); ++i) {
      triplets.emplace(bottom.spacePointIndex(), candidates[i].spacePoint());
    }
  }
  return triplets;
}

// The triplets inside the window, from every pair of doublets
std::set<BottomTop> expectedTriplets(float cotThetaDiffMax, float slope) {
  const std::vector<float> bottoms = cotThetas(0.37f);
  const std::vector<float> tops = cotThetas(0.0531f);
  std::set<BottomTop> triplets;
  for (std::size_t b = 0; b < bottoms.size(); ++b) {
    for (std::size_t t = 0; t < tops.size(); ++t) {
      if (std::abs(bottoms[b] - tops[t]) <=
          cotThetaDiffMax + slope * bottoms[b] * bottoms[b]) {
        // the middle space point is the first, then the bottom ones
        triplets.emplace(static_cast<SpacePointIndex>(1 + b),
                         static_cast<SpacePointIndex>(1 + bottoms.size() + t));
      }
    }
  }
  return triplets;
}

void checkTriplets(float cotThetaDiffMax, float slope) {
  const std::set<BottomTop> found = findTriplets(cotThetaDiffMax, slope);
  const std::set<BottomTop> expected = expectedTriplets(cotThetaDiffMax, slope);
  BOOST_CHECK(!expected.empty());
  BOOST_CHECK_EQUAL(found.size(), expected.size());
  BOOST_CHECK(found == expected);
}

}  // namespace

BOOST_AUTO_TEST_SUITE(SeedingSuite)

// The sorted top doublets are left early and advanced past for good, on the
// edges of the window, so compare with all pairs.
BOOST_AUTO_TEST_CASE(StripCotThetaWindowIsConstantByDefault) {
  BOOST_CHECK_EQUAL(TripletSeedFinder::Config{}.cotThetaDiffMaxSlope, 0);
  checkTriplets(0.1f, 0);
}

BOOST_AUTO_TEST_CASE(StripCotThetaWindowGrowsWithTheSlope) {
  checkTriplets(0.1f, 0.015f);
  // close to the largest slope allowed for |cot(theta)| < 6
  checkTriplets(0.1f, 0.08f);

  BOOST_CHECK_GT(findTriplets(0.1f, 0.015f).size(),
                 findTriplets(0.1f, 0).size());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace Acts::Test
