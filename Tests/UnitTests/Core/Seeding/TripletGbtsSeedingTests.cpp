// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/SeedContainer.hpp"
#include "Acts/EventData/SpacePointContainer.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/MagneticField/ConstantBField.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Seeding/BroadTripletSeedFilter.hpp"
#include "Acts/Seeding/DoubletSeedFinder.hpp"
#include "Acts/Seeding/GbtsBinConnection.hpp"
#include "Acts/Seeding/GbtsGeometry.hpp"
#include "Acts/Seeding/GbtsGridTripletSearch.hpp"
#include "Acts/Seeding/GbtsTrackingFilter.hpp"
#include "Acts/Seeding/TripletGbtsGraphBuilder.hpp"
#include "Acts/Seeding/TripletGbtsNodes.hpp"
#include "Acts/Seeding/TripletGbtsSeedSelector.hpp"
#include "Acts/Seeding/TripletSeedFinder.hpp"
#include "Acts/Seeding/detail/TripletGbtsGraphTypes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// Harness for the triplet GBTS graph, the displaced (large radius) graph built
// from grid triplets: displaced helices on a toy strip barrel, a grid triplet
// search on the graph nodes, and checks, from the geometry alone, that the
// graph and the seeds extracted from it hold every track.

namespace Acts::Test {

namespace {

using namespace Acts::UnitLiterals;
using Experimental::GbtsLayerTechnology;
using Experimental::GbtsLayerType;

/// The region the triplet graph is asked to cover.
constexpr float kD0Max = 300.f;
constexpr float kZ0Max = 500.f;
constexpr float kMaxOuterRadius = 1050.f;

/// Half-length in z of every strip barrel layer. Wide enough that a track at
/// the z0 limit still crosses all four.
constexpr float kBarrelHalfZ = 1500.f;

/// Eta bin width the layers are split into, as in ATLAS'
/// createLinkingScheme.py.
constexpr float kEtaBinWidth = 0.2f;

/// One strip barrel layer. The ids follow ATLAS, which the seeder still keys
/// on: barrel ids 1000 apart are adjacent.
struct LayerSpec {
  Experimental::GbtsExperimentLayerId id{};
  float radius{};
  /// A pixel layer: its nodes carry no stereo pair.
  bool pixel = false;
};

/// Layers plus the connector links between them, outer (src) to inner (dst).
struct ToyDetector {
  std::vector<LayerSpec> layers;
  std::vector<std::pair<Experimental::GbtsExperimentLayerId,
                        Experimental::GbtsExperimentLayerId>>
      links;
};

/// Four strip barrel layers, spaced roughly like the ITk strip barrel, all
/// inside `kMaxOuterRadius`.
///
/// Every layer sits outside `kD0Max`, which the displaced phi window needs:
/// it takes acos(d0Max / r) of a bin's radius, and a layer inside the d0
/// limit would hand that a value above one.
ToyDetector stripBarrelDetector() {
  return {{{80000, 400.f}, {81000, 560.f}, {82000, 760.f}, {83000, 1000.f}},
          {{81000, 80000}, {82000, 81000}, {83000, 82000}}};
}

/// Changes the layer pairs after they are filled.
using ConnectionTweak =
    std::function<void(std::vector<Experimental::GbtsBinConnection>&)>;

std::shared_ptr<Experimental::GbtsGeometry> makeGeometry(
    const ToyDetector& detector, const ConnectionTweak& connectionTweak = {}) {
  std::vector<Experimental::GbtsLayerDescription> layers;
  layers.reserve(detector.layers.size());
  for (const LayerSpec& spec : detector.layers) {
    Experimental::GbtsLayerDescription layer;
    layer.id = spec.id;
    layer.type = GbtsLayerType::Barrel;
    layer.technology =
        spec.pixel ? GbtsLayerTechnology::Pixel : GbtsLayerTechnology::Strip;
    layer.refCoord = spec.radius;
    layer.minBound = -kBarrelHalfZ;
    layer.maxBound = kBarrelHalfZ;
    layers.push_back(layer);
  }

  std::vector<Experimental::GbtsBinConnection> connections;
  connections.reserve(detector.links.size());
  for (const auto& [src, dst] : detector.links) {
    // all eta bins of the two layers
    connections.push_back({.src = {.layer = src}, .dst = {.layer = dst}});
  }
  if (connectionTweak) {
    connectionTweak(connections);
  }

  // The bin table is what decides which eta bins may be connected at all, and
  // it is built against a z0 range. Left at its default of +-168mm it would
  // only link bins a track from the beamspot could cross, and a displaced
  // track starting half a metre down the beamline would have no link to
  // travel along however well it passed the cuts.
  const Experimental::GbtsZ0Range z0Range{-kZ0Max, kZ0Max};

  return std::make_shared<Experimental::GbtsGeometry>(layers, connections,
                                                      kEtaBinWidth, z0Range);
}

/// A displaced helix, given at its perigee.
///
/// The prompt suite's tracks are straight lines through the origin, which is
/// the one thing the triplet graph may not assume, so these carry a real
/// impact parameter and a real curvature instead.
struct Track {
  /// Signed transverse impact parameter.
  float d0{};
  /// Longitudinal impact parameter.
  float z0{};
  /// Azimuth of the track direction at the perigee.
  float phi0{};
  /// cot(theta), constant along a helix.
  float tau{};
  /// Transverse radius of curvature.
  float radius{};
  /// +1 for a track turning anticlockwise.
  int sense{};

  /// Centre of the transverse circle.
  std::array<float, 2> centre() const {
    // the left normal of the direction at the perigee, which both the perigee
    // and the centre lie along
    const float nx = -std::sin(phi0);
    const float ny = std::cos(phi0);
    const float d = d0 + static_cast<float>(sense) * radius;
    return {d * nx, d * ny};
  }

  /// Transverse position at turn angle @p t from the perigee.
  std::array<float, 2> position(const float t) const {
    const std::array<float, 2> c = centre();
    const float vx = d0 * -std::sin(phi0) - c[0];
    const float vy = d0 * std::cos(phi0) - c[1];
    const float a = static_cast<float>(sense) * t;
    return {c[0] + vx * std::cos(a) - vy * std::sin(a),
            c[1] + vx * std::sin(a) + vy * std::cos(a)};
  }

  /// Unit direction at turn angle @p t, transverse part then tau.
  std::array<float, 3> direction(const float t) const {
    const std::array<float, 2> c = centre();
    const float vx = d0 * -std::sin(phi0) - c[0];
    const float vy = d0 * std::cos(phi0) - c[1];
    const float a =
        static_cast<float>(sense) * t + 0.5f * std::numbers::pi_v<float>;
    const float dx =
        static_cast<float>(sense) * (vx * std::cos(a) - vy * std::sin(a));
    const float dy =
        static_cast<float>(sense) * (vx * std::sin(a) + vy * std::cos(a));
    return {dx / radius, dy / radius, tau};
  }

  /// z at turn angle @p t. The transverse path from the perigee is radius * t.
  float z(const float t) const { return z0 + tau * radius * t; }
};

/// Where a track crosses a layer, or nothing if it never reaches it or leaves
/// the barrel first. The transverse radius grows monotonically with the turn
/// angle over half a turn, so a bisection settles it.
std::optional<float> crossingAngle(const Track& track, const float radius) {
  const auto radiusAt = [&](const float t) {
    const std::array<float, 2> p = track.position(t);
    return std::hypot(p[0], p[1]);
  };

  constexpr float pi = std::numbers::pi_v<float>;
  if (radiusAt(pi) < radius) {
    // the track turns back before reaching the layer
    return std::nullopt;
  }

  float lo = 0.f;
  float hi = pi;
  for (int i = 0; i < 80; ++i) {
    const float mid = 0.5f * (lo + hi);
    (radiusAt(mid) < radius ? lo : hi) = mid;
  }
  return 0.5f * (lo + hi);
}

/// Tracks spread over the full region the graph is configured for: the whole
/// d0 and z0 range, both charges, both signs of eta and all of phi.
std::vector<Track> makeDisplacedTracks() {
  constexpr float pi = std::numbers::pi_v<float>;
  constexpr std::size_t nTracks = 16;

  std::vector<Track> tracks;
  tracks.reserve(nTracks);

  for (std::size_t i = 0; i < nTracks; ++i) {
    const float frac = static_cast<float>(i) / nTracks;
    Track track;
    // half a step offset so no track sits on the phi wrap-around
    track.phi0 = -pi + 2 * pi * (frac + 0.5f / nTracks);
    // the full d0 range, alternating sign, short of the configured limit
    track.d0 = (i % 2 == 0 ? 1.f : -1.f) * 0.92f * kD0Max * frac;
    // the full z0 range, walked the other way so it does not track d0
    track.z0 = (i % 4 < 2 ? 1.f : -1.f) * 0.95f * kZ0Max * (1.f - frac);
    track.tau = -0.8f + 1.6f * frac;
    // 2 to 10 GeV at 2T, comfortably inside the q/pT cut
    track.radius = 3333.f + 13333.f * frac;
    track.sense = (i % 2 == 0) ? 1 : -1;
    tracks.push_back(track);
  }
  return tracks;
}

/// A tight bundle of displaced tracks, close enough in every coordinate that
/// the graph forms edges across them.
///
/// The prompt suite's dense case packs tracks into a narrow phi and tau
/// window. Displaced, phi is not enough on its own: d0 moves a track's azimuth
/// at a given radius by acos(d0 / r), so a wide d0 range fans the bundle back
/// out however close its directions are. These share a d0 to within a couple
/// of centimetres, which is what puts their hits on top of one another, and it
/// is the case the prompt graph never has to face.
///
/// The tau range is the one thing kept open. Two tracks closer in tau than
/// `tauRatioCut` are not two tracks as far as the graph is concerned, so
/// packing them tighter than that measures nothing but the fixture: adjacent
/// tracks here differ by about 1.5%, against a cut of 0.7%.
std::vector<Track> makeDenseDisplacedTracks() {
  constexpr std::size_t nTracks = 40;

  std::vector<Track> tracks;
  tracks.reserve(nTracks);

  for (std::size_t i = 0; i < nTracks; ++i) {
    const float frac = static_cast<float>(i) / nTracks;
    Track track;
    track.phi0 = -0.03f + 0.06f * frac;
    track.d0 = 240.f + 24.f * frac;
    track.z0 = 240.f + 40.f * frac;
    track.tau = 0.20f + 0.30f * frac;
    track.radius = 3333.f + 13333.f * frac;
    track.sense = (i % 2 == 0) ? 1 : -1;
    tracks.push_back(track);
  }
  return tracks;
}

/// A strip module of the toy barrel, roughly the ITk strip barrel.
constexpr float kStereoAngle = 26e-3f;
constexpr float kModuleGap = 2.f;
constexpr float kStripHalfLength = 30.f;
/// Position variances of the toy space points: about the z resolution of a
/// stereo strip pair, and a small radial one.
constexpr float kVarianceZ = 0.1f;
constexpr float kVarianceR = 0.01f;

/// One hit per crossed layer per track.
///
/// Every hit carries the stereo pair it was formed from, built so that the
/// calibration run against the true direction returns the true crossing: the
/// outer sensor is centred on it and the inner one sits a module gap back
/// along the track.
///
/// @param detector the toy detector
/// @param tracks the tracks crossing it
/// @param walk how far along the strip the uncalibrated point is put
/// @return the space points
SpacePointContainer makeSpacePoints(const ToyDetector& detector,
                                    const std::vector<Track>& tracks,
                                    const float walk = 0.f) {
  SpacePointContainer container(
      SpacePointColumns::CopiedFromIndex | SpacePointColumns::X |
      SpacePointColumns::Y | SpacePointColumns::Z | SpacePointColumns::R |
      SpacePointColumns::Phi | SpacePointColumns::VarianceZ |
      SpacePointColumns::VarianceR |
      SpacePointColumns::StripCalibrationDetails);

  auto layerColumn =
      container.createColumn<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  auto clusterWidthColumn = container.createColumn<float>("clusterWidth");
  auto localPositionColumn = container.createColumn<float>("localPositionY");
  auto trackColumn = container.createColumn<std::uint32_t>("trackId");

  container.reserve(
      static_cast<std::uint32_t>(tracks.size() * detector.layers.size()));

  for (std::size_t track = 0; track < tracks.size(); ++track) {
    for (std::size_t layer = 0; layer < detector.layers.size(); ++layer) {
      const std::optional<float> turn =
          crossingAngle(tracks[track], detector.layers[layer].radius);
      if (!turn.has_value()) {
        continue;
      }

      const std::array<float, 2> xy = tracks[track].position(*turn);
      const float z = tracks[track].z(*turn);
      if (std::abs(z) > kBarrelHalfZ) {
        continue;
      }
      const std::array<float, 3> point{xy[0], xy[1], z};
      const std::array<float, 3> direction = tracks[track].direction(*turn);

      // strips along z, the two sensors each rotated half the stereo angle
      // about the module normal
      const float r = std::hypot(xy[0], xy[1]);
      const std::array<float, 3> across{xy[1] / r, -xy[0] / r, 0.f};
      const float half = 0.5f * kStereoAngle;

      auto sp = container.createSpacePoint();
      // the uncalibrated point has walked along its own strip; a pixel hit
      // sits where the track crossed
      const float ownWalk = detector.layers[layer].pixel ? 0.f : walk;
      sp.x() = point[0] + ownWalk * std::sin(half) * across[0];
      sp.y() = point[1] + ownWalk * std::sin(half) * across[1];
      sp.z() = point[2] + ownWalk * std::cos(half);
      sp.r() = std::hypot(sp.x(), sp.y());
      sp.phi() = std::atan2(sp.y(), sp.x());
      sp.copiedFromIndex() = sp.index();
      sp.varianceZ() = kVarianceZ;
      sp.varianceR() = kVarianceR;
      // the dense layer index, not the GBTS layer id
      sp.extra(layerColumn) = static_cast<Experimental::GbtsLayerIndex>(layer);
      sp.extra(clusterWidthColumn) = 0.f;
      sp.extra(localPositionColumn) = 0.f;
      sp.extra(trackColumn) = static_cast<std::uint32_t>(track);

      OuterStripSpacePointCalibrationDetails details{};
      for (std::size_t side = 0; side < 2; ++side) {
        const float sign = side == 0 ? -1.f : 1.f;
        const std::array<float, 3> axis{sign * std::sin(half) * across[0],
                                        sign * std::sin(half) * across[1],
                                        std::cos(half)};
        std::array<float, 3>& halfVector =
            side == 0 ? details.innerHalfVector : details.outerHalfVector;
        for (std::size_t i = 0; i < 3; ++i) {
          halfVector[i] = axis[i] * kStripHalfLength;
        }
      }
      for (std::size_t i = 0; i < 3; ++i) {
        // the true crossing sits at the centre of the outer strip, and the
        // inner sensor a module gap back along the track
        details.outerCenter[i] = point[i];
        details.innerToOuterSeparation[i] = kModuleGap * direction[i];
      }
      sp.outerStripCalibrationDetails() = details;
    }
  }

  return container;
}

/// The grid triplet search configured for the toy barrel and the displaced
/// region: doublets up to the outermost layer, the strip calibration on, and a
/// loose seed filter, so that the triplets sharing a doublet survive to be
/// linked.
Experimental::GbtsGridTripletSearch::Config tripletSearchConfig() {
  Experimental::GbtsGridTripletSearch::Config config;
  config.grid.minPt = 1_GeV;
  config.grid.rMin = 0.f;
  config.grid.rMax = kMaxOuterRadius + 50.f;
  config.grid.zMin = -kBarrelHalfZ - 100.f;
  config.grid.zMax = kBarrelHalfZ + 100.f;
  config.grid.deltaRMax = 700.f;
  config.grid.cotThetaMax = 5.f;
  config.grid.impactMax = kD0Max;
  config.grid.zBinEdges = {config.grid.zMin, config.grid.zMax};

  for (DoubletSeedFinder::Config* doublets :
       {&config.bottomDoublets, &config.topDoublets}) {
    doublets->spacePointsSortedByRadius = true;
    doublets->deltaRMin = 20.f;
    doublets->deltaRMax = 700.f;
    doublets->impactMax = kD0Max;
    doublets->interactionPointCut = true;
    doublets->collisionRegionMin = -kZ0Max;
    doublets->collisionRegionMax = kZ0Max;
    doublets->cotThetaMax = 5.f;
    doublets->minPt = 1_GeV;
    doublets->stripCalibrationTolerance = 1.75f;
  }
  config.bottomDoublets.candidateDirection = Direction::Backward();
  config.topDoublets.candidateDirection = Direction::Forward();

  config.triplets.useStripInfo = true;
  config.triplets.minPt = 1_GeV;
  config.triplets.impactMax = kD0Max;

  config.filter.deltaRMin = 20.f;
  // the dense bundle puts all of its tracks through each middle space point;
  // the filter's cap per middle space point is not what is tested here
  config.filter.maxSeedsPerSpM = 100;

  config.useStripDetails = true;
  return config;
}

/// Everything the triplet graph and its seeds need. The geometry, the search
/// and the statistics are held by pointer, as the graph builder keeps their
/// address.
struct SeederSetup {
  std::shared_ptr<Experimental::GbtsGeometry> geometry;
  Experimental::TripletGbtsSeedSelector selector;
  std::unique_ptr<Experimental::GbtsGridTripletSearch> search;
  std::unique_ptr<Experimental::TripletGbtsGraphBuilder::Stats> stats;
  std::unique_ptr<Experimental::TripletGbtsGraphBuilder> graph;
  Experimental::GbtsTrackingFilter filter;
  float bFieldInZ{};
};

SeederSetup makeSeeder(
    const ToyDetector& detector,
    const std::function<void(Experimental::TripletGbtsGraphBuilder::Config&)>&
        graphTweak = {},
    const std::function<void(Experimental::TripletGbtsSeedSelector::Config&)>&
        selectorTweak = {},
    const ConnectionTweak& connectionTweak = {},
    const bool calibrateStrips = false) {
  auto geometry = makeGeometry(detector, connectionTweak);

  const auto makeLogger = []() -> std::unique_ptr<const Logger> {
    return getDefaultLogger("TripletGbtsTest", Logging::Level::WARNING);
  };

  Experimental::TripletGbtsSeedSelector::Config selectorConfig;
  // a link here is a grid triplet, so three nodes are a seed
  selectorConfig.minSeedLevel = 2;
  if (selectorTweak) {
    selectorTweak(selectorConfig);
  }

  Experimental::TripletGbtsGraphBuilder::Config graphConfig;
  if (graphTweak) {
    graphTweak(graphConfig);
  }

  auto search = std::make_unique<Experimental::GbtsGridTripletSearch>(
      tripletSearchConfig(), makeLogger());
  auto stats = std::make_unique<Experimental::TripletGbtsGraphBuilder::Stats>();
  auto graph = std::make_unique<Experimental::TripletGbtsGraphBuilder>(
      graphConfig, *search, *geometry, std::array<float, 2>{0.f, 0.f},
      stats.get());

  // the filter takes its z0 window from the geometry
  Experimental::GbtsTrackingFilter::Config filterConfig;
  filterConfig.calibrateStrips = calibrateStrips;

  return SeederSetup{
      .geometry = geometry,
      .selector =
          Experimental::TripletGbtsSeedSelector(selectorConfig, makeLogger()),
      .search = std::move(search),
      .stats = std::move(stats),
      .graph = std::move(graph),
      // a 1 GeV minimum pT: the filter keeps |q/pT| to 2/GeV
      .filter = Experimental::GbtsTrackingFilter(filterConfig, geometry, 1_GeV,
                                                 makeLogger()),
      .bFieldInZ = 2_T,
  };
}

/// The graph nodes of the space points.
Experimental::TripletGbtsNodes makeNodes(
    const SeederSetup& setup, const SpacePointContainer& spacePoints) {
  Experimental::TripletGbtsNodes nodes;
  nodes.extend(
      spacePoints,
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex"),
      *setup.geometry);
  return nodes;
}

/// The graph, plus what is needed to read it back against the tracks.
struct GraphRun {
  std::vector<Experimental::TripletGbtsGraphBuilder::EdgeType> edges;
  std::uint32_t nEdges{};
  std::uint32_t nConnections{};
  /// The inner neighbours of edge `e` are `neighbours[neighbourOffsets[e]]` up
  /// to `neighbours[neighbourOffsets[e + 1]]`, as the graph holds them.
  std::vector<std::uint32_t> neighbourOffsets;
  std::vector<std::uint32_t> neighbours;
  /// Node index of each space point, by space point index.
  std::vector<std::uint32_t> nodeOfSpacePoint;
  /// Space point index of each node.
  std::vector<std::uint32_t> spacePointOfNode;
  /// Edge index by (inner node, outer node).
  std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> edgeIndex;
  /// The builder's counts.
  Experimental::TripletGbtsGraphBuilder::Stats stats;
};

GraphRun buildGraph(const SeederSetup& setup,
                    const SpacePointContainer& spacePoints) {
  const Experimental::TripletGbtsNodes nodes = makeNodes(setup, spacePoints);

  GraphRun run;
  Experimental::detail::TripletGbtsGraph graph =
      setup.graph->buildTheGraph(nodes, setup.bFieldInZ);
  run.stats = *setup.stats;
  run.edges = std::move(graph.edgeStorage);
  run.nEdges = static_cast<std::uint32_t>(run.edges.size());
  run.nConnections = static_cast<std::uint32_t>(graph.neighbours.size());
  run.neighbourOffsets = std::move(graph.neighbourOffsets);
  run.neighbours = std::move(graph.neighbours);

  run.nodeOfSpacePoint.assign(spacePoints.size(), 0);
  run.spacePointOfNode.assign(nodes.size(), 0);
  for (std::uint32_t node = 0; node < nodes.size(); ++node) {
    run.nodeOfSpacePoint.at(nodes.spacePointIndices()[node]) = node;
    run.spacePointOfNode.at(node) = nodes.spacePointIndices()[node];
  }

  for (std::uint32_t e = 0; e < run.nEdges; ++e) {
    run.edgeIndex.emplace(std::pair{run.edges[e].n1, run.edges[e].n2}, e);
  }
  return run;
}

/// The space points of each track, innermost first.
std::vector<std::vector<std::uint32_t>> hitsPerTrack(
    const SpacePointContainer& spacePoints, const std::size_t nTracks) {
  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  std::vector<std::vector<std::uint32_t>> hits(nTracks);
  for (const auto& sp : spacePoints) {
    hits.at(sp.extra(trackColumn)).push_back(sp.index());
  }
  for (auto& track : hits) {
    std::ranges::sort(track, {}, [&](const std::uint32_t index) {
      return spacePoints.at(index).r();
    });
  }
  return hits;
}

/// What the graph owed the tracks and what it delivered.
struct Completeness {
  std::size_t expectedEdges{};
  std::size_t foundEdges{};
  std::size_t expectedLinks{};
  std::size_t foundLinks{};
  std::string report;
};

/// Every consecutive triple of hits on a track is a grid triplet the search
/// owes it, so every consecutive pair is an edge of the graph and every
/// consecutive triple an edge connection between the two edges that share the
/// middle hit.
Completeness checkCompleteness(const GraphRun& run,
                               const SpacePointContainer& spacePoints,
                               const std::vector<Track>& tracks) {
  const std::vector<std::vector<std::uint32_t>> hits =
      hitsPerTrack(spacePoints, tracks.size());

  Completeness result;
  std::ostringstream missing;

  for (std::size_t track = 0; track < tracks.size(); ++track) {
    const std::vector<std::uint32_t>& own = hits[track];
    std::vector<std::optional<std::uint32_t>> edgeOf(own.size());

    for (std::size_t i = 0; i + 1 < own.size(); ++i) {
      ++result.expectedEdges;
      const std::pair<std::uint32_t, std::uint32_t> key{
          run.nodeOfSpacePoint[own[i]], run.nodeOfSpacePoint[own[i + 1]]};
      const auto found = run.edgeIndex.find(key);
      if (found == run.edgeIndex.end()) {
        missing << "  track " << track << " edge sp " << own[i] << "->"
                << own[i + 1] << " missing\n";
        continue;
      }
      ++result.foundEdges;
      edgeOf[i] = found->second;
    }

    for (std::size_t i = 0; i + 2 < own.size(); ++i) {
      ++result.expectedLinks;
      if (!edgeOf[i].has_value() || !edgeOf[i + 1].has_value()) {
        missing << "  track " << track << " link at sp " << own[i + 1]
                << " has no edge to link\n";
        continue;
      }
      // the outer edge records the inner one as a neighbour
      const std::uint32_t outer = *edgeOf[i + 1];
      const auto begin = run.neighbours.begin() + run.neighbourOffsets[outer];
      const auto end = run.neighbours.begin() + run.neighbourOffsets[outer + 1];
      if (std::find(begin, end, *edgeOf[i]) == end) {
        missing << "  track " << track << " link sp " << own[i] << "->"
                << own[i + 1] << "->" << own[i + 2] << " missing\n";
        continue;
      }
      ++result.foundLinks;
    }
  }

  result.report = missing.str();
  return result;
}

/// What the seeder returned, per track.
struct SeedTally {
  /// Seeds whose innermost hit belongs to this track.
  std::vector<std::size_t> seeds;
  /// Hits in the longest of them.
  std::vector<std::size_t> longest;
  /// Hits the track left in the container.
  std::vector<std::size_t> hits;
  /// Seeds mixing hits of more than one track.
  std::size_t impure{};
  /// The most hits a seed mixing tracks takes from any one of them.
  std::size_t impureMostFromOneTrack{};
  /// The space point indices of every seed, in output order.
  std::vector<std::vector<std::uint32_t>> seedHits;
  std::string report;
};

/// Run the seeder and check the invariants that hold however dense the event
/// is: a seed holds hits of one track, innermost first.
SeedTally runSeeding(const SeederSetup& setup,
                     const SpacePointContainer& spacePoints,
                     const std::vector<Track>& tracks) {
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  const Experimental::TripletGbtsNodes nodes = makeNodes(setup, spacePoints);
  setup.selector.createSeeds(nodes,
                             setup.graph->buildTheGraph(nodes, setup.bFieldInZ),
                             setup.filter, seeds);

  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");

  SeedTally tally;
  tally.seeds.assign(tracks.size(), 0);
  tally.longest.assign(tracks.size(), 0);
  for (const std::vector<std::uint32_t>& own :
       hitsPerTrack(spacePoints, tracks.size())) {
    tally.hits.push_back(own.size());
  }

  for (const auto& seed : seeds) {
    const auto indices = seed.spacePointIndices();
    BOOST_REQUIRE_GE(indices.size(), 3u);
    tally.seedHits.emplace_back(indices.begin(), indices.end());
    const std::uint32_t track = spacePoints.at(indices[0]).extra(trackColumn);

    float previousR = -1.f;
    bool pure = true;
    for (const auto index : indices) {
      const auto sp = spacePoints.at(index);
      pure = pure && sp.extra(trackColumn) == track;
      BOOST_CHECK_GT(sp.r(), previousR);
      previousR = sp.r();
    }
    if (!pure) {
      ++tally.impure;
      std::map<std::uint32_t, std::size_t> perTrack;
      for (const auto index : indices) {
        const std::size_t n =
            ++perTrack[spacePoints.at(index).extra(trackColumn)];
        tally.impureMostFromOneTrack =
            std::max(tally.impureMostFromOneTrack, n);
      }
    }
    tally.seeds.at(track) += 1;
    tally.longest.at(track) = std::max(tally.longest.at(track), indices.size());
  }

  std::ostringstream detail;
  detail << "seeds: " << seeds.size() << " for " << tracks.size() << " tracks, "
         << tally.impure << " mixing tracks (at most "
         << tally.impureMostFromOneTrack << " hit(s) from one track)\n";
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    detail << "  track " << track << ": " << tally.seeds[track] << " seed(s)"
           << ", longest " << tally.longest[track] << " of "
           << tally.hits[track] << " hits\n";
  }
  tally.report = detail.str();
  return tally;
}

/// Three pixel barrel layers inside four strip ones, as the triplet graph is
/// extended into the outer pixel layers.
ToyDetector pixelStripBarrelDetector() {
  return {{{70000, 40.f, true},
           {71000, 80.f, true},
           {72000, 120.f, true},
           {80000, 200.f},
           {81000, 260.f},
           {82000, 320.f},
           {83000, 380.f}},
          {}};
}

/// Prompt, nearly straight tracks, which cross every layer of
/// `pixelStripBarrelDetector`.
Track promptTrack(const float phi0, const float tau) {
  return {.d0 = 0.f,
          .z0 = 0.f,
          .phi0 = phi0,
          .tau = tau,
          .radius = 1e5f,
          .sense = 1};
}

/// A graph made by hand: per track, an edge between each pair of consecutive
/// hits on `layers` and a link between each pair of consecutive edges, as the
/// grid triplets of a track alone would make it.
/// @param nodes The graph nodes
/// @param spacePoints The space points the nodes were made from
/// @param nTracks Number of tracks
/// @param layers Per track, the layers whose hits the chain takes, a range
///        [first, last)
/// @return The graph, ordered outside in
Experimental::detail::TripletGbtsGraph chainGraph(
    const Experimental::TripletGbtsNodes& nodes,
    const SpacePointContainer& spacePoints, const std::size_t nTracks,
    const std::vector<std::pair<std::size_t, std::size_t>>& layers) {
  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  const Experimental::detail::GbtsNodeView nodeView = nodes.nodeView();

  // each track's nodes on its layers, innermost first
  std::vector<std::vector<std::uint32_t>> chains(nTracks);
  for (std::uint32_t node = 0; node < nodes.size(); ++node) {
    const auto sp = spacePoints.at(nodes.spacePointIndices()[node]);
    const std::uint32_t track = sp.extra(trackColumn);
    const std::size_t layer = sp.extra(layerColumn);
    if (layer >= layers.at(track).first && layer < layers.at(track).second) {
      chains.at(track).push_back(node);
    }
  }

  Experimental::detail::TripletGbtsGraph graph;
  std::vector<std::pair<std::uint32_t, std::uint32_t>> links;
  for (std::vector<std::uint32_t>& chain : chains) {
    std::ranges::sort(chain, {}, [&](const std::uint32_t node) {
      return nodeView[node].r();
    });
    for (std::size_t i = 0; i + 1 < chain.size(); ++i) {
      const auto edge = static_cast<std::uint32_t>(graph.edgeStorage.size());
      graph.edgeStorage.emplace_back(chain[i], chain[i + 1]);
      if (i > 0) {
        links.emplace_back(edge, edge - 1);
      }
    }
  }
  Experimental::detail::orderOutsideIn(graph, links);
  return graph;
}

/// The space point count of the seeds of each track, with at most one seed
/// per track.
std::vector<std::size_t> seedSizesPerTrack(
    const SeederSetup& setup, const SpacePointContainer& spacePoints,
    const std::size_t nTracks,
    const std::vector<std::pair<std::size_t, std::size_t>>& layers) {
  const Experimental::TripletGbtsNodes nodes = makeNodes(setup, spacePoints);
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  setup.selector.createSeeds(nodes,
                             chainGraph(nodes, spacePoints, nTracks, layers),
                             setup.filter, seeds);

  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  std::vector<std::size_t> sizes(nTracks, 0);
  for (const auto& seed : seeds) {
    const auto indices = seed.spacePointIndices();
    const std::uint32_t track = spacePoints.at(indices[0]).extra(trackColumn);
    for (const auto index : indices) {
      BOOST_CHECK_EQUAL(spacePoints.at(index).extra(trackColumn), track);
    }
    BOOST_CHECK_EQUAL(sizes.at(track), 0u);
    sizes.at(track) = indices.size();
  }
  return sizes;
}

}  // namespace

BOOST_AUTO_TEST_SUITE(TripletGbtsSeeding)

// Guards the fixture: the tracks have to actually be displaced, actually reach
// the layers, and actually stay inside the region the search is configured for.
BOOST_AUTO_TEST_CASE(DisplacedInputIsWellFormed) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  float largestD0 = 0.f;
  float largestZ0 = 0.f;
  for (const Track& track : tracks) {
    largestD0 = std::max(largestD0, std::abs(track.d0));
    largestZ0 = std::max(largestZ0, std::abs(track.z0));
    BOOST_CHECK_LT(std::abs(track.d0), kD0Max);
    BOOST_CHECK_LT(std::abs(track.z0), kZ0Max);
  }
  // the region is covered, not just its middle
  BOOST_CHECK_GT(largestD0, 0.8f * kD0Max);
  BOOST_CHECK_GT(largestZ0, 0.8f * kZ0Max);

  // every track crosses every layer, so each owes two triplets
  BOOST_CHECK_EQUAL(spacePoints.size(), tracks.size() * detector.layers.size());
}

// The graph holds every edge and every edge connection the tracks owe it, out
// of the grid triplets alone, for tracks spread over the whole displaced region
// and for a tight bundle of them.
BOOST_AUTO_TEST_CASE(GraphFindsEveryEdgeAndConnection) {
  const ToyDetector detector = stripBarrelDetector();
  for (const bool dense : {false, true}) {
    const std::vector<Track> tracks =
        dense ? makeDenseDisplacedTracks() : makeDisplacedTracks();
    const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
    const SeederSetup setup = makeSeeder(detector);
    const GraphRun run = buildGraph(setup, spacePoints);
    const Completeness result = checkCompleteness(run, spacePoints, tracks);

    BOOST_TEST_MESSAGE("dense " << dense << ": " << run.stats.triplets
                                << " triplets, " << run.nEdges << " edges, "
                                << run.nConnections << " connections\n"
                                << result.report);
    BOOST_CHECK_EQUAL(result.foundEdges, result.expectedEdges);
    BOOST_CHECK_EQUAL(result.foundLinks, result.expectedLinks);
    BOOST_CHECK_EQUAL(run.stats.tripletsOutsideTable, 0u);
  }
}

BOOST_AUTO_TEST_CASE(SeedsFromDisplacedTracks) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeedTally tally = runSeeding(makeSeeder(detector), spacePoints, tracks);

  BOOST_TEST_MESSAGE(tally.report);

  // the tracks are far apart in phi, so clone removal should resolve the
  // branching to exactly one seed per track, holding every hit it left
  BOOST_CHECK_EQUAL(tally.impure, 0u);
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    BOOST_CHECK_EQUAL(tally.seeds[track], 1u);
    BOOST_CHECK_EQUAL(tally.longest[track], tally.hits[track]);
  }
}

// A selector given the geometry's bin links steps the filter in their field:
// links at the field of its own configuration give the same seeds and fits,
// links at half of it fits of twice the q/pT.
BOOST_AUTO_TEST_CASE(LinkGeometryGivesTheFilterItsField) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
  const SeederSetup setup = makeSeeder(detector);
  const Experimental::TripletGbtsNodes nodes = makeNodes(setup, spacePoints);

  using Fits = std::vector<std::optional<Experimental::GbtsSeedFit>>;
  const auto run = [&](const Experimental::TripletGbtsSeedSelector& selector) {
    SeedContainer seeds;
    seeds.assignSpacePointContainer(spacePoints);
    Fits fits;
    selector.createSeeds(nodes,
                         setup.graph->buildTheGraph(nodes, setup.bFieldInZ),
                         setup.filter, seeds, &fits);
    std::vector<std::vector<std::uint32_t>> hits;
    for (const auto& seed : seeds) {
      const auto indices = seed.spacePointIndices();
      hits.emplace_back(indices.begin(), indices.end());
    }
    return std::pair{hits, fits};
  };
  const auto fillLinks = [&](const double bz) {
    const ConstantBField field(Vector3(0., 0., bz));
    setup.geometry->fillLinkFieldAndMaterial(
        &field, MagneticFieldContext{}, nullptr,
        GeometryContext::dangerouslyDefaultConstruct());
  };

  const auto [hits, fits] = run(setup.selector);
  BOOST_REQUIRE_EQUAL(hits.size(), tracks.size());

  Experimental::TripletGbtsSeedSelector::Config config =
      setup.selector.config();
  config.linkGeometry = setup.geometry;
  const Experimental::TripletGbtsSeedSelector withLinks(
      config, getDefaultLogger("TripletGbtsTest", Logging::Level::WARNING));

  fillLinks(config.magneticField[0]);
  const auto [sameHits, sameFits] = run(withLinks);
  BOOST_CHECK(sameHits == hits);
  BOOST_REQUIRE_EQUAL(sameFits.size(), fits.size());
  for (std::size_t i = 0; i < fits.size(); ++i) {
    BOOST_REQUIRE(fits[i].has_value() && sameFits[i].has_value());
    BOOST_CHECK_EQUAL(sameFits[i]->qOverPt, fits[i]->qOverPt);
    BOOST_CHECK_EQUAL(sameFits[i]->position, fits[i]->position);
  }

  fillLinks(0.5 * config.magneticField[0]);
  const auto [halfHits, halfFits] = run(withLinks);
  BOOST_CHECK(halfHits == hits);
  BOOST_REQUIRE_EQUAL(halfFits.size(), fits.size());
  for (std::size_t i = 0; i < fits.size(); ++i) {
    BOOST_REQUIRE(halfFits[i].has_value());
    BOOST_CHECK_CLOSE(halfFits[i]->qOverPt, 2 * fits[i]->qOverPt, 1.);
  }
}

// The same among a tight bundle of tracks, whose triplets the search mixes:
// every track still has to come back whole, which is the filter and clone
// removal resolving the branching. The pairwise clone removal compares a
// candidate with one kept seed at a time, so a seed mixing tracks can stay
// when it takes one hit from each, but never two hits of one track, which
// would make it a clone of that track's seed.
BOOST_AUTO_TEST_CASE(SeedsFromDenseDisplacedTracks) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDenseDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const SeedTally tally = runSeeding(
      makeSeeder(detector, {},
                 [](Experimental::TripletGbtsSeedSelector::Config& sel) {
                   sel.maxTripletsPerMiddleNode = 2;
                   sel.dropTripletsSharingLonger = true;
                 }),
      spacePoints, tracks);

  BOOST_TEST_MESSAGE(tally.report);

  BOOST_CHECK_LE(tally.impureMostFromOneTrack, 1u);
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    BOOST_CHECK_GE(tally.seeds[track], 1u);
    BOOST_CHECK_EQUAL(tally.longest[track], tally.hits[track]);
  }
}

// Dropping the triplets that share a hit with a longer kept seed removes seeds
// and still leaves every track whole.
BOOST_AUTO_TEST_CASE(DropTripletsSharingLongerKeepsEveryTrackWhole) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDenseDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  const auto pairwise = [&](const bool dropSharingLonger) {
    return runSeeding(
        makeSeeder(detector, {},
                   [dropSharingLonger](
                       Experimental::TripletGbtsSeedSelector::Config& sel) {
                     sel.dropTripletsSharingLonger = dropSharingLonger;
                   }),
        spacePoints, tracks);
  };
  const SeedTally alone = pairwise(false);
  const SeedTally dropping = pairwise(true);

  BOOST_TEST_MESSAGE("pairwise alone: " << alone.report);
  BOOST_TEST_MESSAGE("dropping triplets sharing longer: " << dropping.report);

  BOOST_CHECK_LE(dropping.seedHits.size(), alone.seedHits.size());
  BOOST_CHECK_LE(dropping.impure, alone.impure);
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    BOOST_CHECK_GE(dropping.seeds[track], 1u);
    BOOST_CHECK_EQUAL(dropping.longest[track], dropping.hits[track]);
  }
}

// Capping the three space point candidates per middle node leaves at most that
// many triplets on each middle space point, and still every track whole.
BOOST_AUTO_TEST_CASE(TripletCapPerMiddleNodeKeepsEveryTrackWhole) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDenseDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);

  for (const std::uint32_t cap : {1u, 2u}) {
    const SeedTally tally = runSeeding(
        makeSeeder(detector, {},
                   [cap](Experimental::TripletGbtsSeedSelector::Config& sel) {
                     sel.maxTripletsPerMiddleNode = cap;
                   }),
        spacePoints, tracks);

    BOOST_TEST_MESSAGE("cap " << cap << ": " << tally.report);

    std::map<std::uint32_t, std::uint32_t> perMiddle;
    for (const std::vector<std::uint32_t>& seed : tally.seedHits) {
      if (seed.size() == 3) {
        ++perMiddle[seed[1]];
      }
    }
    for (const auto& [middle, n] : perMiddle) {
      BOOST_CHECK_LE(n, cap);
    }
    for (std::size_t track = 0; track < tracks.size(); ++track) {
      BOOST_CHECK_GE(tally.seeds[track], 1u);
      BOOST_CHECK_EQUAL(tally.longest[track], tally.hits[track]);
    }
  }
}

// With stripLayersFromTable the layer connection table decides which layers
// the graph links: every edge then joins a pair of layers the table connects,
// and taking a connection out of the table takes its edges out of the graph.
BOOST_AUTO_TEST_CASE(StripLayersFromTableKeepToTheTable) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");

  // the dense layer index of each table connection, outer layer first
  std::set<std::pair<std::uint32_t, std::uint32_t>> table;
  for (std::size_t i = 0; i + 1 < detector.layers.size(); ++i) {
    table.emplace(static_cast<std::uint32_t>(i + 1),
                  static_cast<std::uint32_t>(i));
  }
  const auto layerPairs = [&](const GraphRun& run) {
    std::set<std::pair<std::uint32_t, std::uint32_t>> pairs;
    for (const auto& edge : run.edges) {
      pairs.emplace(
          spacePoints.at(run.spacePointOfNode[edge.n2]).extra(layerColumn),
          spacePoints.at(run.spacePointOfNode[edge.n1]).extra(layerColumn));
    }
    return pairs;
  };
  const auto withTable = [](Experimental::TripletGbtsGraphBuilder::Config& c) {
    c.stripLayersFromTable = true;
  };

  // the full table: every edge on a connection, every track still whole
  const SeederSetup full = makeSeeder(detector, withTable);
  const GraphRun fullRun = buildGraph(full, spacePoints);
  BOOST_TEST_MESSAGE("full table: " << fullRun.stats.triplets << " triplets, "
                                    << fullRun.stats.tripletsOutsideTable
                                    << " outside it");
  for (const auto& pair : layerPairs(fullRun)) {
    BOOST_CHECK(table.contains(pair));
  }
  const Completeness complete = checkCompleteness(fullRun, spacePoints, tracks);
  BOOST_CHECK_EQUAL(complete.foundLinks, complete.expectedLinks);

  // the middle connection taken out: none of its edges left
  const SeederSetup cut = makeSeeder(
      detector, withTable, {},
      [](std::vector<Experimental::GbtsBinConnection>& connections) {
        std::erase_if(connections,
                      [](const Experimental::GbtsBinConnection& c) {
                        return c.src.layer == 82000 && c.dst.layer == 81000;
                      });
      });
  const GraphRun cutRun = buildGraph(cut, spacePoints);
  BOOST_CHECK_EQUAL(cutRun.stats.triplets, fullRun.stats.triplets);
  BOOST_CHECK_GT(cutRun.stats.tripletsOutsideTable,
                 fullRun.stats.tripletsOutsideTable);
  BOOST_CHECK(!layerPairs(cutRun).contains({2u, 1u}));
}

// With stripSearchFromTable the grid search itself combines only the layers
// the table connects: no triplet is left for stripLayersFromTable to drop,
// every edge joins a connected pair, the tracks stay whole, and a connection
// taken out of the table is never searched.
BOOST_AUTO_TEST_CASE(StripSearchFromTableSearchesOnlyTheTable) {
  const ToyDetector detector = stripBarrelDetector();
  const std::vector<Track> tracks = makeDisplacedTracks();
  const SpacePointContainer spacePoints = makeSpacePoints(detector, tracks);
  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");

  // the dense layer index of each table connection, outer layer first
  std::set<std::pair<std::uint32_t, std::uint32_t>> table;
  for (std::size_t i = 0; i + 1 < detector.layers.size(); ++i) {
    table.emplace(static_cast<std::uint32_t>(i + 1),
                  static_cast<std::uint32_t>(i));
  }
  const auto layerPairs = [&](const GraphRun& run) {
    std::set<std::pair<std::uint32_t, std::uint32_t>> pairs;
    for (const auto& edge : run.edges) {
      pairs.emplace(
          spacePoints.at(run.spacePointOfNode[edge.n2]).extra(layerColumn),
          spacePoints.at(run.spacePointOfNode[edge.n1]).extra(layerColumn));
    }
    return pairs;
  };
  const auto withTable = [](Experimental::TripletGbtsGraphBuilder::Config& c) {
    c.stripLayersFromTable = true;
  };
  const auto withSearch = [](Experimental::TripletGbtsGraphBuilder::Config& c) {
    c.stripLayersFromTable = true;
    c.stripSearchFromTable = true;
  };

  const GraphRun filteredRun =
      buildGraph(makeSeeder(detector, withTable), spacePoints);
  const SeederSetup search = makeSeeder(detector, withSearch);
  const GraphRun searchRun = buildGraph(search, spacePoints);
  BOOST_TEST_MESSAGE("filtered: " << filteredRun.stats.triplets << " triplets, "
                                  << filteredRun.stats.tripletsOutsideTable
                                  << " outside the table; searched: "
                                  << searchRun.stats.triplets << " triplets");
  BOOST_CHECK_EQUAL(searchRun.stats.tripletsOutsideTable, 0u);
  BOOST_CHECK_LE(searchRun.stats.triplets, filteredRun.stats.triplets);
  for (const auto& pair : layerPairs(searchRun)) {
    BOOST_CHECK(table.contains(pair));
  }
  const Completeness complete =
      checkCompleteness(searchRun, spacePoints, tracks);
  BOOST_CHECK_EQUAL(complete.foundLinks, complete.expectedLinks);
  BOOST_TEST_MESSAGE(complete.report);

  const SeedTally tally = runSeeding(search, spacePoints, tracks);
  BOOST_TEST_MESSAGE(tally.report);
  BOOST_CHECK_EQUAL(tally.impure, 0u);
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    BOOST_CHECK_GE(tally.seeds[track], 1u);
    BOOST_CHECK_EQUAL(tally.longest[track], tally.hits[track]);
  }

  // the middle connection taken out: no triplet uses it, so fewer are made
  const SeederSetup cut = makeSeeder(
      detector, withSearch, {},
      [](std::vector<Experimental::GbtsBinConnection>& connections) {
        std::erase_if(connections,
                      [](const Experimental::GbtsBinConnection& c) {
                        return c.src.layer == 82000 && c.dst.layer == 81000;
                      });
      });
  const GraphRun cutRun = buildGraph(cut, spacePoints);
  BOOST_CHECK_EQUAL(cutRun.stats.tripletsOutsideTable, 0u);
  BOOST_CHECK_LT(cutRun.stats.triplets, searchRun.stats.triplets);
  BOOST_CHECK(!layerPairs(cutRun).contains({2u, 1u}));
}

// With the pixels searched inwards and the strips picked up outwards, chains of
// strips alone are searched inwards on their own and do not step into an edge
// ending on a pixel: a strip chain ends at its innermost strip edge even with
// a pixel further in, which on its own makes no pixel path.
BOOST_AUTO_TEST_CASE(HybridSearchStripChainsEndAtTheirInnermostStrip) {
  const ToyDetector detector = pixelStripBarrelDetector();
  constexpr std::size_t kFirstStripLayer = 3;
  std::vector<Track> tracks;
  for (std::size_t i = 0; i < 8; ++i) {
    tracks.push_back(promptTrack(-3.f + 0.75f * static_cast<float>(i),
                                 -0.35f + 0.1f * static_cast<float>(i)));
  }
  // the outermost pixel hit and the four strips
  const std::vector<std::pair<std::size_t, std::size_t>> layers(
      tracks.size(), {kFirstStripLayer - 1, detector.layers.size()});

  for (const float walk : {0.f, 8.f}) {
    const SpacePointContainer spacePoints =
        makeSpacePoints(detector, tracks, walk);
    const SeederSetup setup = makeSeeder(detector, {}, {}, {}, true);
    BOOST_TEST_CONTEXT("walk " << walk) {
      BOOST_CHECK(
          seedSizesPerTrack(setup, spacePoints, tracks.size(), layers) ==
          std::vector<std::size_t>(tracks.size(), 4u));
    }
  }
}

/// Per track, the space points of its seed and the radius of the seed's fit,
/// from a hand-made graph of `pixelStripBarrelDetector` whose chains take
/// `layers`.
std::vector<std::pair<std::vector<std::uint32_t>, float>> hybridSeedsPerTrack(
    const ToyDetector& detector, const SpacePointContainer& spacePoints,
    const std::size_t nTracks,
    const std::vector<std::pair<std::size_t, std::size_t>>& layers,
    const std::function<void(Experimental::TripletGbtsSeedSelector::Config&)>&
        configure) {
  const SeederSetup setup = makeSeeder(detector, {}, configure, {}, true);
  const Experimental::TripletGbtsNodes nodes = makeNodes(setup, spacePoints);
  SeedContainer seeds;
  seeds.assignSpacePointContainer(spacePoints);
  std::vector<std::optional<Experimental::GbtsSeedFit>> fits;
  setup.selector.createSeeds(nodes,
                             chainGraph(nodes, spacePoints, nTracks, layers),
                             setup.filter, seeds, &fits);
  BOOST_REQUIRE_EQUAL(fits.size(), seeds.size());
  const auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  std::vector<std::pair<std::vector<std::uint32_t>, float>> result(nTracks);
  std::size_t i = 0;
  for (const auto& seed : seeds) {
    const auto indices = seed.spacePointIndices();
    const std::uint32_t track = spacePoints.at(indices[0]).extra(trackColumn);
    BOOST_REQUIRE(fits[i].has_value());
    result.at(track) = {{indices.begin(), indices.end()},
                        static_cast<float>(fits[i]->position.head<2>().norm())};
    ++i;
  }
  return result;
}

/// Moves the space points of a track on some layers across the track.
/// @return The moved space points, by layer
std::vector<std::uint32_t> moveOffTrack(
    SpacePointContainer& spacePoints, const std::uint32_t track,
    const std::vector<Experimental::GbtsLayerIndex>& layers,
    const float distance) {
  auto trackColumn = spacePoints.column<std::uint32_t>("trackId");
  auto layerColumn =
      spacePoints.column<Experimental::GbtsLayerIndex>("gbtsLayerIndex");
  std::vector<std::uint32_t> moved(layers.size());
  for (auto sp : spacePoints) {
    const auto at = std::ranges::find(layers, sp.extra(layerColumn));
    if (sp.extra(trackColumn) == track && at != layers.end()) {
      const float phi = sp.phi();
      sp.x() -= distance * std::sin(phi);
      sp.y() += distance * std::cos(phi);
      sp.r() = std::hypot(sp.x(), sp.y());
      sp.phi() = std::atan2(sp.y(), sp.x());
      moved[at - layers.begin()] = sp.index();
    }
  }
  return moved;
}

// Two pixels and four strips per track, the pixels searched inwards first: the
// head pixel pair starts the fit, so its inner pixel is never checked against
// the rest of the path, and a pixel 1.5 mm off the track stays on the
// seed. maxInnermostChi2 checks it against a fit of the others and drops
// it, the seed's fit then at the next pixel; the other tracks keep theirs.
BOOST_AUTO_TEST_CASE(HybridSeedsDropAnInnermostSpacePointOffTheTrack) {
  const ToyDetector detector = pixelStripBarrelDetector();
  const std::vector<Track> tracks = {
      promptTrack(0.5f, 0.3f), promptTrack(1.5f, 0.1f),
      promptTrack(2.5f, -0.2f), promptTrack(-1.f, 0.4f)};
  // the two outer pixels and the four strips
  const std::vector<std::pair<std::size_t, std::size_t>> layers(tracks.size(),
                                                                {1, 7});

  SpacePointContainer spacePoints = makeSpacePoints(detector, tracks, 3.f);
  const std::uint32_t moved = moveOffTrack(spacePoints, 0, {1}, 1.5f)[0];

  const auto seedsPerTrack = [&](const float maxInnermostChi2) {
    return hybridSeedsPerTrack(
        detector, spacePoints, tracks.size(), layers,
        [&](Experimental::TripletGbtsSeedSelector::Config& selector) {
          selector.maxInnermostChi2 = maxInnermostChi2;
        });
  };

  const auto kept = seedsPerTrack(0.f);
  const auto trimmed = seedsPerTrack(9.f);
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    BOOST_TEST_CONTEXT("track " << track) {
      BOOST_CHECK_EQUAL(kept[track].first.size(), 6u);
      BOOST_CHECK_CLOSE(kept[track].second, 80.f, 1.);
      if (track == 0) {
        BOOST_CHECK_EQUAL(kept[track].first.front(), moved);
        BOOST_CHECK(std::vector<std::uint32_t>(kept[track].first.begin() + 1,
                                               kept[track].first.end()) ==
                    trimmed[track].first);
        BOOST_CHECK_CLOSE(trimmed[track].second, 120.f, 1.);
      } else {
        BOOST_CHECK(trimmed[track].first == kept[track].first);
        BOOST_CHECK_EQUAL(trimmed[track].second, kept[track].second);
      }
    }
  }
}

// Three pixels and four strips per track, the inner two pixels of one track
// 1 mm off it on the same side, which the search still takes (pixels off on
// either side lose the strips, found outwards from the pixels' fit):
// maxInnermostChi2 drops the innermost one, and
// maxSecondInnermostChi2 the second as well, the seed's fit then at the
// third pixel. Refitted and recalibrated, the seeds on their tracks keep all
// their space points, with their fits at the innermost one. The two dropped
// pixels still make a triplet with the third, which shares only that one
// with the seed; dropTripletsSharingLonger takes it out, as in the large
// radius configuration.
BOOST_AUTO_TEST_CASE(HybridSeedsDropTwoInnermostSpacePointsOffTheTrack) {
  const ToyDetector detector = pixelStripBarrelDetector();
  const std::vector<Track> tracks = {
      promptTrack(0.5f, 0.3f), promptTrack(1.5f, 0.1f),
      promptTrack(2.5f, -0.2f), promptTrack(-1.f, 0.4f)};
  const std::vector<std::pair<std::size_t, std::size_t>> layers(tracks.size(),
                                                                {0, 7});

  SpacePointContainer spacePoints = makeSpacePoints(detector, tracks, 3.f);
  const std::vector<std::uint32_t> moved =
      moveOffTrack(spacePoints, 0, {0, 1}, 1.f);

  const auto seedsPerTrack = [&](const float maxSecondInnermostChi2) {
    return hybridSeedsPerTrack(
        detector, spacePoints, tracks.size(), layers,
        [&](Experimental::TripletGbtsSeedSelector::Config& selector) {
          selector.refitSeeds = true;
          selector.recalibrateStrips = true;
          selector.maxInnermostChi2 = 9.f;
          selector.maxSecondInnermostChi2 = maxSecondInnermostChi2;
          selector.dropTripletsSharingLonger = true;
        });
  };

  const auto once = seedsPerTrack(0.f);
  const auto twice = seedsPerTrack(9.f);
  for (std::size_t track = 0; track < tracks.size(); ++track) {
    BOOST_TEST_CONTEXT("track " << track) {
      if (track == 0) {
        BOOST_REQUIRE_EQUAL(once[track].first.size(), 6u);
        BOOST_CHECK_EQUAL(once[track].first.front(), moved[1]);
        BOOST_CHECK_CLOSE(once[track].second, 80.f, 1.);
        BOOST_REQUIRE_EQUAL(twice[track].first.size(), 5u);
        BOOST_CHECK(std::vector<std::uint32_t>(once[track].first.begin() + 1,
                                               once[track].first.end()) ==
                    twice[track].first);
        BOOST_CHECK_CLOSE(twice[track].second, 120.f, 1.);
      } else {
        BOOST_CHECK_EQUAL(once[track].first.size(), 7u);
        BOOST_CHECK_CLOSE(once[track].second, 40.f, 1.);
        BOOST_CHECK(twice[track].first == once[track].first);
        BOOST_CHECK_EQUAL(twice[track].second, once[track].second);
      }
    }
  }
}

// A mixed path with fewer than mixedFewPixels pixels needs mixedMinStrips
// strips; short of them, the pixels make the seed on their own.
BOOST_AUTO_TEST_CASE(HybridSearchMixedPathsNeedTheirStrips) {
  const ToyDetector detector = pixelStripBarrelDetector();
  // three pixels each, then one, two and four strips
  const std::vector<Track> tracks = {promptTrack(0.5f, 0.65f),
                                     promptTrack(1.5f, 0.5f),
                                     promptTrack(2.5f, 0.3f)};
  const std::vector<std::pair<std::size_t, std::size_t>> layers = {
      {0, 4}, {0, 5}, {0, 7}};
  const SpacePointContainer spacePoints =
      makeSpacePoints(detector, tracks, 3.f);

  const auto seedSizes = [&](const std::uint32_t mixedMinStrips,
                             const std::uint32_t mixedFewPixels) {
    const SeederSetup setup = makeSeeder(
        detector, {},
        [&](Experimental::TripletGbtsSeedSelector::Config& selector) {
          selector.mixedMinStrips = mixedMinStrips;
          selector.mixedFewPixels = mixedFewPixels;
        },
        {}, true);
    return seedSizesPerTrack(setup, spacePoints, tracks.size(), layers);
  };

  using Sizes = std::vector<std::size_t>;
  BOOST_CHECK(seedSizes(0, 4) == (Sizes{4, 5, 7}));
  BOOST_CHECK(seedSizes(2, 4) == (Sizes{3, 5, 7}));
  BOOST_CHECK(seedSizes(3, 4) == (Sizes{3, 3, 7}));
  // three pixels are not few once mixedFewPixels is three
  BOOST_CHECK(seedSizes(3, 3) == (Sizes{4, 5, 7}));
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace Acts::Test
