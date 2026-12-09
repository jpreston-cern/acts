// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/TripletGbtsSeedSelector.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Acts::Experimental {

namespace {

/// |d0| and |z0| of the helix through three nodes, inside out: the circle
/// through all three in the transverse plane, and the straight line through
/// them in z against the transverse path length from the point of closest
/// approach to the beamline.
std::array<float, 2> tripletImpact(
    const detail::GbtsNodeView& nodeView,
    const std::array<SpacePointIndex, 3>& nodes) {
  std::array<std::array<float, 3>, 3> p{};
  for (std::size_t k = 0; k < 3; ++k) {
    const detail::GbtsNodeProxy node = nodeView[nodes[k]];
    p[k] = {node.x(), node.y(), node.z()};
  }

  // twice the signed area of the triangle in the transverse plane
  const float area2 =
      2.f * (p[0][0] * (p[1][1] - p[2][1]) + p[1][0] * (p[2][1] - p[0][1]) +
             p[2][0] * (p[0][1] - p[1][1]));
  const float l01 = std::hypot(p[1][0] - p[0][0], p[1][1] - p[0][1]);
  const float l12 = std::hypot(p[2][0] - p[1][0], p[2][1] - p[1][1]);

  float d0 = 0.f;
  std::array<float, 3> s{};
  if (std::abs(area2) <= 1e-6f * l01 * l12) {
    // a straight line, through the outer two ends
    const float dx = p[2][0] - p[0][0];
    const float dy = p[2][1] - p[0][1];
    const float length = std::hypot(dx, dy);
    if (length == 0.f) {
      return {std::numeric_limits<float>::max(),
              std::numeric_limits<float>::max()};
    }
    const float ux = dx / length;
    const float uy = dy / length;
    d0 = std::abs(p[0][0] * uy - p[0][1] * ux);
    for (std::size_t k = 0; k < 3; ++k) {
      s[k] = p[k][0] * ux + p[k][1] * uy;
    }
  } else {
    std::array<float, 3> r2{};
    for (std::size_t k = 0; k < 3; ++k) {
      r2[k] = p[k][0] * p[k][0] + p[k][1] * p[k][1];
    }
    const float cx =
        (r2[0] * (p[1][1] - p[2][1]) + r2[1] * (p[2][1] - p[0][1]) +
         r2[2] * (p[0][1] - p[1][1])) /
        area2;
    const float cy =
        (r2[0] * (p[2][0] - p[1][0]) + r2[1] * (p[0][0] - p[2][0]) +
         r2[2] * (p[1][0] - p[0][0])) /
        area2;
    const float radius = std::hypot(p[0][0] - cx, p[0][1] - cy);
    d0 = std::abs(std::hypot(cx, cy) - radius);
    // the point of closest approach lies on the line from the centre through
    // the beamline
    const float phi0 = std::atan2(-cy, -cx);
    for (std::size_t k = 0; k < 3; ++k) {
      float dphi = std::atan2(p[k][1] - cy, p[k][0] - cx) - phi0;
      if (dphi > std::numbers::pi_v<float>) {
        dphi -= 2 * std::numbers::pi_v<float>;
      } else if (dphi < -std::numbers::pi_v<float>) {
        dphi += 2 * std::numbers::pi_v<float>;
      }
      s[k] = radius * std::abs(dphi);
    }
  }

  const float sMean = (s[0] + s[1] + s[2]) / 3.f;
  const float zMean = (p[0][2] + p[1][2] + p[2][2]) / 3.f;
  float sxx = 0.f;
  float sxz = 0.f;
  for (std::size_t k = 0; k < 3; ++k) {
    sxx += (s[k] - sMean) * (s[k] - sMean);
    sxz += (s[k] - sMean) * (p[k][2] - zMean);
  }
  const float tau = sxx > 0.f ? sxz / sxx : 0.f;
  return {d0, std::abs(zMean - tau * sMean)};
}

}  // namespace

TripletGbtsSeedSelector::TripletGbtsSeedSelector(
    const Config& config, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_link{.magneticField = config.magneticField, .radLen = config.radLen},
      m_logger(std::move(logger)) {
  // the bin link of every (inner bin, outer bin) pair of the link geometry
  if (m_cfg.linkGeometry != nullptr) {
    for (const GbtsBinGroup& group : m_cfg.linkGeometry->binGroups()) {
      for (const GbtsBinLink& link : group.links) {
        m_binLinks.emplace(
            (static_cast<std::uint64_t>(group.bin) << 32) | link.bin, &link);
      }
    }
  }
  if (!m_cfg.tripletQualityLeverEdges.empty() &&
      (m_cfg.minTripletQualityPerLever.size() + 1 !=
           m_cfg.tripletQualityLeverEdges.size() ||
       !std::ranges::is_sorted(m_cfg.tripletQualityLeverEdges))) {
    throw std::invalid_argument(
        "TripletGbtsSeedSelector: tripletQualityLeverEdges must be sorted and "
        "have one more entry than minTripletQualityPerLever");
  }
}

void TripletGbtsSeedSelector::createSeeds(
    const TripletGbtsNodes& nodes, const detail::TripletGbtsGraph& graph,
    const GbtsTrackingFilter& filter, SeedContainer& outputSeeds,
    std::vector<std::optional<GbtsSeedFit>>* outputFits) const {
  const detail::GbtsNodeView nodeView = nodes.nodeView();
  const std::uint32_t nNodes = nodes.size();

  if (graph.edgeStorage.empty() || graph.neighbours.empty()) {
    ACTS_WARNING("Missing edges or edge connections");
  }

  SeedCandidates candidates = makeSeedCandidates(
      nodeView, graph, filter, findPaths(nodeView, graph, filter),
      outputFits != nullptr);

  // read off the candidates' paths now, applied after the clone removal
  const std::vector<bool> below =
      belowTripletQuality(nodeView, graph, candidates);

  if (m_cfg.maxTripletsPerMiddleNode > 0) {
    capTripletsPerMiddleNode(nodeView, nNodes, candidates);
  }

  if (m_cfg.pairwiseCloneRemoval) {
    markClonesPairwise(nNodes, candidates);
  } else {
    removeClones(candidates, nNodes);
  }

  // after the clone removal, in which such a seed still takes part; a split
  // seed is written as its halves regardless
  std::uint32_t nBelowTripletQuality = 0;
  if (!below.empty()) {
    for (const auto& [quality, index] : candidates.ranking) {
      SeedCandidate& seed = candidates.candidates[index];
      if (!seed.rejected && below[index] && !seed.forSeedSplitting) {
        seed.rejected = true;
        ++nBelowTripletQuality;
      }
    }
  }
  ACTS_DEBUG(nBelowTripletQuality << " seeds below the triplet quality cut");

  const std::size_t nBefore = outputSeeds.size();
  writeSeeds(candidates, nodes.spacePointIndices(), outputSeeds, outputFits);
  ACTS_DEBUG("Triplet GBTS created " << outputSeeds.size() - nBefore
                                     << " seeds");
}

std::vector<bool> TripletGbtsSeedSelector::belowTripletQuality(
    const detail::GbtsNodeView& nodeView, const detail::TripletGbtsGraph& graph,
    const SeedCandidates& candidates) const {
  const bool applyTripletQuality =
      !graph.linkQuality.empty() &&
      (m_cfg.minTripletQuality > std::numeric_limits<float>::lowest() ||
       !m_cfg.tripletQualityLeverEdges.empty() ||
       m_cfg.minMeanTripletQualityForward >
           std::numeric_limits<float>::lowest());
  if (!applyTripletQuality) {
    return {};
  }

  // the minimum quality of a seed of three space points, from its lever arm if
  // there is a table
  const auto minTripletQuality = [&](const std::vector<SpacePointIndex>& vN) {
    const std::vector<float>& edges = m_cfg.tripletQualityLeverEdges;
    if (edges.empty()) {
      return m_cfg.minTripletQuality;
    }
    const float lever = nodeView[vN.back()].r() - nodeView[vN.front()].r();
    const auto it = std::ranges::upper_bound(edges, lever);
    if (it == edges.begin() || it == edges.end()) {
      return std::numeric_limits<float>::lowest();
    }
    return m_cfg.minTripletQualityPerLever[static_cast<std::size_t>(
        it - edges.begin() - 1)];
  };

  std::vector<bool> below(candidates.candidates.size(), false);
  for (std::size_t c = 0; c < candidates.candidates.size(); ++c) {
    const SeedCandidate& seed = candidates.candidates[c];
    const std::vector<std::uint32_t>& edges = seed.edges;
    // the mean quality of the path's links that carry one, taken inner link
    // first
    float sum = 0.f;
    std::uint32_t n = 0;
    for (std::size_t i = edges.size() - 1; i >= 1; --i) {
      const std::uint32_t outer = edges[i - 1];
      const auto inners = graph.innerNeighbours(outer);
      const auto it = std::ranges::find(inners, edges[i]);
      const float q =
          graph.linkQuality[graph.neighbourOffsets[outer] +
                            static_cast<std::uint32_t>(it - inners.begin())];
      if (!std::isnan(q)) {
        sum += q;
        ++n;
      }
    }
    if (n > 0) {
      const float mean = sum / static_cast<float>(n);
      below[c] = seed.nodes.size() == 3
                     ? mean < minTripletQuality(seed.nodes)
                     : std::abs(std::asinh(seed.cotTheta)) >=
                               m_cfg.tripletQualityForwardMinAbsEta &&
                           mean < m_cfg.minMeanTripletQualityForward;
    }
  }
  return below;
}

void TripletGbtsSeedSelector::capTripletsPerMiddleNode(
    const detail::GbtsNodeView& nodeView, const std::uint32_t nNodes,
    SeedCandidates& candidates) const {
  std::vector<SeedCandidate>& vSeedCandidates = candidates.candidates;
  std::vector<std::pair<float, std::uint32_t>>& vArgSort = candidates.ranking;
  // the three space point candidates, by weight
  std::vector<std::pair<float, std::uint32_t>> triplets;
  for (const auto& [quality, index] : vArgSort) {
    const std::vector<SpacePointIndex>& nodes = vSeedCandidates[index].nodes;
    if (nodes.size() != 3) {
      continue;
    }
    const auto [d0, z0] =
        tripletImpact(nodeView, {nodes[0], nodes[1], nodes[2]});
    triplets.emplace_back(
        m_cfg.tripletD0Weight * d0 + m_cfg.tripletZ0Weight * z0, index);
  }
  std::ranges::sort(triplets);

  std::vector<std::uint32_t> perMiddleNode(nNodes, 0);
  for (const auto& [weight, index] : triplets) {
    std::uint32_t& n = perMiddleNode[vSeedCandidates[index].nodes[1]];
    if (n >= m_cfg.maxTripletsPerMiddleNode) {
      vSeedCandidates[index].rejected = true;
    } else {
      ++n;
    }
  }

  std::erase_if(vArgSort, [&vSeedCandidates](const auto& args) {
    return vSeedCandidates[args.second].rejected;
  });
}

void TripletGbtsSeedSelector::markClonesPairwise(
    const std::uint32_t nNodes, SeedCandidates& candidates) const {
  std::vector<SeedCandidate>& vSeedCandidates = candidates.candidates;
  const std::vector<std::pair<float, std::uint32_t>>& vArgSort =
      candidates.ranking;
  // the kept candidates holding each node, as lists threaded through
  // `nextOwner`
  constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();
  std::vector<std::uint32_t> firstOwner(nNodes, kNone);
  std::vector<std::uint32_t> nextOwner;
  std::vector<std::uint32_t> owner;

  // the kept candidates sharing a node with the current one, and how many
  std::vector<std::pair<std::uint32_t, std::uint32_t>> shared;

  for (const auto& args : vArgSort) {
    SeedCandidate& seed = vSeedCandidates[args.second];
    const auto nTotal = static_cast<std::uint32_t>(seed.nodes.size());

    shared.clear();
    std::uint32_t nTaken = 0;
    for (const SpacePointIndex node : seed.nodes) {
      for (std::uint32_t l = firstOwner[node]; l != kNone; l = nextOwner[l]) {
        const auto it = std::ranges::find(
            shared, owner[l], &std::pair<std::uint32_t, std::uint32_t>::first);
        if (it == shared.end()) {
          shared.emplace_back(owner[l], 1);
        } else {
          ++it->second;
        }
      }
      if (firstOwner[node] != kNone) {
        ++nTaken;
      }
    }

    std::uint32_t maxShared = 0;
    bool sharesWithLonger = false;
    for (const auto& [other, n] : shared) {
      maxShared = std::max(maxShared, n);
      sharesWithLonger =
          sharesWithLonger || vSeedCandidates[other].nodes.size() >= 4;
    }

    const bool isTriplet = nTotal == 3;
    if (maxShared > m_cfg.hitShareThreshold * nTotal ||
        (m_cfg.dropFullyTakenTriplets && isTriplet && nTaken == nTotal) ||
        (m_cfg.dropTripletsSharingLonger && isTriplet && sharesWithLonger)) {
      seed.rejected = true;
      continue;
    }

    for (const SpacePointIndex node : seed.nodes) {
      nextOwner.push_back(firstOwner[node]);
      owner.push_back(args.second);
      firstOwner[node] = static_cast<std::uint32_t>(owner.size() - 1);
    }
  }
}

std::vector<TripletGbtsSeedSelector::FittedPath>
TripletGbtsSeedSelector::findPaths(const detail::GbtsNodeView& nodeView,
                                   const detail::TripletGbtsGraph& graph,
                                   const GbtsTrackingFilter& filter) const {
  using edge_t = detail::TripletGbtsEdge;
  using State = detail::GbtsEdgeState;

  const GbtsTrackingFilter::Config& filterCfg = filter.config();

  const std::vector<edge_t>& edgeStorage = graph.edgeStorage;
  const auto nEdges = static_cast<std::uint32_t>(edgeStorage.size());
  const auto maxLength = static_cast<std::uint32_t>(m_cfg.maxChainLength);

  // Per edge, whether its inner (bit 0) and its outer (bit 1) node is a strip
  // node: looked up once here instead of on every pass below.
  constexpr std::uint8_t kInnerStrip = 1;
  constexpr std::uint8_t kOuterStrip = 2;
  constexpr std::uint8_t kStripStrip = kInnerStrip | kOuterStrip;
  std::vector<std::uint8_t> stripEnds(nEdges, 0);
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    const edge_t& edge = edgeStorage[e];
    stripEnds[e] = static_cast<std::uint8_t>(
        (nodeView.strip(edge.n1) != nullptr ? kInnerStrip : 0) |
        (nodeView.strip(edge.n2) != nullptr ? kOuterStrip : 0));
  }

  const ChainLevels levels = chainLevels(graph);
  const std::vector<std::uint32_t>& linkedEdges = levels.linkedEdges;
  const std::vector<std::uint32_t>& level = levels.level;
  const std::vector<std::uint32_t>& edgesToRoot = levels.edgesToRoot;

  // The same over chains of strips alone, which the strip-only search of
  // `pixelsInwardStripsOutward` follows: it does not step into an edge ending
  // on a pixel, so such an edge further in, of the particle or not, must not
  // keep a strip chain from ending at its innermost strip edge.
  std::vector<std::uint32_t> stripEdgesToRoot(
      m_cfg.pixelsInwardStripsOutward ? nEdges : 0, 0);
  if (!stripEdgesToRoot.empty()) {
    for (std::uint32_t e = nEdges; e-- > 0;) {
      if (level[e] > maxLength || stripEnds[e] != kStripStrip) {
        continue;
      }
      const std::uint32_t nextLevel = level[e] + 1;
      std::uint32_t length = 1;
      if (nextLevel <= maxLength) {
        for (const std::uint32_t inner : graph.innerNeighbours(e)) {
          if (level[inner] == nextLevel && stripEnds[inner] == kStripStrip) {
            length = std::max(length, stripEdgesToRoot[inner] + 1);
          }
        }
      }
      stripEdgesToRoot[e] = length;
    }
  }

  // A mixed path on few pixels with too few strips: see `mixedMinStrips`
  const auto tooFewStrips = [&](const std::uint32_t nPixels,
                                const std::uint32_t nStrips) {
    return m_cfg.mixedMinStrips > 0 && nPixels > 0 && nStrips > 0 &&
           nPixels < m_cfg.mixedFewPixels && nStrips < m_cfg.mixedMinStrips;
  };

  // the q/pT cut on a complete path
  const auto postFitQOverPtCut = [&](const State& state) {
    return m_cfg.postFitQOverPtFactor > 0 &&
           std::abs(state.transverse[2]) * m_cfg.postFitQOverPtFactor >
               filter.maxQOverPt();
  };

  // From every edge, search all paths inwards to a root, fitting on the way.
  // The complete path with the best score per space point is the candidate
  // of the edge.
  std::vector<FittedPath> candidates;
  std::uint32_t minLength = 0;
  std::vector<std::uint32_t> path;
  std::vector<std::uint32_t> bestPath;
  float bestQuality = 0;
  State bestState;
  // with `pixelsInwardStripsOutward`, the strip chains do not enter the pixels
  bool stripsOnlyInward = false;

  // the path from the head inwards, `path`, against `mixedMinStrips`
  const auto pathTooFewStrips = [&]() {
    if (m_cfg.mixedMinStrips == 0) {
      return false;
    }
    std::uint32_t nStrips = 0;
    for (const std::uint32_t e : path) {
      nStrips += (stripEnds[e] & kOuterStrip) != 0 ? 1 : 0;
    }
    nStrips += (stripEnds[path.back()] & kInnerStrip) != 0 ? 1 : 0;
    const auto nPixels = static_cast<std::uint32_t>(path.size()) + 1 - nStrips;
    return tooFewStrips(nPixels, nStrips);
  };

  const auto search = [&](const auto& self, const std::uint32_t e,
                          const State& state) -> void {
    path.push_back(e);
    // every step goes one level up, so the depth is bounded by `maxLength`
    assert(path.size() <= maxLength);

    // a strip-only chain ends at its innermost strip edge
    const std::vector<std::uint32_t>& toRoot =
        stripsOnlyInward ? stripEdgesToRoot : edgesToRoot;
    if (toRoot[e] == 1) {
      // a root completes the chain
      const float quality = -state.score / static_cast<float>(path.size() + 1);
      if (!postFitQOverPtCut(state) && path.size() >= minLength &&
          quality < bestQuality && !pathTooFewStrips()) {
        bestQuality = quality;
        bestState = state;
        bestPath = path;
      }
    } else {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] != level[e] + 1 ||
            path.size() + toRoot[inner] < minLength ||
            (stripsOnlyInward && (stripEnds[inner] & kInnerStrip) == 0)) {
          continue;
        }
        // A hit adds at most `addHit` to the score and at most
        // `edgesToRoot[inner]` hits are left, so no path through this edge can
        // beat the best one found if even the longest cannot. A shorter one
        // scores no better per point, as the best scores under `addHit` each.
        if (!bestPath.empty()) {
          const float maxScore =
              state.score +
              static_cast<float>(edgesToRoot[inner]) * filterCfg.addHit;
          const float bestScore =
              -bestQuality *
              static_cast<float>(path.size() + edgesToRoot[inner] + 1);
          if (maxScore <= bestScore) {
            continue;
          }
        }
        State innerState = state;
        if (filter.update(
                nodeView, edgeStorage[inner].n1, edgeStorage[inner].n2,
                linkFor(nodeView, edgeStorage[inner].n1, edgeStorage[inner].n2),
                innerState)) {
          self(self, inner, innerState);
        }
      }
    }

    path.pop_back();
  };

  // a head's state, from the head edge alone
  const auto startState = [&](const edge_t& head, State& state) {
    state.initialize(
        head.n1, head.n2, nodeView, filterCfg.initialVarianceTransverse,
        filterCfg.initialVarianceLongitudinal, filterCfg.calibrateStrips,
        filterCfg.maxStripLengthFraction);
    return filter.update(nodeView, head.n1, head.n2,
                         linkFor(nodeView, head.n1, head.n2), state);
  };

  if (m_cfg.pixelsInwardStripsOutward && !nodeView.stripIndex.empty()) {
    // The links from an edge to the edges further out that end on a strip,
    // the ones the strip pickup follows: the same links as the inward search,
    // the other way, with the inner neighbours inverted.
    std::vector<std::uint32_t> outOffset(nEdges + 1, 0);
    const auto isLink = [&](const std::uint32_t e, const std::uint32_t inner) {
      return level[inner] <= maxLength && level[inner] == level[e] + 1;
    };
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      if ((stripEnds[e] & kOuterStrip) == 0) {
        continue;
      }
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (isLink(e, inner)) {
          ++outOffset[inner + 1];
        }
      }
    }
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      outOffset[e + 1] += outOffset[e];
    }
    std::vector<std::uint32_t> outLinks(outOffset[nEdges]);
    std::vector<std::uint32_t> outFill(outOffset.begin(), outOffset.end() - 1);
    for (std::uint32_t e = 0; e < nEdges; ++e) {
      if ((stripEnds[e] & kOuterStrip) == 0) {
        continue;
      }
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (isLink(e, inner)) {
          outLinks[outFill[inner]++] = e;
        }
      }
    }

    // the best candidate per head edge so far
    constexpr auto kNoCandidate = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> candidateOfHead(nEdges, kNoCandidate);
    std::vector<float> qualityOfHead(nEdges, std::numeric_limits<float>::max());
    std::vector<FittedPath> headCandidates;
    // `edges` from the head inwards
    const auto store = [&](const std::uint32_t head, const State& state,
                           const float quality,
                           const std::vector<std::uint32_t>& edges) {
      qualityOfHead[head] = quality;
      if (candidateOfHead[head] == kNoCandidate) {
        candidateOfHead[head] =
            static_cast<std::uint32_t>(headCandidates.size());
        headCandidates.emplace_back(state, edges);
      } else {
        headCandidates[candidateOfHead[head]] = FittedPath{state, edges};
      }
    };

    // The strips picked up outwards from a pixel path, `pixelPath` from its
    // head inwards: each strip edge reached ends a candidate path of its own.
    std::vector<std::uint32_t> pixelPath;
    std::vector<std::uint32_t> stripPath;
    std::vector<std::uint32_t> fullPath;
    const auto extend = [&](const auto& self, const std::uint32_t e,
                            const State& state) -> void {
      stripPath.push_back(e);
      const auto total =
          static_cast<std::uint32_t>(pixelPath.size() + stripPath.size());
      const auto nPixels = static_cast<std::uint32_t>(pixelPath.size()) + 1;
      const auto nStrips = static_cast<std::uint32_t>(stripPath.size());
      const bool tooFew = tooFewStrips(nPixels, nStrips);
      const float quality = -state.score / static_cast<float>(total + 1);
      if (!tooFew && !postFitQOverPtCut(state) &&
          total >= minPathLength(edgeStorage[e]) &&
          quality < qualityOfHead[e]) {
        fullPath.assign(stripPath.rbegin(), stripPath.rend());
        fullPath.insert(fullPath.end(), pixelPath.begin(), pixelPath.end());
        store(e, state, quality, fullPath);
      }
      // at most `level[e] - 1` strips are still to come, one per edge
      if (!tooFew || nStrips + level[e] - 1 >= m_cfg.mixedMinStrips) {
        for (std::uint32_t k = outOffset[e]; k < outOffset[e + 1]; ++k) {
          const std::uint32_t outer = outLinks[k];
          State outerState = state;
          // from the strip this state is at, the inner node of `outer`
          if (filter.update(
                  nodeView, edgeStorage[outer].n2, edgeStorage[e].n2,
                  linkFor(nodeView, edgeStorage[e].n2, edgeStorage[outer].n2),
                  outerState)) {
            self(self, outer, outerState);
          }
        }
      }
      stripPath.pop_back();
    };

    // Each pixel head's best path, kept as a seed if long enough, then
    // extended with strips from the head's outer node.
    for (std::uint32_t head = 0; head < nEdges; ++head) {
      const edge_t& headEdge = edgeStorage[head];
      if ((stripEnds[head] & kOuterStrip) != 0 || edgesToRoot[head] == 0) {
        continue;
      }
      // A head with no strip to extend to only needs a path long enough to be
      // a seed of its own; one that can extend needs any path.
      const bool canExtend = outOffset[head] != outOffset[head + 1];
      minLength = canExtend ? 1 : minPathLength(headEdge);
      if (edgesToRoot[head] < minLength) {
        continue;
      }
      State state;
      if (!startState(headEdge, state)) {
        continue;
      }
      bestQuality = std::numeric_limits<float>::max();
      bestPath.clear();
      search(search, head, state);
      if (bestPath.empty()) {
        continue;
      }
      if (bestPath.size() >= minPathLength(headEdge)) {
        store(head, bestState, bestQuality, bestPath);
      }
      // too few pixels for a path that cannot reach enough strips
      const auto nChainPixels = static_cast<std::uint32_t>(bestPath.size()) + 1;
      if (m_cfg.mixedMinStrips > 0 && nChainPixels < m_cfg.mixedFewPixels &&
          level[head] - 1 < m_cfg.mixedMinStrips) {
        continue;
      }
      pixelPath = bestPath;
      for (std::uint32_t k = outOffset[head]; k < outOffset[head + 1]; ++k) {
        const std::uint32_t outer = outLinks[k];
        State outerState = bestState;
        // the state is at the path's innermost pixel, not at the head's
        // outer node: the first strip is reached from there
        if (filter.update(nodeView, edgeStorage[outer].n2,
                          edgeStorage[bestPath.back()].n1,
                          linkFor(nodeView, edgeStorage[bestPath.back()].n1,
                                  edgeStorage[outer].n2),
                          outerState)) {
          extend(extend, outer, outerState);
        }
      }
    }

    // Chains of strips alone, inwards as usual.
    stripsOnlyInward = true;
    for (std::uint32_t head = 0; head < nEdges; ++head) {
      const edge_t& headEdge = edgeStorage[head];
      if (stripEnds[head] != kStripStrip) {
        continue;
      }
      minLength = minPathLength(headEdge);
      if (stripEdgesToRoot[head] == 0 || stripEdgesToRoot[head] < minLength) {
        continue;
      }
      State state;
      if (!startState(headEdge, state)) {
        continue;
      }
      bestQuality = std::numeric_limits<float>::max();
      bestPath.clear();
      search(search, head, state);
      if (!bestPath.empty() && bestQuality < qualityOfHead[head]) {
        store(head, bestState, bestQuality, bestPath);
      }
    }
    stripsOnlyInward = false;

    // in the order of the heads, as the inward search gives them
    candidates.reserve(headCandidates.size());
    for (std::uint32_t head = 0; head < nEdges; ++head) {
      if (candidateOfHead[head] != kNoCandidate) {
        candidates.push_back(std::move(headCandidates[candidateOfHead[head]]));
      }
    }
    return candidates;
  }

  // The GBTS inward search, with the `mixedMinStrips` cut. An edge without
  // an inner neighbour is a path of one edge, a seed only where the minimum
  // length comes down to one.
  const bool singleEdgeSeeds =
      m_cfg.minSeedLevel <= 1 || (m_cfg.addTriplets && m_cfg.minSeedLevel <= 2);
  std::vector<std::uint32_t> allEdges;
  if (singleEdgeSeeds) {
    allEdges.resize(nEdges);
    std::iota(allEdges.begin(), allEdges.end(), 0u);
  }

  for (const std::uint32_t head : singleEdgeSeeds ? allEdges : linkedEdges) {
    const edge_t& headEdge = edgeStorage[head];

    minLength = minPathLength(headEdge);

    if (edgesToRoot[head] == 0 || edgesToRoot[head] < minLength) {
      continue;
    }

    State state;
    if (!startState(headEdge, state)) {
      continue;
    }

    bestQuality = std::numeric_limits<float>::max();
    bestPath.clear();
    search(search, head, state);
    if (bestPath.empty()) {
      continue;
    }

    candidates.emplace_back(bestState, bestPath);
  }

  return candidates;
}

TripletGbtsSeedSelector::ChainLevels TripletGbtsSeedSelector::chainLevels(
    const detail::TripletGbtsGraph& graph) const {
  const auto nEdges = static_cast<std::uint32_t>(graph.edgeStorage.size());
  const auto maxLength = static_cast<std::uint32_t>(m_cfg.maxChainLength);

  ChainLevels result;

  // The edges that hold a neighbour, in order. Any other edge ends every chain
  // it is in, so it settles nothing below and heads no path of more than one
  // edge, which makes no seed unless the minimum length is one.
  std::vector<std::uint32_t>& linkedEdges = result.linkedEdges;
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    if (!graph.innerNeighbours(e).empty()) {
      linkedEdges.push_back(e);
    }
  }

  // The level of an edge is the length of the longest chain of edges going
  // outwards from it. The inner neighbours of an edge come after it in the
  // graph, so one pass in edge order settles it. Edges in chains longer than
  // `maxLength` stay above it and are left out.
  std::vector<std::uint32_t>& level = result.level;
  level.assign(nEdges, 1);
  for (const std::uint32_t e : linkedEdges) {
    const std::uint32_t next = std::min(level[e] + 1, maxLength + 1);
    for (const std::uint32_t inner : graph.innerNeighbours(e)) {
      std::uint32_t& innerLevel = level[inner];
      innerLevel = std::max(innerLevel, next);
    }
  }

  // The most edges on a chain from an edge inwards to a root, the edge
  // included, stepping one level up at a time; zero for an edge left out.
  // The edges further in come later, so one pass backwards settles it.
  std::vector<std::uint32_t>& edgesToRoot = result.edgesToRoot;
  edgesToRoot.resize(nEdges);
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    edgesToRoot[e] = level[e] <= maxLength ? 1 : 0;
  }
  for (const std::uint32_t e : linkedEdges | std::views::reverse) {
    if (level[e] > maxLength) {
      continue;
    }
    // A root has no settled edge further in exactly one level up: an edge
    // further in with a longer chain outwards elsewhere does not end the chain
    const std::uint32_t nextLevel = level[e] + 1;
    std::uint32_t length = 1;
    if (nextLevel <= maxLength) {
      for (const std::uint32_t inner : graph.innerNeighbours(e)) {
        if (level[inner] == nextLevel) {
          length = std::max(length, edgesToRoot[inner] + 1);
        }
      }
    }
    edgesToRoot[e] = length;
  }

  return result;
}

std::uint32_t TripletGbtsSeedSelector::minPathLength(
    const detail::TripletGbtsEdge& head) const {
  // `addTriplets` accepts one edge short at low eta
  std::uint32_t length = m_cfg.minSeedLevel;
  if (m_cfg.addTriplets && length > 0 &&
      std::abs(-std::log(head.expEta)) <= m_cfg.maxAbsEtaAddTriplets) {
    --length;
  }
  return length;
}

TripletGbtsSeedSelector::SeedCandidates
TripletGbtsSeedSelector::makeSeedCandidates(
    const detail::GbtsNodeView& nodeView, const detail::TripletGbtsGraph& graph,
    const GbtsTrackingFilter& filter, std::vector<FittedPath> paths,
    const bool withFits) const {
  SeedCandidates result;
  std::vector<SeedCandidate>& vSeedCandidates = result.candidates;

  std::uint32_t seedCounter = 0;

  // Turn every fitted path into a seed candidate.
  for (auto& [rs, edges] : paths) {
    const detail::TripletGbtsEdge& head = graph.edgeStorage[edges.front()];
    const float seedAbsEta = std::abs(-std::log(head.expEta));

    std::vector<SpacePointIndex> vN;
    vN.reserve(edges.size() + 1);
    vN.push_back(graph.edgeStorage[edges.back()].n1);
    for (const std::uint32_t e : edges | std::views::reverse) {
      vN.push_back(graph.edgeStorage[e].n2);
    }

    // a triplet is accepted if it makes it up to this point
    if (vN.size() < 3) {
      continue;
    }

    const auto origSeedSize = static_cast<std::uint32_t>(vN.size());

    const float origSeedQuality = -rs.score / origSeedSize;

    bool seedSplitFlag = (seedAbsEta < m_cfg.maxSeedSplitEta) &&
                         (origSeedSize >= m_cfg.minSplitSeedSize) &&
                         (origSeedSize <= m_cfg.maxSplitSeedSize);

    // split the seed by dropping space points, unless its triplets agree
    if (seedSplitFlag) {
      // the original seed and its two "drop-outs"
      std::array<std::array<SpacePointIndex, 3>, 3> triplets{};
      std::array<float, 3> invRads{};

      triplets[0] = {vN[0], vN[origSeedSize / 2], vN[origSeedSize - 1]};

      // all but the first one
      const std::vector<SpacePointIndex> dropOut1(vN.begin() + 1, vN.end());
      triplets[1] = {dropOut1[0], dropOut1[(origSeedSize - 1) / 2],
                     dropOut1[origSeedSize - 2]};

      // all but the middle one
      std::vector<SpacePointIndex> dropOut2;
      dropOut2.reserve(origSeedSize - 1);
      for (std::uint32_t k = 0; k < origSeedSize; k++) {
        if (k != origSeedSize / 2) {
          dropOut2.emplace_back(vN[k]);
        }
      }
      triplets[2] = {dropOut2[0], dropOut2[(origSeedSize - 1) / 2],
                     dropOut2[origSeedSize - 2]};

      for (std::uint32_t k = 0; k < invRads.size(); k++) {
        invRads[k] = estimateCurvature(nodeView, triplets[k]);
      }

      const std::array<float, 3> diffs = {std::abs(invRads[1] - invRads[0]),
                                          std::abs(invRads[2] - invRads[0]),
                                          std::abs(invRads[2] - invRads[1])};

      if (diffs[0] < m_cfg.maxInvRadDiff && diffs[1] < m_cfg.maxInvRadDiff &&
          diffs[2] < m_cfg.maxInvRadDiff) {
        seedSplitFlag = false;
      }
    }

    SeedCandidate& candidate = vSeedCandidates.emplace_back();
    candidate.quality = origSeedQuality;
    candidate.cotTheta = rs.longitudinal[1];
    candidate.forSeedSplitting = seedSplitFlag;

    // The filter state is a circle in the frame of the chain's head edge,
    // x' along it (inwards), and z linear in the transverse arc length, taken
    // at the last node it was updated with: the innermost one for a chain
    // searched inwards, the outermost for one extended outwards
    // (`GbtsTrackingFilter::update` steps either way). Taken back node by node
    // to the innermost one, each step bent in the field of its own link, as
    // the filter bent it; an inward chain's state is there already.
    if (withFits) {
      const detail::GbtsEdgeFrame& frame = rs.edgeFrame;
      const auto frameX = [&](const SpacePointIndex n) {
        const detail::GbtsNodeProxy node = nodeView[n];
        return static_cast<double>(node.x()) * frame.cosAngle +
               static_cast<double>(node.y()) * frame.sinAngle;
      };
      const double qOverPt = rs.transverse[2];
      const double cotTheta = rs.longitudinal[1];
      double x = rs.edgeFrameX;
      double y = rs.transverse[0];
      double z = rs.longitudinal[0];
      double radius = rs.radius;
      double sinPhi = rs.transverse[1];
      std::size_t at =
          std::abs(frameX(vN.back()) - x) < std::abs(frameX(vN.front()) - x)
              ? vN.size() - 1
              : 0;
      for (; at > 0; --at) {
        const SpacePointIndex target = vN[at - 1];
        const GbtsBinLink& link = linkFor(nodeView, target, vN[at]);
        // Bz - cot(theta) * Br, as the filter bends the steps
        const double field =
            link.magneticField[0] - cotTheta * link.magneticField[1];
        const double step = frameX(target) - x;
        const double sinEnd = sinPhi + qOverPt * field * step;
        // a circle that turns past the head's normal stops here
        if (!(std::abs(sinEnd) < 1)) {
          break;
        }
        const double cosStart = std::sqrt(1 - sinPhi * sinPhi);
        const double cosEnd = std::sqrt(1 - sinEnd * sinEnd);
        const double dy = step * (sinPhi + sinEnd) / (cosStart + cosEnd);
        const double chord = std::hypot(step, dy);
        const double curvature = qOverPt * field;
        const double arc =
            chord * (1 + chord * chord * curvature * curvature / 24.);
        const double targetR = nodeView[target].r();
        z += cotTheta * std::copysign(arc, targetR - radius);
        x += step;
        y += dy;
        radius = targetR;
        sinPhi = sinEnd;
      }
      const double cosPhi = std::sqrt(1 - sinPhi * sinPhi);
      // the direction the state moves in, inwards; the seed points outwards
      const double directionX =
          cosPhi * frame.cosAngle - sinPhi * frame.sinAngle;
      const double directionY =
          cosPhi * frame.sinAngle + sinPhi * frame.cosAngle;
      candidate.fit = GbtsSeedFit{
          .position = Vector3(x * frame.cosAngle - y * frame.sinAngle,
                              x * frame.sinAngle + y * frame.cosAngle, z),
          .phi = std::atan2(-directionY, -directionX),
          .cotTheta = cotTheta,
          .qOverPt = qOverPt,
          .pathScore = rs.score};
    }

    // A seed of pixel and strip nodes, 4 or more, whose innermost node does
    // not fit the others loses it: refitted out-to-in with the chi2 cuts off,
    // the innermost node is the last one taken, against a fit of all the
    // others, which is the state at the second node.
    const auto isPixel = [&](const SpacePointIndex n) {
      return nodeView.strip(n) == nullptr;
    };
    if (m_cfg.maxInnermostChi2 > 0 && withFits && candidate.fit.has_value() &&
        vN.size() >= 4 && std::ranges::any_of(vN, isPixel) &&
        !std::ranges::all_of(vN, isPixel)) {
      using State = detail::GbtsEdgeState;
      const GbtsTrackingFilter::Config& filterCfg = filter.config();
      const std::size_t n = vN.size();
      State refit;
      refit.initialize(
          vN[n - 2], vN[n - 1], nodeView, filterCfg.initialVarianceTransverse,
          filterCfg.initialVarianceLongitudinal, filterCfg.calibrateStrips,
          filterCfg.maxStripLengthFraction);
      std::optional<State> atSecond;
      std::array<float, 2> chi2{};
      bool ok = true;
      for (std::size_t k = n - 1; ok && k-- > 0;) {
        ok = filter.updateWithoutChi2Cuts(nodeView, vN[k], vN[k + 1],
                                          linkFor(nodeView, vN[k], vN[k + 1]),
                                          refit, chi2);
        if (ok && k == 1) {
          atSecond = refit;
        }
      }
      if (ok && chi2[0] + chi2[1] > m_cfg.maxInnermostChi2 &&
          atSecond.has_value() && std::abs(atSecond->transverse[1]) < 1) {
        const detail::GbtsEdgeFrame& frame = atSecond->edgeFrame;
        const double sinPhi = atSecond->transverse[1];
        const double cosPhi = std::sqrt(1 - sinPhi * sinPhi);
        const double x = atSecond->edgeFrameX;
        const double y = atSecond->transverse[0];
        // the direction the state moves in, inwards; the seed points outwards
        const double directionX =
            cosPhi * frame.cosAngle - sinPhi * frame.sinAngle;
        const double directionY =
            cosPhi * frame.sinAngle + sinPhi * frame.cosAngle;
        candidate.fit = GbtsSeedFit{
            .position = Vector3(x * frame.cosAngle - y * frame.sinAngle,
                                x * frame.sinAngle + y * frame.cosAngle,
                                atSecond->longitudinal[0]),
            .phi = std::atan2(-directionY, -directionX),
            .cotTheta = atSecond->longitudinal[1],
            .qOverPt = atSecond->transverse[2],
            .pathScore = candidate.fit->pathScore};
        vN.erase(vN.begin());
        // the innermost edge, the one to the dropped node
        edges.pop_back();
        candidate.forSeedSplitting = false;
      }
    }

    candidate.nodes = std::move(vN);
    candidate.edges = std::move(edges);

    result.ranking.emplace_back(origSeedQuality, seedCounter);

    ++seedCounter;
  }

  std::ranges::sort(result.ranking);

  return result;
}

float TripletGbtsSeedSelector::estimateCurvature(
    const detail::GbtsNodeView& nodeView,
    const std::array<SpacePointIndex, 3>& nodes) const {
  // conformal mapping with the center at the last space point
  std::array<float, 2> u{};
  std::array<float, 2> v{};

  const detail::GbtsNodeProxy n0 = nodeView[nodes[2]];
  const float x0 = n0.x();
  const float y0 = n0.y();
  const float r0 = n0.r();
  const float cosA = x0 / r0;
  const float sinA = y0 / r0;

  for (std::uint32_t k = 0; k < 2; k++) {
    const detail::GbtsNodeProxy nk = nodeView[nodes[k]];
    const float dx = nk.x() - x0;
    const float dy = nk.y() - y0;
    const float r2Inv = 1.0 / (dx * dx + dy * dy);
    const float xn = dx * cosA + dy * sinA;
    const float yn = -dx * sinA + dy * cosA;
    u[k] = xn * r2Inv;
    v[k] = yn * r2Inv;
  }

  const float du = u[0] - u[1];
  if (du == 0.0) {
    return 0.0;
  }
  const float A = (v[0] - v[1]) / du;
  const float B = v[1] - A * u[1];

  // curvature in units of 1/mm
  return B / std::sqrt(1 + A * A);
}

void TripletGbtsSeedSelector::removeClones(SeedCandidates& candidates,
                                           const std::uint32_t nNodes) const {
  std::vector<SeedCandidate>& vSeedCandidates = candidates.candidates;
  const std::vector<std::pair<float, std::uint32_t>>& vArgSort =
      candidates.ranking;

  // hit to track associations, indexed by graph node index
  std::vector<std::uint32_t> h2t(nNodes + 1, 0);

  std::uint32_t trackId = 0;
  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second];
    ++trackId;
    for (const SpacePointIndex node : seed.nodes) {
      const std::uint32_t hitId = node + 1;
      const std::uint32_t tid = h2t[hitId];
      // unused hit or used by a lesser track
      if (tid == 0 || tid > trackId) {
        h2t[hitId] = trackId;
      }
    }
  }

  std::uint32_t trackIdx = 0;
  for (const auto& args : vArgSort) {
    const auto& seed = vSeedCandidates[args.second].nodes;
    const auto nTotal = static_cast<std::uint32_t>(seed.size());
    std::uint32_t nOther = 0;
    trackId = trackIdx + 1;
    ++trackIdx;
    for (const SpacePointIndex node : seed) {
      // taken by a better candidate
      if (h2t[node + 1] != trackId) {
        nOther++;
      }
    }
    if (nOther > m_cfg.hitShareThreshold * nTotal) {
      vSeedCandidates[args.second].rejected = true;
    }
  }
}

void TripletGbtsSeedSelector::writeSeeds(
    const SeedCandidates& candidates,
    const std::span<const SpacePointIndex> spacePointIndices,
    SeedContainer& outputSeeds,
    std::vector<std::optional<GbtsSeedFit>>* outputFits) const {
  std::vector<SpacePointIndex> spacePoints;
  const auto write = [&](const float quality,
                         const std::optional<GbtsSeedFit>& fit) {
    auto newSeed = outputSeeds.createSeed();
    newSeed.assignSpacePointIndices(spacePoints);
    newSeed.quality() = quality;
    if (outputFits != nullptr) {
      outputFits->push_back(fit);
    }
  };

  for (const auto& args : candidates.ranking) {
    const SeedCandidate& seed = candidates.candidates[args.second];

    // identified as a clone of a better candidate, or cut
    if (seed.rejected) {
      continue;
    }

    const auto& vN = seed.nodes;

    if (!seed.forSeedSplitting) {
      spacePoints.clear();
      for (const SpacePointIndex node : vN) {
        spacePoints.push_back(spacePointIndices[node]);
      }
      write(seed.quality, seed.fit);
      continue;
    }

    // seed split into "drop-out" seeds: without the first and without the
    // middle space point
    const auto seedSize = static_cast<std::uint32_t>(vN.size());
    for (const std::size_t skipIdx : {std::size_t{0}, seedSize / 2ul}) {
      spacePoints.clear();
      for (std::uint32_t k = 0; k < seedSize; k++) {
        if (k != skipIdx) {
          spacePoints.push_back(spacePointIndices[vN[k]]);
        }
      }
      write(seed.quality, std::nullopt);
    }
  }
}

const GbtsBinLink& TripletGbtsSeedSelector::linkFor(
    const detail::GbtsNodeView& nodeView, const SpacePointIndex inner,
    const SpacePointIndex outer) const {
  const GbtsGeometry* geometry = m_cfg.linkGeometry.get();
  if (geometry == nullptr) {
    return m_link;
  }
  const auto bin = [&](const SpacePointIndex n) {
    const detail::GbtsNodeProxy node = nodeView[n];
    const GbtsLayerIndex layer = node.layer();
    return geometry->layerBinning(layer).firstBin +
           geometry->etaBin(layer, node.z(), node.r());
  };
  const auto it = m_binLinks.find(
      (static_cast<std::uint64_t>(bin(inner)) << 32) | bin(outer));
  return it == m_binLinks.end() ? m_link : *it->second;
}

}  // namespace Acts::Experimental
