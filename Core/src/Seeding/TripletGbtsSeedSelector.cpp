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
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Acts::Experimental {

namespace {

/// |z0| of the helix through three nodes, inside out: the circle through all
/// three in the transverse plane, and the straight line through them in z
/// against the transverse path length from the point of closest approach to
/// the beamline.
float tripletZ0(const detail::GbtsNodeView& nodeView,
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

  std::array<float, 3> s{};
  if (std::abs(area2) <= 1e-6f * l01 * l12) {
    // a straight line, through the outer two ends
    const float dx = p[2][0] - p[0][0];
    const float dy = p[2][1] - p[0][1];
    const float length = std::hypot(dx, dy);
    if (length == 0.f) {
      return std::numeric_limits<float>::max();
    }
    const float ux = dx / length;
    const float uy = dy / length;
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
  return std::abs(zMean - tau * sMean);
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

  markClonesPairwise(nNodes, candidates);

  // after the clone removal, in which such a seed still takes part
  std::uint32_t nBelowTripletQuality = 0;
  if (!below.empty()) {
    for (const auto& [quality, index] : candidates.ranking) {
      SeedCandidate& seed = candidates.candidates[index];
      if (!seed.rejected && below[index]) {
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
  const std::vector<float>& leverEdges = m_cfg.tripletQualityLeverEdges;
  if (graph.linkQuality.empty() || leverEdges.empty()) {
    return {};
  }

  std::vector<bool> below(candidates.candidates.size(), false);
  for (std::size_t c = 0; c < candidates.candidates.size(); ++c) {
    const SeedCandidate& seed = candidates.candidates[c];
    if (seed.nodes.size() != 3) {
      continue;
    }
    // the minimum quality of the bin of its lever arm, none outside the edges
    const float lever =
        nodeView[seed.nodes.back()].r() - nodeView[seed.nodes.front()].r();
    const auto bin = std::ranges::upper_bound(leverEdges, lever);
    if (bin == leverEdges.begin() || bin == leverEdges.end()) {
      continue;
    }
    // the quality of the seed's one link, from its outer edge to its inner
    // one, if it carries one
    const std::uint32_t outer = seed.edges[0];
    const auto inners = graph.innerNeighbours(outer);
    const auto it = std::ranges::find(inners, seed.edges[1]);
    const float q =
        graph.linkQuality[graph.neighbourOffsets[outer] +
                          static_cast<std::uint32_t>(it - inners.begin())];
    below[c] = !std::isnan(q) &&
               q < m_cfg.minTripletQualityPerLever[static_cast<std::size_t>(
                       bin - leverEdges.begin() - 1)];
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
    triplets.emplace_back(tripletZ0(nodeView, {nodes[0], nodes[1], nodes[2]}),
                          index);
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
  const bool dropSharingLonger = m_cfg.dropTripletsSharingLonger;

  for (const auto& args : vArgSort) {
    SeedCandidate& seed = vSeedCandidates[args.second];
    const auto nTotal = static_cast<std::uint32_t>(seed.nodes.size());

    shared.clear();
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
    }

    std::uint32_t maxShared = 0;
    bool sharesWithLonger = false;
    for (const auto& [other, n] : shared) {
      maxShared = std::max(maxShared, n);
      sharesWithLonger =
          sharesWithLonger || vSeedCandidates[other].nodes.size() >= 4;
    }

    if (maxShared > m_cfg.hitShareThreshold * nTotal ||
        (dropSharingLonger && nTotal == 3 && sharesWithLonger)) {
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
  const std::vector<std::uint32_t>& level = levels.level;
  const std::vector<std::uint32_t>& edgesToRoot = levels.edgesToRoot;

  // The same over chains of strips alone, which the strip-only search
  // follows: it does not step into an edge ending on a pixel, so such an edge
  // further in, of the particle or not, must not keep a strip chain from
  // ending at its innermost strip edge.
  std::vector<std::uint32_t> stripEdgesToRoot(nEdges, 0);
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

  // A mixed path on few pixels with too few strips: see `mixedMinStrips`
  const auto tooFewStrips = [&](const std::uint32_t nPixels,
                                const std::uint32_t nStrips) {
    return m_cfg.mixedMinStrips > 0 && nPixels > 0 && nStrips > 0 &&
           nPixels < m_cfg.mixedFewPixels && nStrips < m_cfg.mixedMinStrips;
  };

  // The search of all paths from an edge inwards to a root, fitting on the
  // way: the complete path with the best score per space point, of at least
  // `minLength` edges, is the edge's.
  const std::uint32_t minSeedLength = m_cfg.minSeedLevel;
  std::uint32_t minLength = 0;
  std::vector<std::uint32_t> path;
  std::vector<std::uint32_t> bestPath;
  float bestQuality = 0;
  State bestState;
  // the strip chains do not enter the pixels
  bool stripsOnlyInward = false;

  const auto search = [&](const auto& self, const std::uint32_t e,
                          const State& state) -> void {
    path.push_back(e);
    // every step goes one level up, so the depth is bounded by `maxLength`
    assert(path.size() <= maxLength);

    // a strip-only chain ends at its innermost strip edge
    const std::vector<std::uint32_t>& toRoot =
        stripsOnlyInward ? stripEdgesToRoot : edgesToRoot;
    if (toRoot[e] == 1) {
      // a root completes the chain; a path of pixels or of strips alone, to
      // which `mixedMinStrips` does not apply
      const float quality = -state.score / static_cast<float>(path.size() + 1);
      if (path.size() >= minLength && quality < bestQuality) {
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
      candidateOfHead[head] = static_cast<std::uint32_t>(headCandidates.size());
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
    if (!tooFew && total >= minSeedLength && quality < qualityOfHead[e]) {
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
    minLength = canExtend ? 1 : minSeedLength;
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
    if (bestPath.size() >= minSeedLength) {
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
    minLength = minSeedLength;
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

  // in the order of the heads
  std::vector<FittedPath> candidates;
  candidates.reserve(headCandidates.size());
  for (std::uint32_t head = 0; head < nEdges; ++head) {
    if (candidateOfHead[head] != kNoCandidate) {
      candidates.push_back(std::move(headCandidates[candidateOfHead[head]]));
    }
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
  std::vector<std::uint32_t> linkedEdges;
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

    const float seedQuality = -rs.score / static_cast<float>(vN.size());

    SeedCandidate& candidate = vSeedCandidates.emplace_back();
    candidate.quality = seedQuality;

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

    // A seed of 4 or more nodes is refitted out-to-in over all its nodes, the
    // chi2 cuts off (`refitSeeds`), its strip nodes recalibrated with that
    // fit's directions and the seed refitted once more
    // (`recalibrateStrips`). The last refit also checks a mixed seed's
    // innermost nodes against a fit of the others (`maxInnermostChi2`,
    // `maxSecondInnermostChi2`).
    const auto isPixel = [&](const SpacePointIndex n) {
      return nodeView.strip(n) == nullptr;
    };
    const bool mixed =
        std::ranges::any_of(vN, isPixel) && !std::ranges::all_of(vN, isPixel);
    const bool trimCheck = m_cfg.maxInnermostChi2 > 0 && mixed;
    if (withFits && vN.size() >= 4 &&
        (m_cfg.refitSeeds || m_cfg.recalibrateStrips || trimCheck)) {
      const Refit plain = refit(nodeView, filter, vN, nullptr);
      if (m_cfg.refitSeeds && plain.state.has_value()) {
        candidate.fit = fitOf(*plain.state, rs.score);
      }
      const Refit* last = &plain;
      detail::GbtsStripDirections directions;
      Refit recalibrated;
      if (m_cfg.recalibrateStrips && plain.state.has_value() &&
          !std::ranges::all_of(vN, isPixel)) {
        directions = stripDirections(nodeView, vN, *plain.state);
        if (!directions.nodes.empty()) {
          recalibrated = refit(nodeView, filter, vN, &directions);
          if (recalibrated.state.has_value()) {
            candidate.fit = fitOf(*recalibrated.state, rs.score);
            last = &recalibrated;
          }
        }
      }

      // the innermost node, against the fit of the others at the second
      // node, and then the second, if a pixel one, against the fit at the
      // third
      if (trimCheck && last->innermostChi2 > m_cfg.maxInnermostChi2 &&
          last->atSecond.has_value() &&
          std::abs(last->atSecond->transverse[1]) < 1) {
        const bool dropSecond =
            m_cfg.maxSecondInnermostChi2 > 0 && vN.size() >= 5 &&
            isPixel(vN[1]) && last->secondChi2 > m_cfg.maxSecondInnermostChi2 &&
            last->atThird.has_value() &&
            std::abs(last->atThird->transverse[1]) < 1;
        candidate.fit =
            fitOf(dropSecond ? *last->atThird : *last->atSecond, rs.score);
        // the innermost edges, those to the dropped nodes
        const std::size_t nDropped = dropSecond ? 2 : 1;
        vN.erase(vN.begin(), vN.begin() + nDropped);
        edges.resize(edges.size() - nDropped);
      }
    }

    candidate.nodes = std::move(vN);
    candidate.edges = std::move(edges);

    result.ranking.emplace_back(seedQuality, seedCounter);

    ++seedCounter;
  }

  std::ranges::sort(result.ranking);

  return result;
}

TripletGbtsSeedSelector::Refit TripletGbtsSeedSelector::refit(
    const detail::GbtsNodeView& nodeView, const GbtsTrackingFilter& filter,
    std::span<const SpacePointIndex> nodes,
    const detail::GbtsStripDirections* directions) const {
  const GbtsTrackingFilter::Config& filterCfg = filter.config();
  const std::size_t n = nodes.size();
  detail::GbtsEdgeState state;
  state.initialize(
      nodes[n - 2], nodes[n - 1], nodeView, filterCfg.initialVarianceTransverse,
      filterCfg.initialVarianceLongitudinal, filterCfg.calibrateStrips,
      filterCfg.maxStripLengthFraction, directions);
  Refit result;
  std::array<float, 2> chi2{};
  for (std::size_t k = n - 1; k-- > 0;) {
    if (!filter.updateWithoutChi2Cuts(nodeView, nodes[k], nodes[k + 1],
                                      linkFor(nodeView, nodes[k], nodes[k + 1]),
                                      state, chi2)) {
      return result;
    }
    if (k == 2) {
      result.atThird = state;
    } else if (k == 1) {
      result.atSecond = state;
      result.secondChi2 = chi2[0] + chi2[1];
    } else if (k == 0) {
      result.innermostChi2 = chi2[0] + chi2[1];
    }
  }
  if (std::abs(state.transverse[1]) < 1) {
    result.state = state;
  }
  return result;
}

detail::GbtsStripDirections TripletGbtsSeedSelector::stripDirections(
    const detail::GbtsNodeView& nodeView,
    std::span<const SpacePointIndex> nodes,
    const detail::GbtsEdgeState& state) const {
  // the state at the innermost node, taken out along its circle node by node,
  // each step bent in the field of its own link, as the filter bends it
  detail::GbtsStripDirections result;
  const detail::GbtsEdgeFrame& frame = state.edgeFrame;
  const double qOverPt = state.transverse[2];
  const double cotTheta = state.longitudinal[1];
  double x = state.edgeFrameX;
  double sinPhi = state.transverse[1];
  for (std::size_t at = 0; at < nodes.size(); ++at) {
    if (at > 0) {
      const detail::GbtsNodeProxy node = nodeView[nodes[at]];
      const double nodeX = static_cast<double>(node.x()) * frame.cosAngle +
                           static_cast<double>(node.y()) * frame.sinAngle;
      const GbtsBinLink& link = linkFor(nodeView, nodes[at - 1], nodes[at]);
      const double field =
          link.magneticField[0] - cotTheta * link.magneticField[1];
      const double sinEnd = sinPhi + qOverPt * field * (nodeX - x);
      // a circle that turns past the head's normal stops here
      if (!(std::abs(sinEnd) < 1)) {
        break;
      }
      x = nodeX;
      sinPhi = sinEnd;
    }
    if (nodeView.strip(nodes[at]) != nullptr) {
      const double cosPhi = std::sqrt(1 - sinPhi * sinPhi);
      result.nodes.push_back(
          {.node = nodes[at],
           .direction = {static_cast<float>(cosPhi * frame.cosAngle -
                                            sinPhi * frame.sinAngle),
                         static_cast<float>(cosPhi * frame.sinAngle +
                                            sinPhi * frame.cosAngle),
                         static_cast<float>(-cotTheta)}});
    }
  }
  // the uncertainty of the fit's direction at the innermost node
  const double cos2Phi =
      std::max(1e-6, 1. - static_cast<double>(state.transverse[1]) *
                              state.transverse[1]);
  result.varPhi = static_cast<float>(state.transverseCov[3] / cos2Phi);
  result.varCotTheta = state.longitudinalCov[2];
  return result;
}

GbtsSeedFit TripletGbtsSeedSelector::fitOf(const detail::GbtsEdgeState& state,
                                           const float pathScore) {
  const detail::GbtsEdgeFrame& frame = state.edgeFrame;
  const double sinPhi = state.transverse[1];
  const double cosPhi = std::sqrt(1 - sinPhi * sinPhi);
  const double x = state.edgeFrameX;
  const double y = state.transverse[0];
  // the direction the state moves in, inwards; the seed points outwards
  const double directionX = cosPhi * frame.cosAngle - sinPhi * frame.sinAngle;
  const double directionY = cosPhi * frame.sinAngle + sinPhi * frame.cosAngle;
  return GbtsSeedFit{
      .position = Vector3(x * frame.cosAngle - y * frame.sinAngle,
                          x * frame.sinAngle + y * frame.cosAngle,
                          state.longitudinal[0]),
      .phi = std::atan2(-directionY, -directionX),
      .cotTheta = state.longitudinal[1],
      .qOverPt = state.transverse[2],
      .pathScore = pathScore};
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

    spacePoints.clear();
    for (const SpacePointIndex node : seed.nodes) {
      spacePoints.push_back(spacePointIndices[node]);
    }
    write(seed.quality, seed.fit);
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
