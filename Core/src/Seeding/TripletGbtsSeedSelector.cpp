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
#include <optional>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

namespace Acts::Experimental {

TripletGbtsSeedSelector::TripletGbtsSeedSelector(
    const Config& config, std::unique_ptr<const Logger> logger)
    : m_cfg(config),
      m_link{.magneticField = config.magneticField, .radLen = config.radLen},
      m_logger(std::move(logger)) {
  // the bin link of every (inner bin, outer bin) pair of the link geometry
  if (m_cfg.linkGeometry != nullptr) {
    for (const GbtsBinGroup& group : m_cfg.linkGeometry->binGroups()) {
      for (const GbtsBinLink& link : group.links) {
        m_binLinks.emplace(binPairKey(group.bin, link.bin), &link);
      }
    }
  }
}

void TripletGbtsSeedSelector::createSeeds(
    const TripletGbtsNodes& nodes, const detail::TripletGbtsGraph& graph,
    const GbtsTrackingFilter& filter, SeedContainer& outputSeeds,
    std::vector<std::optional<GbtsSeedFit>>* outputFits,
    std::size_t* outputNumSecondBest) const {
  const detail::GbtsNodeView nodeView = nodes.nodeView();
  const std::uint32_t nNodes = nodes.size();

  if (graph.edgeStorage.empty() || graph.neighbours.empty()) {
    ACTS_WARNING("Missing edges or edge connections");
  }

  SeedCandidates candidates = makeSeedCandidates(
      nodeView, graph, filter, findPaths(nodeView, graph, filter),
      outputFits != nullptr);

  if (outputFits != nullptr) {
    attachTripletQuality(graph, candidates);
  }

  if (m_cfg.maxTripletsPerMiddleNode > 0) {
    capTripletsPerMiddleNode(nNodes, candidates);
  }

  markClonesPairwise(nNodes, candidates);

  const std::size_t nBefore = outputSeeds.size();
  writeSeeds(candidates, nodes.spacePointIndices(), outputSeeds, outputFits);
  if (outputNumSecondBest != nullptr) {
    *outputNumSecondBest = candidates.secondBestRanking.size();
  }
  ACTS_DEBUG("Triplet GBTS created " << outputSeeds.size() - nBefore
                                     << " seeds");
}

void TripletGbtsSeedSelector::attachTripletQuality(
    const detail::TripletGbtsGraph& graph, SeedCandidates& candidates) {
  if (graph.linkQuality.empty()) {
    return;
  }
  for (SeedCandidate& seed : candidates.candidates) {
    if (seed.nodes.size() != 3 || !seed.fit.has_value()) {
      continue;
    }
    // the seed's one link, from its outer edge to its inner one
    const std::uint32_t outer = seed.edges[0];
    const auto inners = graph.innerNeighbours(outer);
    const auto it = std::ranges::find(inners, seed.edges[1]);
    assert(it != inners.end());
    seed.fit->tripletQuality =
        graph.linkQuality[graph.neighbourOffsets[outer] +
                          static_cast<std::uint32_t>(it - inners.begin())];
  }
}

void TripletGbtsSeedSelector::capTripletsPerMiddleNode(
    const std::uint32_t nNodes, SeedCandidates& candidates) const {
  std::vector<std::uint32_t> perMiddleNode(nNodes, 0);
  // the best ranked come first
  std::erase_if(candidates.ranking, [&](const auto& args) {
    SeedCandidate& seed = candidates.candidates[args.second];
    if (seed.nodes.size() != 3 ||
        perMiddleNode[seed.nodes[1]]++ < m_cfg.maxTripletsPerMiddleNode) {
      return false;
    }
    seed.rejected = true;
    return true;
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
    for (const auto& [other, n] : shared) {
      maxShared = std::max(maxShared, n);
    }

    if (maxShared > m_cfg.hitShareThreshold * nTotal) {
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

/// The search of the paths of an event, see `findPaths`.
class TripletGbtsSeedSelector::PathSearch {
 public:
  PathSearch(const TripletGbtsSeedSelector& selector,
             const detail::GbtsNodeView& nodeView,
             const detail::TripletGbtsGraph& graph,
             const GbtsTrackingFilter& filter)
      : m_selector(selector),
        m_cfg(selector.m_cfg),
        m_nodeView(nodeView),
        m_graph(graph),
        m_filter(filter),
        m_nEdges(static_cast<std::uint32_t>(graph.edgeStorage.size())),
        m_levels(selector.chainLevels(graph)),
        m_best(m_nEdges),
        m_secondBest(m_cfg.secondBestMinSize > 0 ? m_nEdges : 0) {
    findStripEnds();
    findStripEdgesToRoot();
    findOuterLinks();
  }

  /// @return The best path per head edge, then the second best ones, each in
  ///         the order of their heads
  std::vector<FittedPath> run() {
    for (std::uint32_t head = 0; head < m_nEdges; ++head) {
      if (!endsOnStrip(head) && m_levels.edgesToRoot[head] != 0) {
        searchFromPixelHead(head);
      }
    }
    m_stripsOnly = true;
    for (std::uint32_t head = 0; head < m_nEdges; ++head) {
      if (m_stripEdgesToRoot[head] != 0) {
        searchFromStripHead(head);
      }
    }

    std::vector<FittedPath> result;
    result.reserve(m_best.paths.size());
    m_best.moveTo(result);
    m_secondBest.moveTo(result);
    return result;
  }

 private:
  using State = detail::GbtsEdgeState;

  static constexpr float kNoQuality = std::numeric_limits<float>::max();
  static constexpr std::uint8_t kInnerStrip = 1;
  static constexpr std::uint8_t kOuterStrip = 2;

  /// A complete path of the search inwards
  struct Path {
    /// From the head edge inwards; empty for none
    std::vector<std::uint32_t> edges;
    float quality = kNoQuality;
    State state;

    void clear() {
      edges.clear();
      quality = kNoQuality;
    }
  };

  /// At most one path per head edge
  struct HeadPaths {
    explicit HeadPaths(const std::uint32_t nHeads)
        : index(nHeads, kNone), quality(nHeads, kNoQuality) {}

    static constexpr auto kNone = std::numeric_limits<std::uint32_t>::max();

    const FittedPath* find(const std::uint32_t head) const {
      return index[head] == kNone ? nullptr : &paths[index[head]];
    }
    void set(const std::uint32_t head, const float pathQuality,
             FittedPath path) {
      quality[head] = pathQuality;
      if (index[head] == kNone) {
        index[head] = static_cast<std::uint32_t>(paths.size());
        paths.push_back(std::move(path));
      } else {
        paths[index[head]] = std::move(path);
      }
    }
    void moveTo(std::vector<FittedPath>& result) {
      for (const std::uint32_t i : index) {
        if (i != kNone) {
          result.push_back(std::move(paths[i]));
        }
      }
    }

    /// Per head, the index of its path
    std::vector<std::uint32_t> index;
    /// Per head, the quality of its path
    std::vector<float> quality;
    std::vector<FittedPath> paths;
  };

  bool endsOnStrip(const std::uint32_t e) const {
    return (m_stripEnds[e] & kOuterStrip) != 0;
  }
  bool stripsAlone(const std::uint32_t e) const {
    return m_stripEnds[e] == (kInnerStrip | kOuterStrip);
  }
  bool keepSecondBest() const { return m_cfg.secondBestMinSize > 0; }

  /// The links of an edge outwards, to the edges that end on a strip
  std::span<const std::uint32_t> outerLinks(const std::uint32_t e) const {
    return std::span(m_outerLinks)
        .subspan(m_outerOffsets[e], m_outerOffsets[e + 1] - m_outerOffsets[e]);
  }

  void findStripEnds() {
    m_stripEnds.resize(m_nEdges);
    for (std::uint32_t e = 0; e < m_nEdges; ++e) {
      const detail::TripletGbtsEdge& edge = m_graph.edgeStorage[e];
      m_stripEnds[e] = static_cast<std::uint8_t>(
          (m_nodeView.strip(edge.n1) != nullptr ? kInnerStrip : 0) |
          (m_nodeView.strip(edge.n2) != nullptr ? kOuterStrip : 0));
    }
  }

  void findStripEdgesToRoot() {
    const std::vector<std::uint32_t>& level = m_levels.level;
    m_stripEdgesToRoot.assign(m_nEdges, 0);
    for (std::uint32_t e = m_nEdges; e-- > 0;) {
      if (level[e] > m_cfg.maxChainLength || !stripsAlone(e)) {
        continue;
      }
      const std::uint32_t nextLevel = level[e] + 1;
      std::uint32_t length = 1;
      if (nextLevel <= m_cfg.maxChainLength) {
        for (const std::uint32_t inner : m_graph.innerNeighbours(e)) {
          if (level[inner] == nextLevel && stripsAlone(inner)) {
            length = std::max(length, m_stripEdgesToRoot[inner] + 1);
          }
        }
      }
      m_stripEdgesToRoot[e] = length;
    }
  }

  /// The inner neighbours inverted
  void findOuterLinks() {
    const std::vector<std::uint32_t>& level = m_levels.level;
    const auto forEachLink = [&](auto&& visit) {
      for (std::uint32_t e = 0; e < m_nEdges; ++e) {
        if (!endsOnStrip(e)) {
          continue;
        }
        for (const std::uint32_t inner : m_graph.innerNeighbours(e)) {
          if (level[inner] <= m_cfg.maxChainLength &&
              level[inner] == level[e] + 1) {
            visit(e, inner);
          }
        }
      }
    };
    m_outerOffsets.assign(m_nEdges + 1, 0);
    forEachLink([&](const std::uint32_t /*outer*/, const std::uint32_t inner) {
      ++m_outerOffsets[inner + 1];
    });
    for (std::uint32_t e = 0; e < m_nEdges; ++e) {
      m_outerOffsets[e + 1] += m_outerOffsets[e];
    }
    m_outerLinks.resize(m_outerOffsets[m_nEdges]);
    std::vector<std::uint32_t> next(m_outerOffsets.begin(),
                                    m_outerOffsets.end() - 1);
    forEachLink([&](const std::uint32_t outer, const std::uint32_t inner) {
      m_outerLinks[next[inner]++] = outer;
    });
  }

  /// Step the filter to a node, over the link between two nodes
  bool step(const SpacePointIndex to, const SpacePointIndex inner,
            const SpacePointIndex outer, State& state) const {
    return m_filter.update(m_nodeView, to,
                           m_selector.linkFor(m_nodeView, inner, outer), state);
  }

  /// Search the best paths of a head edge inwards into `m_bestPath` and
  /// `m_secondPath`
  /// @return Whether there is one
  bool searchHead(const std::uint32_t head) {
    m_bestPath.clear();
    m_secondPath.clear();
    const detail::TripletGbtsEdge& edge = m_graph.edgeStorage[head];
    State state = m_filter.initialize(m_nodeView, edge.n1, edge.n2);
    if (!step(edge.n1, edge.n1, edge.n2, state)) {
      return false;
    }
    searchInwards(head, state);
    return !m_bestPath.edges.empty();
  }

  /// Follow an edge inwards to the roots, for the best path by score per space
  /// point of at least `m_minLength` edges
  void searchInwards(const std::uint32_t e, const State& state) {
    m_path.push_back(e);
    // every step goes one level up, so the depth is bounded
    assert(m_path.size() <= m_cfg.maxChainLength);

    // a strip-only chain ends at its innermost strip edge
    const std::vector<std::uint32_t>& toRoot =
        m_stripsOnly ? m_stripEdgesToRoot : m_levels.edgesToRoot;
    if (toRoot[e] == 1) {
      completePath(state);
    } else {
      for (const std::uint32_t inner : m_graph.innerNeighbours(e)) {
        if (m_levels.level[inner] != m_levels.level[e] + 1 ||
            m_path.size() + toRoot[inner] < m_minLength ||
            (m_stripsOnly && (m_stripEnds[inner] & kInnerStrip) == 0) ||
            cannotImprove(state, inner)) {
          continue;
        }
        const detail::TripletGbtsEdge& edge = m_graph.edgeStorage[inner];
        State innerState = state;
        if (step(edge.n1, edge.n1, edge.n2, innerState)) {
          searchInwards(inner, innerState);
        }
      }
    }
    m_path.pop_back();
  }

  /// Take `m_path`, which has reached a root, if it is one of the best
  void completePath(const State& state) {
    if (m_path.size() < m_minLength) {
      return;
    }
    const float quality = -state.score / static_cast<float>(m_path.size() + 1);
    if (quality < m_bestPath.quality) {
      if (keepSecondBest() && !m_bestPath.edges.empty()) {
        std::swap(m_secondPath, m_bestPath);
      }
      m_bestPath.edges = m_path;
      m_bestPath.quality = quality;
      m_bestPath.state = state;
    } else if (keepSecondBest() && quality < m_secondPath.quality) {
      m_secondPath.edges = m_path;
      m_secondPath.quality = quality;
      m_secondPath.state = state;
    }
  }

  /// @return Whether no path on through an edge can beat the one to beat, even
  ///         if all its hits left add the full `addHit`
  bool cannotImprove(const State& state, const std::uint32_t inner) const {
    const Path& toBeat = keepSecondBest() ? m_secondPath : m_bestPath;
    if (toBeat.edges.empty()) {
      return false;
    }
    const std::uint32_t nLeft = m_levels.edgesToRoot[inner];
    const float maxScore =
        state.score + static_cast<float>(nLeft) * m_filter.config().addHit;
    return maxScore <=
           -toBeat.quality * static_cast<float>(m_path.size() + nLeft + 1);
  }

  /// The best path of a head ending on a pixel, a seed if long enough, then
  /// extended with strips from the head's outer node
  void searchFromPixelHead(const std::uint32_t head) {
    // a path that can be extended may be of any length
    const std::span<const std::uint32_t> links = outerLinks(head);
    m_minLength = links.empty() ? m_cfg.minSeedLevel : 1;
    if (m_levels.edgesToRoot[head] < m_minLength || !searchHead(head)) {
      return;
    }
    if (m_bestPath.edges.size() >= m_cfg.minSeedLevel) {
      storeBest(head, m_bestPath.state, m_bestPath.quality, m_bestPath.edges);
    }
    if (m_secondPath.edges.size() >= m_cfg.minSeedLevel) {
      storeSecondBest(head, m_secondPath.state, m_secondPath.quality,
                      m_secondPath.edges);
    }
    // too few pixels for a path that cannot reach enough strips
    if (m_cfg.mixedMinStrips > 0 &&
        m_bestPath.edges.size() + 1 < m_cfg.mixedFewPixels &&
        m_levels.level[head] - 1 < m_cfg.mixedMinStrips) {
      return;
    }
    // the state is at the path's innermost pixel: the first strip is reached
    // from there
    const SpacePointIndex innermost =
        m_graph.edgeStorage[m_bestPath.edges.back()].n1;
    for (const std::uint32_t outer : links) {
      const SpacePointIndex node = m_graph.edgeStorage[outer].n2;
      State state = m_bestPath.state;
      if (step(node, innermost, node, state)) {
        pickUpStrips(outer, state);
      }
    }
  }

  /// Follow an edge outwards over the strips, from the pixel path
  /// `m_bestPath`: each edge reached is the head of a path of its own
  void pickUpStrips(const std::uint32_t e, const State& state) {
    m_strips.push_back(e);
    const std::vector<std::uint32_t>& pixelEdges = m_bestPath.edges;
    const std::size_t nEdges = pixelEdges.size() + m_strips.size();
    const bool tooFewStrips = m_cfg.mixedMinStrips > 0 &&
                              pixelEdges.size() + 1 < m_cfg.mixedFewPixels &&
                              m_strips.size() < m_cfg.mixedMinStrips;
    const float quality = -state.score / static_cast<float>(nEdges + 1);
    const bool best = quality < m_best.quality[e];
    if (!tooFewStrips && nEdges >= m_cfg.minSeedLevel &&
        (best || (keepSecondBest() && quality < m_secondBest.quality[e]))) {
      m_fullPath.assign(m_strips.rbegin(), m_strips.rend());
      m_fullPath.insert(m_fullPath.end(), pixelEdges.begin(), pixelEdges.end());
      if (best) {
        storeBest(e, state, quality, m_fullPath);
      } else {
        storeSecondBest(e, state, quality, m_fullPath);
      }
    }
    // at most `level[e] - 1` strips are still to come, one per edge
    if (!tooFewStrips ||
        m_strips.size() + m_levels.level[e] - 1 >= m_cfg.mixedMinStrips) {
      for (const std::uint32_t outer : outerLinks(e)) {
        const SpacePointIndex node = m_graph.edgeStorage[outer].n2;
        State outerState = state;
        if (step(node, m_graph.edgeStorage[e].n2, node, outerState)) {
          pickUpStrips(outer, outerState);
        }
      }
    }
    m_strips.pop_back();
  }

  /// The best path of a head over strips alone
  void searchFromStripHead(const std::uint32_t head) {
    m_minLength = m_cfg.minSeedLevel;
    if (m_stripEdgesToRoot[head] < m_minLength || !searchHead(head)) {
      return;
    }
    if (m_bestPath.quality < m_best.quality[head]) {
      storeBest(head, m_bestPath.state, m_bestPath.quality, m_bestPath.edges);
    } else {
      storeSecondBest(head, m_bestPath.state, m_bestPath.quality,
                      m_bestPath.edges);
    }
    if (!m_secondPath.edges.empty()) {
      storeSecondBest(head, m_secondPath.state, m_secondPath.quality,
                      m_secondPath.edges);
    }
  }

  /// Make a path the best of a head; the one it replaces becomes its second
  /// best
  void storeBest(const std::uint32_t head, const State& state,
                 const float quality, const std::vector<std::uint32_t>& edges) {
    if (const FittedPath* old = m_best.find(head);
        keepSecondBest() && old != nullptr) {
      storeSecondBest(head, old->state, m_best.quality[head], old->edges);
    }
    m_best.set(head, quality, {.state = state, .edges = edges});
  }

  /// Make a path the second best of a head if it beats the one it has
  void storeSecondBest(const std::uint32_t head, const State& state,
                       const float quality,
                       const std::vector<std::uint32_t>& edges) {
    if (keepSecondBest() && quality < m_secondBest.quality[head]) {
      m_secondBest.set(head, quality,
                       {.state = state, .edges = edges, .secondBest = true});
    }
  }

  const TripletGbtsSeedSelector& m_selector;
  const Config& m_cfg;
  const detail::GbtsNodeView& m_nodeView;
  const detail::TripletGbtsGraph& m_graph;
  const GbtsTrackingFilter& m_filter;
  std::uint32_t m_nEdges;

  ChainLevels m_levels;
  /// Per edge, whether its inner and its outer node is a strip
  std::vector<std::uint8_t> m_stripEnds;
  /// `ChainLevels::edgesToRoot` over the edges between strips alone, which end
  /// at their innermost strip edge; 0 for any other edge
  std::vector<std::uint32_t> m_stripEdgesToRoot;
  /// See `outerLinks`
  std::vector<std::uint32_t> m_outerOffsets;
  std::vector<std::uint32_t> m_outerLinks;

  /// Keep the search inwards to the strips
  bool m_stripsOnly = false;
  /// Fewest edges of a path of the search inwards
  std::uint32_t m_minLength = 0;
  /// The edges from the head to where the search inwards is
  std::vector<std::uint32_t> m_path;
  Path m_bestPath;
  Path m_secondPath;
  /// The strip edges picked up so far, inside out
  std::vector<std::uint32_t> m_strips;
  std::vector<std::uint32_t> m_fullPath;

  HeadPaths m_best;
  HeadPaths m_secondBest;
};

std::vector<TripletGbtsSeedSelector::FittedPath>
TripletGbtsSeedSelector::findPaths(const detail::GbtsNodeView& nodeView,
                                   const detail::TripletGbtsGraph& graph,
                                   const GbtsTrackingFilter& filter) const {
  return PathSearch(*this, nodeView, graph, filter).run();
}

TripletGbtsSeedSelector::ChainLevels TripletGbtsSeedSelector::chainLevels(
    const detail::TripletGbtsGraph& graph) const {
  const auto nEdges = static_cast<std::uint32_t>(graph.edgeStorage.size());
  const std::uint32_t maxLength = m_cfg.maxChainLength;

  ChainLevels result;

  // The edges that hold a neighbour, in order: any other edge ends its chains
  // and settles nothing below.
  std::vector<std::uint32_t> linkedEdges;
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    if (!graph.innerNeighbours(e).empty()) {
      linkedEdges.push_back(e);
    }
  }

  // The level of an edge is the length of the longest chain outwards from it.
  // Inner neighbours come later in the graph, so one pass settles it. Edges in
  // chains longer than `maxLength` stay above it and are left out.
  std::vector<std::uint32_t>& level = result.level;
  level.assign(nEdges, 1);
  for (const std::uint32_t e : linkedEdges) {
    const std::uint32_t next = std::min(level[e] + 1, maxLength + 1);
    for (const std::uint32_t inner : graph.innerNeighbours(e)) {
      std::uint32_t& innerLevel = level[inner];
      innerLevel = std::max(innerLevel, next);
    }
  }

  // The most edges on a chain inwards to a root, one level up at a time; zero
  // for an edge left out. One pass backwards settles it.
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

  // Turn every fitted path into a seed candidate.
  for (auto& [rs, edges, secondBest] : paths) {
    std::vector<SpacePointIndex> vN;
    vN.reserve(edges.size() + 1);
    vN.push_back(graph.edgeStorage[edges.back()].n1);
    for (const std::uint32_t e : edges | std::views::reverse) {
      vN.push_back(graph.edgeStorage[e].n2);
    }

    // fewer than three space points make no seed
    if (vN.size() < 3) {
      continue;
    }
    if (secondBest && vN.size() < m_cfg.secondBestMinSize) {
      continue;
    }

    const float seedQuality = -rs.score / static_cast<float>(vN.size());
    (secondBest ? result.secondBestRanking : result.ranking)
        .emplace_back(seedQuality,
                      static_cast<std::uint32_t>(vSeedCandidates.size()));

    SeedCandidate& candidate = vSeedCandidates.emplace_back();
    candidate.seedQuality = seedQuality;

    // The filter state is at the last node it was updated with: the innermost
    // for a chain searched inwards, the outermost for a mixed one, which needs
    // a refit to bring it to the innermost.
    const auto isPixel = [&](const SpacePointIndex n) {
      return nodeView.strip(n) == nullptr;
    };
    const bool mixed =
        std::ranges::any_of(vN, isPixel) && !std::ranges::all_of(vN, isPixel);
    const bool inwardFit = !mixed && std::abs(rs.filter.transverse[1]) < 1;
    if (withFits && inwardFit) {
      candidate.fit = fitOf(filter, rs, rs.score);
    }

    // Refit a mixed seed of 4 or more nodes out-to-in, the chi2 cuts off. The
    // search of any other chain was already that fit. With `recalibrateStrips`
    // the strips are recalibrated and the seed refitted once more.
    if (withFits && vN.size() >= 4 && (mixed || m_cfg.recalibrateStrips)) {
      std::optional<detail::GbtsEdgeState> plain;
      if (mixed) {
        plain = refit(nodeView, filter, vN, nullptr);
        if (plain.has_value()) {
          candidate.fit = fitOf(filter, *plain, rs.score);
        }
      } else if (inwardFit) {
        plain = rs;
      }
      if (m_cfg.recalibrateStrips && plain.has_value() &&
          !std::ranges::all_of(vN, isPixel)) {
        const detail::GbtsStripDirections directions =
            stripDirections(nodeView, vN, *plain);
        if (!directions.nodes.empty()) {
          const std::optional<detail::GbtsEdgeState> recalibrated =
              refit(nodeView, filter, vN, &directions);
          if (recalibrated.has_value()) {
            candidate.fit = fitOf(filter, *recalibrated, rs.score);
          }
        }
      }
    }

    candidate.nodes = std::move(vN);
    candidate.edges = std::move(edges);
  }

  std::ranges::sort(result.ranking);
  std::ranges::sort(result.secondBestRanking);

  return result;
}

std::optional<detail::GbtsEdgeState> TripletGbtsSeedSelector::refit(
    const detail::GbtsNodeView& nodeView, const GbtsTrackingFilter& filter,
    std::span<const SpacePointIndex> nodes,
    const detail::GbtsStripDirections* directions) const {
  const std::size_t n = nodes.size();
  assert(n >= 2);
  detail::GbtsEdgeState state =
      filter.initialize(nodeView, nodes[n - 2], nodes[n - 1], directions);
  for (std::size_t k = n - 1; k-- > 0;) {
    if (!filter.updateWithoutChi2Cuts(nodeView, nodes[k],
                                      linkFor(nodeView, nodes[k], nodes[k + 1]),
                                      state)) {
      return std::nullopt;
    }
  }
  if (std::abs(state.filter.transverse[1]) >= 1) {
    return std::nullopt;
  }
  return state;
}

detail::GbtsStripDirections TripletGbtsSeedSelector::stripDirections(
    const detail::GbtsNodeView& nodeView,
    std::span<const SpacePointIndex> nodes,
    const detail::GbtsEdgeState& state) const {
  // the state at the innermost node, taken out along its circle node by node,
  // each step bent in the field of its own link, as the filter bends it
  detail::GbtsStripDirections result;
  const SpacePointKalmanFilter::State& fs = state.filter;
  const double qOverPt = fs.transverse[2];
  const double cotTheta = fs.longitudinal[1];
  double x = fs.frameX;
  double sinPhi = fs.transverse[1];
  for (std::size_t at = 0; at < nodes.size(); ++at) {
    if (at > 0) {
      const detail::GbtsNodeProxy node = nodeView[nodes[at]];
      const double nodeX = static_cast<double>(node.x()) * fs.cosFrame +
                           static_cast<double>(node.y()) * fs.sinFrame;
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
           .direction = {
               static_cast<float>(cosPhi * fs.cosFrame - sinPhi * fs.sinFrame),
               static_cast<float>(cosPhi * fs.sinFrame + sinPhi * fs.cosFrame),
               static_cast<float>(-cotTheta)}});
    }
  }
  // the uncertainty of the fit's direction at the innermost node
  const double cos2Phi = std::max(
      1e-6, 1. - static_cast<double>(fs.transverse[1]) * fs.transverse[1]);
  result.varPhi = static_cast<float>(fs.transverseCov[3] / cos2Phi);
  result.varCotTheta = fs.longitudinalCov[2];
  return result;
}

GbtsSeedFit TripletGbtsSeedSelector::fitOf(const GbtsTrackingFilter& filter,
                                           const detail::GbtsEdgeState& state,
                                           const float pathScore) {
  const SpacePointKalmanFilterParameters parameters = filter.parameters(state);
  // the state moves inwards; the seed points outwards
  return GbtsSeedFit{
      .position = parameters.position.cast<double>(),
      .phi = std::atan2(-parameters.direction.y(), -parameters.direction.x()),
      .cotTheta = parameters.cotTheta,
      .qOverPt = parameters.qOverPt,
      .pathScore = pathScore};
}

void TripletGbtsSeedSelector::writeSeeds(
    const SeedCandidates& candidates,
    const std::span<const SpacePointIndex> spacePointIndices,
    SeedContainer& outputSeeds,
    std::vector<std::optional<GbtsSeedFit>>* outputFits) const {
  std::vector<SpacePointIndex> spacePoints;
  const auto write = [&](const SeedCandidate& seed) {
    spacePoints.clear();
    for (const SpacePointIndex node : seed.nodes) {
      spacePoints.push_back(spacePointIndices[node]);
    }
    auto newSeed = outputSeeds.createSeed();
    newSeed.assignSpacePointIndices(spacePoints);
    newSeed.quality() = seed.seedQuality;
    if (outputFits != nullptr) {
      outputFits->push_back(seed.fit);
    }
  };
  for (const auto& args : candidates.ranking) {
    const SeedCandidate& seed = candidates.candidates[args.second];

    // identified as a clone of a better candidate, or cut
    if (seed.rejected) {
      continue;
    }

    write(seed);
  }
  // the second best paths, after all other seeds
  for (const auto& args : candidates.secondBestRanking) {
    write(candidates.candidates[args.second]);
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
  const auto it = m_binLinks.find(binPairKey(bin(inner), bin(outer)));
  return it == m_binLinks.end() ? m_link : *it->second;
}

}  // namespace Acts::Experimental
