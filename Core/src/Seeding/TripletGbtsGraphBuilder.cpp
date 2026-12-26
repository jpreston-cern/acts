// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "Acts/Seeding/TripletGbtsGraphBuilder.hpp"

#include "Acts/Seeding/GbtsGeometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <numbers>
#include <queue>
#include <span>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Acts::Experimental {

namespace {

using Edge = detail::TripletGbtsEdge;

/// A link before the links are ordered: (outer edge, score, inner edge), a
/// lower score for a better link
using RawLink = std::tuple<std::uint32_t, float, std::uint32_t>;

constexpr float kPi = std::numbers::pi_v<float>;

/// Signed transverse curvature of the circle through three nodes (1/mm)
float curvature(const detail::GbtsNodePosition& a,
                const detail::GbtsNodePosition& b,
                const detail::GbtsNodePosition& c) {
  const float cross = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
  const float d12 = std::hypot(b.x - a.x, b.y - a.y);
  const float d23 = std::hypot(c.x - b.x, c.y - b.y);
  const float d13 = std::hypot(c.x - a.x, c.y - a.y);
  const float denominator = d12 * d23 * d13;
  return denominator > 0.f ? 2.f * cross / denominator : 0.f;
}

/// dz/dr from the inner to the outer node
float tau(const detail::GbtsNodePosition& inner,
          const detail::GbtsNodePosition& outer) {
  const float dr = outer.r - inner.r;
  return dr != 0.f ? (outer.z - inner.z) / dr : 0.f;
}

/// The layer pairs of the connection table
class LayerPairs {
 public:
  explicit LayerPairs(const GbtsGeometry& geometry)
      : m_nLayers(static_cast<std::uint32_t>(geometry.numLayers())),
        m_allowed(static_cast<std::size_t>(m_nLayers) * m_nLayers, 0) {
    for (const GbtsBinConnection& c : geometry.binConnections()) {
      const auto src = geometry.layerIndex(c.src.layer);
      const auto dst = geometry.layerIndex(c.dst.layer);
      if (src.has_value() && dst.has_value()) {
        m_allowed[static_cast<std::size_t>(*src) * m_nLayers + *dst] = 1;
      }
    }
  }

  bool connects(const std::uint32_t outer, const std::uint32_t inner) const {
    return m_allowed[static_cast<std::size_t>(outer) * m_nLayers + inner] != 0;
  }
  std::uint32_t nLayers() const { return m_nLayers; }
  /// `nLayers` x `nLayers`, the outer layer first
  std::span<const std::uint8_t> allowed() const { return m_allowed; }

 private:
  std::uint32_t m_nLayers;
  std::vector<std::uint8_t> m_allowed;
};

/// The edges of the graph, one per distinct pair of nodes, numbered in the
/// order the pairs first appear in the triplets
class EdgeTable {
 public:
  /// @param triplets The triplets as nodes, inside out
  /// @param edges Filled with the edges of the triplets
  EdgeTable(const std::vector<std::array<std::uint32_t, 3>>& triplets,
            std::vector<Edge>& edges)
      : m_edges(edges) {
    // occurrence 2t is the inner pair of triplet t, 2t + 1 its outer pair;
    // sorted, as a hash map would allocate one node per edge
    const auto nOccurrences = static_cast<std::uint32_t>(2 * triplets.size());
    std::vector<std::pair<std::uint64_t, std::uint32_t>> occurrences(
        nOccurrences);
    for (std::uint32_t t = 0; t < triplets.size(); ++t) {
      const auto& [n0, n1, n2] = triplets[t];
      occurrences[2 * t] = {keyOf(n0, n1), 2 * t};
      occurrences[2 * t + 1] = {keyOf(n1, n2), 2 * t + 1};
    }
    std::ranges::sort(occurrences);

    // the distinct pairs in key order, with the occurrence they first appear at
    std::vector<std::pair<std::uint32_t, std::uint32_t>>
        firstSeen;  // (occurrence, key rank)
    m_sortedKeys.reserve(nOccurrences);
    firstSeen.reserve(nOccurrences);
    m_edgeOfOccurrence.resize(nOccurrences);
    for (const auto& [key, occurrence] : occurrences) {
      if (m_sortedKeys.empty() || key != m_sortedKeys.back()) {
        firstSeen.emplace_back(occurrence,
                               static_cast<std::uint32_t>(m_sortedKeys.size()));
        m_sortedKeys.push_back(key);
      }
      // the key rank for now
      m_edgeOfOccurrence[occurrence] =
          static_cast<std::uint32_t>(m_sortedKeys.size() - 1);
    }
    std::ranges::sort(firstSeen);

    m_edgeOfKeyRank.resize(m_sortedKeys.size());
    m_edges.reserve(m_sortedKeys.size() + triplets.size() / 4);
    for (std::uint32_t id = 0; id < firstSeen.size(); ++id) {
      const std::uint32_t rank = firstSeen[id].second;
      m_edgeOfKeyRank[rank] = id;
      const std::uint64_t key = m_sortedKeys[rank];
      m_edges.emplace_back(static_cast<std::uint32_t>(key >> 32),
                           static_cast<std::uint32_t>(key & 0xffffffffu));
    }
    for (std::uint32_t& edge : m_edgeOfOccurrence) {
      edge = m_edgeOfKeyRank[edge];
    }
  }

  std::uint32_t innerEdge(const std::size_t triplet) const {
    return m_edgeOfOccurrence[2 * triplet];
  }
  std::uint32_t outerEdge(const std::size_t triplet) const {
    return m_edgeOfOccurrence[2 * triplet + 1];
  }

  /// @return The edge of a pair of nodes, added if there is none yet
  std::uint32_t findOrAdd(const std::uint32_t inner,
                          const std::uint32_t outer) {
    const std::uint64_t key = keyOf(inner, outer);
    const auto it = std::ranges::lower_bound(m_sortedKeys, key);
    if (it != m_sortedKeys.end() && *it == key) {
      return m_edgeOfKeyRank[static_cast<std::size_t>(it -
                                                      m_sortedKeys.begin())];
    }
    const auto [added, inserted] =
        m_added.try_emplace(key, static_cast<std::uint32_t>(m_edges.size()));
    if (inserted) {
      m_edges.emplace_back(inner, outer);
    }
    return added->second;
  }

 private:
  static std::uint64_t keyOf(const std::uint32_t inner,
                             const std::uint32_t outer) {
    return (static_cast<std::uint64_t>(inner) << 32) |
           static_cast<std::uint64_t>(outer);
  }

  std::vector<Edge>& m_edges;
  std::vector<std::uint64_t> m_sortedKeys;
  std::vector<std::uint32_t> m_edgeOfKeyRank;
  std::vector<std::uint32_t> m_edgeOfOccurrence;
  /// The edges that are in no triplet
  std::unordered_map<std::uint64_t, std::uint32_t> m_added;
};

/// The pixel nodes per layer, in azimuth bins, sorted by z on a barrel layer
/// and by r on an endcap layer, to visit only those in an edge's window
class PixelNodeIndex {
 public:
  PixelNodeIndex(const detail::GbtsNodeView& nodeView,
                 const std::uint32_t nNodes, const LayerPairs& layerPairs,
                 const float minDeltaR)
      : m_nodeView(nodeView), m_layerPairs(layerPairs), m_minDeltaR(minDeltaR) {
    const auto& positions = nodeView.positions;
    std::unordered_map<std::uint32_t, std::size_t> layerOf;
    for (std::uint32_t n = 0; n < nNodes; ++n) {
      if (nodeView.strip(n) != nullptr) {
        continue;
      }
      const auto index = static_cast<std::uint32_t>(nodeView.layers[n]);
      const auto [it, inserted] = layerOf.try_emplace(index, m_layers.size());
      if (inserted) {
        m_layers.emplace_back().index = index;
      }
      Layer& layer = m_layers[it->second];
      layer.rMin = std::min(layer.rMin, positions[n].r);
      layer.rMax = std::max(layer.rMax, positions[n].r);
      layer.zMin = std::min(layer.zMin, positions[n].z);
      layer.zMax = std::max(layer.zMax, positions[n].z);
    }
    for (Layer& layer : m_layers) {
      layer.barrel = (layer.rMax - layer.rMin) < (layer.zMax - layer.zMin);
    }
    for (std::uint32_t n = 0; n < nNodes; ++n) {
      if (nodeView.strip(n) != nullptr) {
        continue;
      }
      Layer& layer =
          m_layers[layerOf.at(static_cast<std::uint32_t>(nodeView.layers[n]))];
      const float phi = std::atan2(positions[n].y, positions[n].x);
      layer.bins[phiBin(phi)].emplace_back(
          layer.barrel ? positions[n].z : positions[n].r, phi, n);
    }
    for (Layer& layer : m_layers) {
      for (auto& bin : layer.bins) {
        std::ranges::sort(bin);
      }
    }
  }

  bool empty() const { return m_layers.empty(); }

  /// @return Whether the table connects a layer to one with pixel nodes
  bool reachedFrom(const std::uint32_t outerLayer) const {
    return std::ranges::any_of(m_layers, [&](const Layer& layer) {
      return m_layerPairs.connects(outerLayer, layer.index);
    });
  }

  /// Visit the pixel nodes a node may link to: on the layers its own connects
  /// to, within the azimuth window and near the z (barrel) or r (endcap) that
  /// a dz/dr in the range allows. The exact dz/dr cut is the caller's.
  /// @param a The node
  /// @param tauLo Lower end of the dz/dr range
  /// @param tauHi Upper end of the dz/dr range
  /// @param phiWindow Azimuthal window (rad)
  /// @param visit Called with each pixel node
  template <typename visit_t>
  void visitNear(const std::uint32_t a, const float tauLo, const float tauHi,
                 const float phiWindow, visit_t&& visit) const {
    const detail::GbtsNodePosition& position = m_nodeView.positions[a];
    const float phi = std::atan2(position.y, position.x);
    for (const Layer& layer : m_layers) {
      if (layer.rMin > position.r - m_minDeltaR ||
          !m_layerPairs.connects(m_nodeView.layers[a], layer.index)) {
        continue;
      }
      const auto [keyLo, keyHi] = keyRange(layer, position, tauLo, tauHi);
      // a layer the window misses altogether
      if (layer.barrel ? (keyHi < layer.zMin || keyLo > layer.zMax)
                       : (keyHi < layer.rMin || keyLo > layer.rMax)) {
        continue;
      }
      const auto scanBins = [&](const std::uint32_t firstBin,
                                const std::uint32_t lastBin) {
        for (std::uint32_t i = firstBin; i <= lastBin; ++i) {
          const auto& bin = layer.bins[i];
          auto it = std::ranges::lower_bound(
              bin, keyLo, {}, [](const auto& e) { return std::get<0>(e); });
          for (; it != bin.end() && std::get<0>(*it) <= keyHi; ++it) {
            float dPhi = std::get<1>(*it) - phi;
            if (dPhi > kPi) {
              dPhi -= 2.f * kPi;
            } else if (dPhi < -kPi) {
              dPhi += 2.f * kPi;
            }
            if (std::abs(dPhi) <= phiWindow) {
              visit(std::get<2>(*it));
            }
          }
        }
      };
      // only the azimuth bins the window overlaps
      const float lo = phi - phiWindow;
      const float hi = phi + phiWindow;
      if (phiWindow >= kPi) {
        scanBins(0, kPhiBins - 1);
      } else if (lo < -kPi) {
        scanBins(phiBin(lo + 2.f * kPi), kPhiBins - 1);
        scanBins(0, phiBin(hi));
      } else if (hi > kPi) {
        scanBins(phiBin(lo), kPhiBins - 1);
        scanBins(0, phiBin(hi - 2.f * kPi));
      } else {
        scanBins(phiBin(lo), phiBin(hi));
      }
    }
  }

 private:
  static constexpr std::uint32_t kPhiBins = 64;

  struct Layer {
    float rMin = std::numeric_limits<float>::max();
    float rMax = std::numeric_limits<float>::lowest();
    float zMin = std::numeric_limits<float>::max();
    float zMax = std::numeric_limits<float>::lowest();
    bool barrel = true;
    /// The layer's dense index
    std::uint32_t index = 0;
    /// Per azimuth bin: (z or r, azimuth, node)
    std::array<std::vector<std::tuple<float, float, std::uint32_t>>, kPhiBins>
        bins;
  };

  static std::uint32_t phiBin(const float phi) {
    const auto b =
        static_cast<std::int32_t>((phi + kPi) / (2.f * kPi) * kPhiBins);
    return static_cast<std::uint32_t>(
        std::clamp<std::int32_t>(b, 0, kPhiBins - 1));
  }

  /// @return The range in z (barrel) or r (endcap) of a layer that a dz/dr in
  ///         the range reaches from a position, with a small margin
  std::pair<float, float> keyRange(const Layer& layer,
                                   const detail::GbtsNodePosition& position,
                                   const float tauLo, const float tauHi) const {
    constexpr float kMargin = 1e-2f;
    const float ra = position.r;
    const float za = position.z;
    const float rLimit = ra - m_minDeltaR;
    float keyLo = std::numeric_limits<float>::max();
    float keyHi = std::numeric_limits<float>::lowest();
    if (layer.barrel) {
      // z = za - tau * (ra - r), bilinear in tau and r: extremes at corners
      for (const float t : {tauLo, tauHi}) {
        for (const float r : {layer.rMin, std::min(layer.rMax, rLimit)}) {
          const float z = za - t * (ra - r);
          keyLo = std::min(keyLo, z);
          keyHi = std::max(keyHi, z);
        }
      }
    } else if (tauLo > 0.f || tauHi < 0.f) {
      // r = ra - (za - z) / tau, monotonic in z and in tau of one sign
      for (const float t : {tauLo, tauHi}) {
        for (const float z : {layer.zMin, layer.zMax}) {
          const float r = ra - (za - z) / t;
          keyLo = std::min(keyLo, r);
          keyHi = std::max(keyHi, r);
        }
      }
      keyHi = std::min(keyHi, rLimit);
    } else {
      // a dz/dr range around 0: |za - z| <= max|tau| * (ra - r) bounds r by
      // ra less the distance in z from the node to the layer over max|tau|
      keyLo = std::numeric_limits<float>::lowest();
      const float dz = za < layer.zMin   ? layer.zMin - za
                       : za > layer.zMax ? za - layer.zMax
                                         : 0.f;
      const float maxAbsTau = std::max(std::abs(tauLo), std::abs(tauHi));
      if (maxAbsTau > 0.f) {
        keyHi = std::min(rLimit, ra - dz / maxAbsTau);
      } else if (dz <= 0.f) {
        keyHi = rLimit;
      }
    }
    return {keyLo - kMargin, keyHi + kMargin};
  }

  const detail::GbtsNodeView& m_nodeView;
  const LayerPairs& m_layerPairs;
  float m_minDeltaR;
  std::vector<Layer> m_layers;
};

/// Extends the strip graph into the pixel nodes
class PixelExtension {
 public:
  PixelExtension(const TripletGbtsGraphBuilder::Config& config,
                 const detail::GbtsNodeView& nodeView,
                 const PixelNodeIndex& pixels, const std::vector<Edge>& edges,
                 EdgeTable& edgeTable, std::vector<RawLink>& links)
      : m_cfg(config),
        m_positions(nodeView.positions),
        m_nodeView(nodeView),
        m_pixels(pixels),
        m_edges(edges),
        m_edgeTable(edgeTable),
        m_links(links),
        m_curvatureRange(edges.size(), {kNone, kNone}) {
    for (const auto& [outer, score, inner] : m_links) {
      widenCurvatureRange(inner, curvature(m_positions[m_edges[inner].n1],
                                           m_positions[m_edges[inner].n2],
                                           m_positions[m_edges[outer].n2]));
    }
  }

  /// The strip edges that start a triplet, then the pixel to strip edges made
  void run(const std::uint32_t nLayers, TripletGbtsGraphBuilder::Stats& stats) {
    std::vector<std::uint8_t> reachesPixels(nLayers, 0);
    for (std::uint32_t layer = 0; layer < nLayers; ++layer) {
      reachesPixels[layer] = m_pixels.reachedFrom(layer) ? 1 : 0;
    }

    const auto nStripEdges = static_cast<std::uint32_t>(m_edges.size());
    std::vector<std::uint32_t> pixelStripEdges;
    for (std::uint32_t e = 0; e < nStripEdges; ++e) {
      if (!std::isnan(m_curvatureRange[e].first) &&
          reachesPixels[m_nodeView.layers[m_edges[e].n1]] != 0) {
        stats.pixelStripLinks += extend(e, &pixelStripEdges);
      }
    }
    std::ranges::sort(pixelStripEdges);
    const auto [first, last] = std::ranges::unique(pixelStripEdges);
    pixelStripEdges.erase(first, last);
    for (const std::uint32_t e : pixelStripEdges) {
      stats.pixelPixelLinks += extend(e, nullptr);
    }
  }

 private:
  static constexpr float kNone = std::numeric_limits<float>::quiet_NaN();

  /// Take a triplet into the curvature range of its inner edge
  void widenCurvatureRange(const std::uint32_t edge, const float k) {
    if (edge >= m_curvatureRange.size()) {
      m_curvatureRange.resize(edge + 1, {kNone, kNone});
    }
    auto& [lo, hi] = m_curvatureRange[edge];
    if (std::isnan(lo)) {
      lo = hi = k;
    } else {
      lo = std::min(lo, k);
      hi = std::max(hi, k);
    }
  }

  /// Link an edge to the pixel nodes that make a matching triplet with it, the
  /// best curvature match first
  /// @param e The edge
  /// @param newEdges The new inner edges are added to it, if not null
  /// @return The number of links made
  std::uint32_t extend(const std::uint32_t e,
                       std::vector<std::uint32_t>* newEdges) {
    const std::uint32_t a = m_edges[e].n1;
    const detail::GbtsNodePosition& inner = m_positions[a];
    const detail::GbtsNodePosition& outer = m_positions[m_edges[e].n2];
    const auto [lo, hi] = m_curvatureRange[e];
    const float tauEdge = tau(inner, outer);
    const TripletGbtsGraphBuilder::PixelWindow& window =
        std::abs(std::asinh(tauEdge)) < m_cfg.pixelBarrelMaxAbsEta
            ? m_cfg.pixelWindowBarrel
            : m_cfg.pixelWindow;
    const float curvatureTolerance =
        m_cfg.pixelMaxDeltaCurvature +
        m_cfg.pixelMaxRelCurvature * std::max(std::abs(lo), std::abs(hi));
    const float tauTolerance =
        window.maxDeltaTau + window.maxRelDeltaTau * std::abs(tauEdge);

    // the curvature range with a margin for rounding
    const float margin =
        1e-4f * (std::max(std::abs(lo), std::abs(hi)) + curvatureTolerance) +
        1e-8f;
    const float curvatureLo = lo - curvatureTolerance - margin;
    const float curvatureHi = hi + curvatureTolerance + margin;
    const float edgeLength = std::hypot(outer.x - inner.x, outer.y - inner.y);

    m_candidates.clear();
    m_pixels.visitNear(
        a, tauEdge - tauTolerance, tauEdge + tauTolerance, window.phi,
        [&](const std::uint32_t p) {
          const detail::GbtsNodePosition& pixel = m_positions[p];
          // most nodes fail the curvature match: the same test first without
          // the square roots and the division, with a margin for rounding
          const float abX = inner.x - pixel.x;
          const float abY = inner.y - pixel.y;
          const float acX = outer.x - pixel.x;
          const float acY = outer.y - pixel.y;
          const float twiceCross = 2.f * (abX * acY - abY * acX);
          const float denominator =
              edgeLength *
              std::sqrt((abX * abX + abY * abY) * (acX * acX + acY * acY));
          if (twiceCross < curvatureLo * denominator ||
              twiceCross > curvatureHi * denominator) {
            return;
          }
          if (inner.r - pixel.r < m_cfg.pixelMinDeltaR ||
              std::abs(tau(pixel, inner) - tauEdge) > tauTolerance) {
            return;
          }
          const float k = curvature(pixel, inner, outer);
          if (k < lo - curvatureTolerance || k > hi + curvatureTolerance) {
            return;
          }
          m_candidates.emplace_back(std::abs(k - 0.5f * (lo + hi)), p);
        });
    std::ranges::sort(m_candidates);
    if (m_candidates.size() > m_cfg.pixelMaxPerEdge) {
      m_candidates.resize(m_cfg.pixelMaxPerEdge);
    }
    for (const auto& [score, p] : m_candidates) {
      const std::uint32_t newEdge = m_edgeTable.findOrAdd(p, a);
      m_links.emplace_back(e, score, newEdge);
      widenCurvatureRange(newEdge, curvature(m_positions[p], inner, outer));
      if (newEdges != nullptr) {
        newEdges->push_back(newEdge);
      }
    }
    return static_cast<std::uint32_t>(m_candidates.size());
  }

  const TripletGbtsGraphBuilder::Config& m_cfg;
  std::span<const detail::GbtsNodePosition> m_positions;
  const detail::GbtsNodeView& m_nodeView;
  const PixelNodeIndex& m_pixels;
  const std::vector<Edge>& m_edges;
  EdgeTable& m_edgeTable;
  std::vector<RawLink>& m_links;
  /// Per edge, the curvatures of the triplets it is the inner edge of
  std::vector<std::pair<float, float>> m_curvatureRange;
  /// (curvature mismatch, pixel node) of the edge being extended
  std::vector<std::pair<float, std::uint32_t>> m_candidates;
};

}  // namespace

detail::TripletGbtsGraph TripletGbtsGraphBuilder::buildTheGraph(
    const TripletGbtsNodes& nodes, const float bFieldInZ) const {
  Stats stats;
  detail::TripletGbtsGraph graph;
  std::vector<EdgeType>& edges = graph.edgeStorage;
  const std::uint32_t nNodes = nodes.size();
  const detail::GbtsNodeView nodeView = nodes.nodeView();
  const LayerPairs layerPairs(*m_geometry);

  // the strip nodes enter the search in node order: a grid bin sorts its space
  // points by radius, and space points of equal radius then keep this order
  std::vector<std::uint32_t> searchedNodes;
  searchedNodes.reserve(nNodes);
  for (std::uint32_t n = 0; n < nNodes; ++n) {
    if (nodeView.strip(n) != nullptr) {
      searchedNodes.push_back(n);
    }
  }

  // the triplets, as nodes
  std::vector<std::array<std::uint32_t, 3>> triplets;
  std::vector<float> tripletQuality;
  m_search->findTriplets({.positions = nodeView.positions,
                          .variances = nodes.variances(),
                          .strips = nodes.rawStrips(),
                          .stripIndex = nodes.stripIndices(),
                          .nodes = searchedNodes,
                          .offset = m_offset,
                          .layers = nodeView.layers,
                          .allowedPairs = layerPairs.allowed(),
                          .nLayers = layerPairs.nLayers()},
                         bFieldInZ, triplets, tripletQuality,
                         &stats.tripletsForwardCut);
  stats.triplets = static_cast<std::uint32_t>(triplets.size());

  // their edges, and one link per triplet
  EdgeTable edgeTable(triplets, edges);
  std::vector<RawLink> rawLinks;
  rawLinks.reserve(triplets.size() + triplets.size() / 4);
  for (std::size_t t = 0; t < triplets.size(); ++t) {
    rawLinks.emplace_back(edgeTable.outerEdge(t), -tripletQuality[t],
                          edgeTable.innerEdge(t));
  }

  const PixelNodeIndex pixels(nodeView, nNodes, layerPairs,
                              m_cfg.pixelMinDeltaR);
  if (!pixels.empty()) {
    PixelExtension(m_cfg, nodeView, pixels, edges, edgeTable, rawLinks)
        .run(layerPairs.nLayers(), stats);
  }

  // per outer edge the best links first; a link made twice counts once, and an
  // edge links to at most `maxInnerNeighbours` inner edges
  std::ranges::sort(rawLinks);
  std::vector<std::pair<std::uint32_t, std::uint32_t>> links;
  links.reserve(rawLinks.size());
  // the quality of the grid triplet of each link, none for a pixel extension
  // link
  std::vector<float> linkQuality;
  linkQuality.reserve(rawLinks.size());
  std::vector<std::uint32_t> taken;
  std::uint32_t currentOuter = std::numeric_limits<std::uint32_t>::max();
  for (const auto& [outer, score, inner] : rawLinks) {
    if (outer != currentOuter) {
      currentOuter = outer;
      taken.clear();
    }
    if (std::ranges::find(taken, inner) != taken.end()) {
      continue;
    }
    if (m_cfg.maxInnerNeighbours != 0 &&
        taken.size() >= m_cfg.maxInnerNeighbours) {
      ++stats.linksOverCap;
      continue;
    }
    taken.push_back(inner);
    links.emplace_back(outer, inner);
    linkQuality.push_back(nodeView.strip(edges[inner].n1) == nullptr
                              ? std::numeric_limits<float>::quiet_NaN()
                              : -score);
  }

  stats.edgesLeftOut = detail::orderOutsideIn(graph, links, linkQuality);
  stats.edges = static_cast<std::uint32_t>(graph.edgeStorage.size());
  stats.links = static_cast<std::uint32_t>(graph.neighbours.size());

  if (m_stats != nullptr) {
    *m_stats = stats;
  }
  return graph;
}

namespace detail {

namespace {
/// An edge not given a place yet
constexpr std::uint32_t kNoEdge = std::numeric_limits<std::uint32_t>::max();
}  // namespace

/// Hand the edges and their links to the graph, every edge before the edges it
/// links to. The order they were created in is kept where the links allow. The
/// edges in a loop, or reached only through one, are left out.
/// @param graph The graph, its edges in the order they were created
/// @param links The links as they were made, outer edge first
/// @param linkQuality Quality of each link, in the order of `links`; empty for
///        none
/// @return The number of edges left out
std::uint32_t orderOutsideIn(
    TripletGbtsGraph& graph,
    const std::vector<std::pair<std::uint32_t, std::uint32_t>>& links,
    std::span<const float> linkQuality) {
  std::vector<TripletGbtsEdge>& edges = graph.edgeStorage;
  const auto nEdges = static_cast<std::uint32_t>(edges.size());

  // the inner neighbours of each edge, in the order they were linked
  std::vector<std::uint32_t> offsets(nEdges + 1, 0);
  std::vector<std::uint32_t> nOuter(nEdges, 0);
  for (const auto& [outer, inner] : links) {
    ++offsets[outer + 1];
    ++nOuter[inner];
  }
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    offsets[e + 1] += offsets[e];
  }
  std::vector<std::uint32_t> inners(links.size());
  const bool withQuality = !linkQuality.empty();
  std::vector<float> qualities(withQuality ? links.size() : 0);
  std::vector<std::uint32_t> nextSlot(offsets.begin(), offsets.end() - 1);
  for (std::size_t l = 0; l < links.size(); ++l) {
    const auto& [outer, inner] = links[l];
    if (withQuality) {
      qualities[nextSlot[outer]] = linkQuality[l];
    }
    inners[nextSlot[outer]++] = inner;
  }

  // Already outside in, as it mostly is: nothing to reorder.
  if (std::ranges::all_of(
          links, [](const auto& link) { return link.first < link.second; })) {
    graph.neighbourOffsets = std::move(offsets);
    graph.neighbours = std::move(inners);
    graph.linkQuality = std::move(qualities);
    return 0;
  }

  // Place the earliest created edge whose outer edges are all placed.
  std::priority_queue<std::uint32_t, std::vector<std::uint32_t>, std::greater<>>
      ready;
  for (std::uint32_t e = 0; e < nEdges; ++e) {
    if (nOuter[e] == 0) {
      ready.push(e);
    }
  }
  std::vector<std::uint32_t> order;
  order.reserve(nEdges);
  std::vector<std::uint32_t> newIndex(nEdges, kNoEdge);
  while (!ready.empty()) {
    const std::uint32_t e = ready.top();
    ready.pop();
    newIndex[e] = static_cast<std::uint32_t>(order.size());
    order.push_back(e);
    for (std::uint32_t k = offsets[e]; k < offsets[e + 1]; ++k) {
      if (--nOuter[inners[k]] == 0) {
        ready.push(inners[k]);
      }
    }
  }

  std::vector<TripletGbtsEdge> ordered;
  ordered.reserve(order.size());
  graph.neighbourOffsets.assign(order.size() + 1, 0);
  graph.neighbours.clear();
  graph.neighbours.reserve(links.size());
  graph.linkQuality.clear();
  graph.linkQuality.reserve(qualities.size());
  for (std::uint32_t i = 0; i < order.size(); ++i) {
    const std::uint32_t e = order[i];
    ordered.push_back(edges[e]);
    for (std::uint32_t k = offsets[e]; k < offsets[e + 1]; ++k) {
      // an inner neighbour in a loop was never placed
      if (newIndex[inners[k]] != kNoEdge) {
        graph.neighbours.push_back(newIndex[inners[k]]);
        if (withQuality) {
          graph.linkQuality.push_back(qualities[k]);
        }
      }
    }
    graph.neighbourOffsets[i + 1] =
        static_cast<std::uint32_t>(graph.neighbours.size());
  }
  edges = std::move(ordered);

  return nEdges - static_cast<std::uint32_t>(order.size());
}

}  // namespace detail

}  // namespace Acts::Experimental
