#include <gtest/gtest.h>

#include <map>
#include <set>
#include <stdexcept>
#include <vector>

#include "mesh_partition.h"

namespace {

using Data = model::ModelUnstructData<float, int>;

/// Order-2 grid of nx x ny x nz unit elements (2-D in the (x, z) plane if ny = 0), vp = 1000 + element.
Data grid(int nx, int ny, int nz) {
  constexpr int p = 2, n = p + 1;
  bool const flat = ny == 0;
  int const mx = nx * p + 1, my = flat ? 1 : ny * p + 1, mz = nz * p + 1;
  Data d;
  d.order_ = p;
  d.dim_ = flat ? 2 : 3;
  d.n_element_ = nx * (flat ? 1 : ny) * nz;
  d.n_node_ = mx * my * mz;
  d.lx_ = nx;
  d.ly_ = ny;
  d.lz_ = nz;
  d.isModelOnNodes_ = false;
  d.isElastic_ = false;
  d.global_node_index_ = allocateArray2D<dualArrayInt>(d.n_element_, flat ? n * n : n * n * n, "nodes");
  d.nodes_coords_x_ = allocateVector<dualVectorReal>(d.n_node_, "x");
  d.nodes_coords_y_ = allocateVector<dualVectorReal>(d.n_node_, "y");
  d.nodes_coords_z_ = allocateVector<dualVectorReal>(d.n_node_, "z");
  d.boundaries_t_ = allocateVector<dualVectorInt>(d.n_node_, "flags");
  d.model_vp_element_ = allocateVector<dualVectorReal>(d.n_element_, "vp");
  for (int k = 0; k < mz; ++k)
    for (int j = 0; j < my; ++j)
      for (int i = 0; i < mx; ++i) {
        int const id = i + mx * (j + my * k);
        d.nodes_coords_x_.view_host()(id) = 0.5f * i;
        d.nodes_coords_y_.view_host()(id) = 0.5f * j;
        d.nodes_coords_z_.view_host()(id) = 0.5f * k;
        bool const edge = i == 0 || i == mx - 1 || k == 0 || k == mz - 1 || (!flat && (j == 0 || j == my - 1));
        d.boundaries_t_.view_host()(id) = edge ? model::BoundaryFlag::Damping : model::BoundaryFlag::InteriorNode;
      }
  int e = 0;
  for (int ez = 0; ez < nz; ++ez)
    for (int ey = 0; ey < (flat ? 1 : ny); ++ey)
      for (int ex = 0; ex < nx; ++ex, ++e) {
        d.model_vp_element_.view_host()(e) = 1000.0f + e;
        int q = 0;
        for (int k = 0; k < n; ++k)
          for (int j = 0; j < (flat ? 1 : n); ++j)
            for (int i = 0; i < n; ++i)
              d.global_node_index_.view_host()(e, q++) = ex * p + i + mx * (ey * p + j + my * (ez * p + k));
      }
  for (auto* v : {&d.nodes_coords_x_, &d.nodes_coords_y_, &d.nodes_coords_z_, &d.model_vp_element_}) v->modify_host();
  d.global_node_index_.modify_host();
  d.boundaries_t_.modify_host();
  return d;
}

/// Checks every part against the global mesh, and that summing over the shared nodes assembles it.
void checkParts(const Data& g, const std::vector<int>& owner, int size) {
  int const n_points = g.global_node_index_.extent(1);
  std::vector<parallel::MeshPartition<float, int>> parts;
  for (int r = 0; r < size; ++r) parts.push_back(parallel::extractPartition(g, owner, r, size));

  std::vector<int> expected(g.n_node_, 0);  // number of elements touching each node
  for (int e = 0; e < g.n_element_; ++e)
    for (int q = 0; q < n_points; ++q) ++expected[g.global_node_index_.view_host()(e, q)];

  std::set<int> seen;
  std::vector<std::vector<int>> local(size);
  for (int r = 0; r < size; ++r) {
    auto const& p = parts[r];
    ASSERT_EQ(p.data.n_element_, static_cast<int>(p.elements.size()));
    ASSERT_EQ(p.data.n_node_, static_cast<int>(p.nodes.size()));
    local[r].assign(p.nodes.size(), 0);
    for (int e = 0; e < p.data.n_element_; ++e) {
      EXPECT_EQ(owner[p.elements[e]], r);
      EXPECT_TRUE(seen.insert(p.elements[e]).second);
      EXPECT_EQ(p.data.model_vp_element_.view_host()(e), g.model_vp_element_.view_host()(p.elements[e]));
      for (int q = 0; q < n_points; ++q) {
        int const n = p.data.global_node_index_.view_host()(e, q);
        EXPECT_EQ(p.nodes[n], g.global_node_index_.view_host()(p.elements[e], q));
        ++local[r][n];
      }
    }
    for (int n = 0; n < p.data.n_node_; ++n) {
      EXPECT_EQ(p.data.nodes_coords_x_.view_host()(n), g.nodes_coords_x_.view_host()(p.nodes[n]));
      EXPECT_EQ(p.data.nodes_coords_z_.view_host()(n), g.nodes_coords_z_.view_host()(p.nodes[n]));
      EXPECT_EQ(p.data.boundaries_t_.view_host()(n), g.boundaries_t_.view_host()(p.nodes[n]));
    }
  }
  EXPECT_EQ(static_cast<int>(seen.size()), g.n_element_);

  for (int r = 0; r < size; ++r) {
    auto sum = local[r];
    for (auto const& [s, mine] : parts[r].topology.sharedNodes) {
      ASSERT_NE(s, r);
      auto const& theirs = parts[s].topology.sharedNodes.at(r);
      ASSERT_EQ(mine.size(), theirs.size());
      for (size_t i = 0; i < mine.size(); ++i) {
        EXPECT_EQ(parts[r].nodes[mine[i]], parts[s].nodes[theirs[i]]);  // same node, same order
        sum[mine[i]] += local[s][theirs[i]];
      }
    }
    for (size_t n = 0; n < sum.size(); ++n) EXPECT_EQ(sum[n], expected[parts[r].nodes[n]]);
  }
}

/// Number of faces classified as domain boundary (free function: nvcc rejects a device lambda in a TEST body).
int countBoundaryFaces(const model::ModelUnstruct<float, int>& mesh) {
  int count = 0;
  Kokkos::parallel_reduce(
      "count boundary faces", mesh.getNumberOfFaces(),
      KOKKOS_LAMBDA(const int f, int& sum) { sum += mesh.isBoundaryFace(f) ? 1 : 0; }, count);
  return count;
}

TEST(MeshPartition, QuadrantsShareTheirCorner2D) {
  auto g = grid(4, 0, 4);
  std::vector<int> owner(16);
  for (int e = 0; e < 16; ++e) owner[e] = (e % 4) / 2 + 2 * (e / 8);
  checkParts(g, owner, 4);
  auto p = parallel::extractPartition(g, owner, 0, 4);
  ASSERT_EQ(p.topology.sharedNodes.size(), 3u);
  EXPECT_EQ(p.topology.sharedNodes.at(1).size(), 5u);
  EXPECT_EQ(p.topology.sharedNodes.at(3).size(), 1u);  // diagonal neighbor
}

TEST(MeshPartition, OctantsShareTheirCorner3D) {
  auto g = grid(4, 4, 4);
  std::vector<int> owner(64);
  for (int e = 0; e < 64; ++e) owner[e] = (e % 4) / 2 + 2 * ((e / 4 % 4) / 2) + 4 * (e / 32);
  checkParts(g, owner, 8);
  auto p = parallel::extractPartition(g, owner, 0, 8);
  ASSERT_EQ(p.topology.sharedNodes.size(), 7u);
  EXPECT_EQ(p.topology.sharedNodes.at(1).size(), 25u);  // face
  EXPECT_EQ(p.topology.sharedNodes.at(3).size(), 5u);   // edge
  EXPECT_EQ(p.topology.sharedNodes.at(7).size(), 1u);   // vertex
}

TEST(MeshPartition, ScatteredElements) {
  auto g = grid(5, 3, 4);
  std::vector<int> owner(60);
  for (int e = 0; e < 60; ++e) owner[e] = (e * 7 + e / 5) % 3;
  checkParts(g, owner, 3);
}

TEST(MeshPartition, InterfaceIsNotADomainBoundary) {
  auto g = grid(2, 2, 2);
  auto p = parallel::extractPartition(g, {0, 1, 0, 1, 0, 1, 0, 1}, 0, 2);
  model::ModelUnstruct<float, int> mesh(p.data);
  mesh.buildFaceConnectivity();
  int const boundary = countBoundaryFaces(mesh);
  // 1 x 2 x 2 elements: 20 faces, 16 external ones, 4 of them on the interface
  EXPECT_EQ(mesh.getNumberOfFaces(), 20);
  EXPECT_EQ(boundary, 12);
}

TEST(MeshPartition, SingleRankIsTheWholeMesh) {
  auto g = grid(3, 0, 2);
  auto p = parallel::extractPartition(g, std::vector<int>(6, 0), 0, 1);
  EXPECT_EQ(p.data.n_node_, g.n_node_);
  EXPECT_FALSE(p.topology.isDistributed());
  EXPECT_TRUE(p.topology.sharedNodes.empty());
}

TEST(MeshPartition, RejectsInvalidAssignments) {
  auto g = grid(2, 0, 1);
  EXPECT_THROW(parallel::extractPartition(g, {0, 1}, 2, 2), std::invalid_argument);
  EXPECT_THROW(parallel::extractPartition(g, {0}, 0, 2), std::invalid_argument);
  EXPECT_THROW(parallel::extractPartition(g, {0, 5}, 0, 2), std::invalid_argument);
  EXPECT_THROW(parallel::extractPartition(g, {0, 0}, 0, 2), std::invalid_argument);  // rank 1 is empty
}

}  // namespace
