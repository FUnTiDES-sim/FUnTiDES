#ifndef FUNTIDES_PARALLEL_INCLUDE_MESH_PARTITION_H_
#define FUNTIDES_PARALLEL_INCLUDE_MESH_PARTITION_H_

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

#include "data_type.h"
#include "model_unstruct.h"
#include "parallel_topology.h"

namespace parallel {

/**
 * @brief Part of an unstructured mesh owned by one rank, for a node-assembled (SEM) solver.
 */
template <typename FloatType, typename ScalarType>
struct MeshPartition {
  model::ModelUnstructData<FloatType, ScalarType> data;  ///< Local mesh, local node and element numbering.
  ParallelTopology topology;                             ///< Neighbor ranks and local indices of the shared nodes.
  std::vector<int> elements;                             ///< Global index of each local element, ascending.
  std::vector<int> nodes;                                ///< Global index of each local node, ascending.
};

namespace detail {

/// Entries @p ids of a per-node or per-element array, or an empty array if @p global is empty.
template <typename DualView>
DualView select(DualView global, const std::vector<int>& ids, const char* name) {
  if (global.extent(0) == 0) return DualView();
  if (global.need_sync_host()) global.sync_host();
  auto local = allocateVector<DualView>(static_cast<int>(ids.size()), name);
  auto from = global.view_host();
  auto to = local.view_host();
  for (size_t i = 0; i < ids.size(); ++i) to(i) = from(ids[i]);
  local.modify_host();
  return local;
}

}  // namespace detail

/**
 * @brief Extracts the part of a mesh owned by one rank, for any assignment of the elements to the ranks.
 *
 * The assignment typically comes from a graph partitioner (METIS); the parts can have any shape and
 * any number of neighbors, in 2-D and in 3-D. No element is duplicated. A node belongs to every rank
 * owning one of its elements: the assembled vectors (forces, mass, damping) have to be summed over
 * these ranks, which BoundarySynchronizer does from the returned topology.
 *
 * The nodes are matched by their index in the global mesh, not by their coordinates. The local nodes
 * are numbered in ascending global order, so two neighbor ranks list their shared nodes in the same order.
 *
 * The boundary flags are those of the global mesh: the interfaces between parts keep interior nodes and
 * are not taken for domain boundaries. The domain origin and lengths are also those of the global mesh.
 *
 * Host only, no communication: every rank calls it with the same global mesh and assignment.
 *
 * @param[in] global Whole mesh. Its face connectivity is not used; build that of the local mesh.
 * @param[in] element_rank Rank owning each element of the global mesh.
 * @param[in] rank Rank of the part to extract, in [0, size).
 * @param[in] size Number of ranks.
 * @throws std::invalid_argument on an invalid rank or assignment, if a rank owns no element, or if the
 *         mesh holds elasticity tensors (compute them on the local mesh).
 */
template <typename FloatType, typename ScalarType>
MeshPartition<FloatType, ScalarType> extractPartition(const model::ModelUnstructData<FloatType, ScalarType>& global,
                                                      const std::vector<int>& element_rank, int rank, int size) {
  if (size < 1 || rank < 0 || rank >= size) {
    throw std::invalid_argument("extractPartition: invalid rank " + std::to_string(rank) + " for " +
                                std::to_string(size) + " ranks");
  }
  int const n_element = static_cast<int>(global.n_element_);
  int const n_node = static_cast<int>(global.n_node_);
  if (static_cast<int>(element_rank.size()) != n_element) {
    throw std::invalid_argument("extractPartition: " + std::to_string(element_rank.size()) + " ranks given for " +
                                std::to_string(n_element) + " elements");
  }
  if (global.model_C_tensor_element_.extent(0) != 0) {
    throw std::invalid_argument("extractPartition: compute the elasticity tensors on the local mesh");
  }

  MeshPartition<FloatType, ScalarType> part;
  std::vector<int> count(size, 0);
  for (int e = 0; e < n_element; ++e) {
    int const r = element_rank[e];
    if (r < 0 || r >= size) {
      throw std::invalid_argument("extractPartition: element " + std::to_string(e) + " has rank " + std::to_string(r));
    }
    ++count[r];
    if (r == rank) part.elements.push_back(e);
  }
  for (int r = 0; r < size; ++r) {
    if (count[r] == 0) throw std::invalid_argument("extractPartition: rank " + std::to_string(r) + " owns no element");
  }

  auto node_index = global.global_node_index_;
  if (node_index.need_sync_host()) node_index.sync_host();
  auto const global_nodes = node_index.view_host();
  int const n_points = static_cast<int>(global_nodes.extent(1));

  std::vector<int> local_of(n_node, -1);
  for (int e : part.elements)
    for (int q = 0; q < n_points; ++q) local_of[global_nodes(e, q)] = 0;
  for (int n = 0; n < n_node; ++n) {
    if (local_of[n] < 0) continue;
    local_of[n] = static_cast<int>(part.nodes.size());
    part.nodes.push_back(n);
  }

  part.topology.myRank = rank;
  part.topology.numRanks = size;
  for (int e = 0; e < n_element; ++e) {
    if (element_rank[e] == rank) continue;
    for (int q = 0; q < n_points; ++q) {
      int const n = local_of[global_nodes(e, q)];
      if (n >= 0) part.topology.sharedNodes[element_rank[e]].push_back(n);
    }
  }
  for (auto& [neighbor, nodes] : part.topology.sharedNodes) {
    std::sort(nodes.begin(), nodes.end());
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
  }

  auto& d = part.data;
  d.origin_x_ = global.origin_x_;
  d.origin_y_ = global.origin_y_;
  d.origin_z_ = global.origin_z_;
  d.ox_ = global.ox_;
  d.oy_ = global.oy_;
  d.oz_ = global.oz_;
  d.lx_ = global.lx_;
  d.ly_ = global.ly_;
  d.lz_ = global.lz_;
  d.order_ = global.order_;
  d.dim_ = global.dim_;
  d.isModelOnNodes_ = global.isModelOnNodes_;
  d.isElastic_ = global.isElastic_;
  d.n_element_ = static_cast<ScalarType>(part.elements.size());
  d.n_node_ = static_cast<ScalarType>(part.nodes.size());

  d.global_node_index_ =
      allocateArray2D<dualArrayInt>(static_cast<int>(d.n_element_), n_points, "partition connectivity");
  auto local_nodes = d.global_node_index_.view_host();
  for (size_t e = 0; e < part.elements.size(); ++e)
    for (int q = 0; q < n_points; ++q) local_nodes(e, q) = local_of[global_nodes(part.elements[e], q)];
  d.global_node_index_.modify_host();

  auto node = [&](auto const& v) { return detail::select(v, part.nodes, "partition node array"); };
  auto element = [&](auto const& v) { return detail::select(v, part.elements, "partition element array"); };
  d.nodes_coords_x_ = node(global.nodes_coords_x_);
  d.nodes_coords_y_ = node(global.nodes_coords_y_);
  d.nodes_coords_z_ = node(global.nodes_coords_z_);
  d.boundaries_t_ = node(global.boundaries_t_);
  d.model_vp_node_ = node(global.model_vp_node_);
  d.model_rho_node_ = node(global.model_rho_node_);
  d.model_vs_node_ = node(global.model_vs_node_);
  d.model_qp_node_ = node(global.model_qp_node_);
  d.model_qs_node_ = node(global.model_qs_node_);
  d.model_delta_node_ = node(global.model_delta_node_);
  d.model_epsilon_node_ = node(global.model_epsilon_node_);
  d.model_gamma_node_ = node(global.model_gamma_node_);
  d.model_theta_node_ = node(global.model_theta_node_);
  d.model_phi_node_ = node(global.model_phi_node_);
  d.model_vp_element_ = element(global.model_vp_element_);
  d.model_rho_element_ = element(global.model_rho_element_);
  d.model_vs_element_ = element(global.model_vs_element_);
  d.model_qp_element_ = element(global.model_qp_element_);
  d.model_qs_element_ = element(global.model_qs_element_);
  d.model_delta_element_ = element(global.model_delta_element_);
  d.model_epsilon_element_ = element(global.model_epsilon_element_);
  d.model_gamma_element_ = element(global.model_gamma_element_);
  d.model_theta_element_ = element(global.model_theta_element_);
  d.model_phi_element_ = element(global.model_phi_element_);
  return part;
}

}  // namespace parallel
#endif  // FUNTIDES_PARALLEL_INCLUDE_MESH_PARTITION_H_
