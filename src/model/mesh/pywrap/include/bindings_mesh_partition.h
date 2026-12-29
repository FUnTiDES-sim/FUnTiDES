#ifndef FUNTIDES_MODEL_MESH_PYWRAP_INCLUDE_BINDINGS_MESH_PARTITION_H_
#define FUNTIDES_MODEL_MESH_PYWRAP_INCLUDE_BINDINGS_MESH_PARTITION_H_

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <vector>

#include "mesh_partition.h"

namespace py = pybind11;

namespace model {

/// numpy copy of a vector of indices.
inline py::array_t<int> toNumpy(const std::vector<int>& v) {
  return py::array_t<int>(static_cast<py::ssize_t>(v.size()), v.data());
}

/**
 * @brief Registers MeshPartition, extract_partition() and corner_nodes() for ModelUnstructData<float, int>.
 *
 * corner_nodes() gives the element graph to a partitioner (METIS); extract_partition() builds the local
 * mesh of a rank from the result.
 */
inline void bind_mesh_partition(py::module_& m) {
  using Data = ModelUnstructData<float, int>;
  using Partition = parallel::MeshPartition<float, int>;

  py::class_<Partition>(m, "MeshPartition_f32_i32")
      .def_readonly("data", &Partition::data)
      .def_property_readonly("rank", [](const Partition& p) { return p.topology.myRank; })
      .def_property_readonly("size", [](const Partition& p) { return p.topology.numRanks; })
      .def_property_readonly("elements", [](const Partition& p) { return toNumpy(p.elements); })
      .def_property_readonly("nodes", [](const Partition& p) { return toNumpy(p.nodes); })
      .def_property_readonly("shared_nodes", [](const Partition& p) {
        py::dict shared;
        for (const auto& [neighbor, nodes] : p.topology.sharedNodes) shared[py::int_(neighbor)] = toNumpy(nodes);
        return shared;
      });

  m.def("extract_partition", &parallel::extractPartition<float, int>, py::arg("data"), py::arg("element_rank"),
        py::arg("rank"), py::arg("size"),
        "Local mesh of a rank and nodes shared with its neighbors, from the rank of each element.");

  m.def(
      "corner_nodes",
      [](const Data& data) {
        auto index = data.global_node_index_;
        if (index.need_sync_host()) index.sync_host();
        auto const nodes = index.view_host();
        int const p = data.order_, n = p + 1, n_corner = data.dim_ == 2 ? 4 : 8;
        // Vertices counterclockwise on each horizontal layer (VTK and Gmsh numbering)
        int const a[4] = {0, p, p, 0}, b[4] = {0, 0, p, p};
        py::array_t<int> out({static_cast<py::ssize_t>(data.n_element_), static_cast<py::ssize_t>(n_corner)});
        auto o = out.mutable_unchecked<2>();
        for (int e = 0; e < data.n_element_; ++e)
          for (int c = 0; c < n_corner; ++c) o(e, c) = nodes(e, a[c % 4] + n * b[c % 4] + (c < 4 ? 0 : p * n * n));
        return out;
      },
      py::arg("data"), "Global index of the vertices of each element, shape (n_element, 4 or 8), Gmsh numbering.");
}

}  // namespace model

#endif  // FUNTIDES_MODEL_MESH_PYWRAP_INCLUDE_BINDINGS_MESH_PARTITION_H_
