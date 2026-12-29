#ifndef FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_NODE_EXCHANGE_H_
#define FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_NODE_EXCHANGE_H_

#include <pybind11/pybind11.h>

#include <KokkosExp_InterOp.hpp>

#include <cstdint>
#include <stdexcept>

#include "data_type_kokkos.h"

namespace py = pybind11;

namespace solver {

/// View types as exchanged with Python (the types pykokkos registers).
using PyVectorReal = Kokkos::Experimental::python_view_type_t<vectorReal>;
using PyVectorInt = Kokkos::Experimental::python_view_type_t<vectorInt>;

/// Copies field(nodes(i)) into values(i), on the device.
struct GatherNodesFunctor {
  vectorReal field;
  vectorInt nodes;
  vectorReal values;
  KOKKOS_INLINE_FUNCTION void operator()(const int i) const { values(i) = field(nodes(i)); }
};

/// Adds values(i) to field(nodes(i)), on the device. The node indices must be distinct.
struct ScatterAddNodesFunctor {
  vectorReal field;
  vectorInt nodes;
  vectorReal values;
  KOKKOS_INLINE_FUNCTION void operator()(const int i) const { field(nodes(i)) += values(i); }
};

/**
 * @brief Replaces field(nodes(i)) by the sum of the parts of all the ranks holding this node, on the device.
 *
 * The parts of node i are listed in entries offsets(i) to offsets(i + 1) - 1 of sources: an index into
 * received, or -1 for the value of this rank. They are added in the order of the list: with the same
 * order on every rank, the copies of a node hold the same float value.
 */
struct SumSharedNodesFunctor {
  vectorReal field;
  vectorInt nodes;
  vectorInt offsets;
  vectorInt sources;
  vectorReal received;
  KOKKOS_INLINE_FUNCTION void operator()(const int i) const {
    auto const own = field(nodes(i));
    typename vectorReal::non_const_value_type total = 0;
    for (int k = offsets(i); k < offsets(i + 1); ++k) total += sources(k) < 0 ? own : received(sources(k));
    field(nodes(i)) = total;
  }
};

/**
 * @brief Binds the device-side packing used to sum a nodal field across MPI ranks.
 *
 * Without unified memory, the host cannot read a device view. To sum a field at the nodes shared
 * with a neighbour rank, Python gathers the values at these nodes into a small device buffer and
 * exchanges it, then sum_shared_nodes (or scatter_add_nodes) adds the received values. The buffers
 * are copied through the host (kokkos.deep_copy), or given to a CUDA-aware MPI by their address
 * (data_address): nothing then goes through the host.
 */
inline void bind_node_exchange(py::module_& m) {
  m.def(
      "gather_nodes",
      [](const PyVectorReal& field, const PyVectorInt& nodes, PyVectorReal& values) {
        if (values.extent(0) != nodes.extent(0)) {
          throw std::invalid_argument("gather_nodes: values and nodes must have the same size");
        }
        Kokkos::parallel_for("gather_nodes", nodes.extent(0), GatherNodesFunctor{field, nodes, values});
        Kokkos::fence();
      },
      py::arg("field"), py::arg("nodes"), py::arg("values"),
      "values[i] = field[nodes[i]], computed on the device (all views in the device memory space).");
  m.def(
      "scatter_add_nodes",
      [](PyVectorReal& field, const PyVectorInt& nodes, const PyVectorReal& values) {
        if (values.extent(0) != nodes.extent(0)) {
          throw std::invalid_argument("scatter_add_nodes: values and nodes must have the same size");
        }
        Kokkos::parallel_for("scatter_add_nodes", nodes.extent(0), ScatterAddNodesFunctor{field, nodes, values});
        Kokkos::fence();
      },
      py::arg("field"), py::arg("nodes"), py::arg("values"),
      "field[nodes[i]] += values[i], computed on the device. The node indices must be distinct.");
  m.def(
      "sum_shared_nodes",
      [](PyVectorReal& field, const PyVectorInt& nodes, const PyVectorInt& offsets, const PyVectorInt& sources,
         const PyVectorReal& received) {
        if (offsets.extent(0) != nodes.extent(0) + 1) {
          throw std::invalid_argument("sum_shared_nodes: offsets must have one more entry than nodes");
        }
        Kokkos::parallel_for("sum_shared_nodes", nodes.extent(0),
                             SumSharedNodesFunctor{field, nodes, offsets, sources, received});
        Kokkos::fence();
      },
      py::arg("field"), py::arg("nodes"), py::arg("offsets"), py::arg("sources"), py::arg("received"),
      "field[nodes[i]] = sum over k in [offsets[i], offsets[i+1]) of received[sources[k]], or of the present value "
      "of the field where sources[k] < 0; added in this order, on the device. The node indices must be distinct.");
  m.def(
      "data_address", [](const PyVectorReal& view) { return reinterpret_cast<std::uintptr_t>(view.data()); },
      py::arg("view"), "Address of the first value, in the memory space of the view: device memory on a GPU build.");
}

}  // namespace solver

#endif  // FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_NODE_EXCHANGE_H_
