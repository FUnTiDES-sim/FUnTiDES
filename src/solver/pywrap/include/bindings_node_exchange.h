#ifndef FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_NODE_EXCHANGE_H_
#define FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_NODE_EXCHANGE_H_

#include <pybind11/pybind11.h>

#include <KokkosExp_InterOp.hpp>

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
 * @brief Binds the device-side packing used to sum a nodal field across MPI ranks.
 *
 * Without unified memory, the host cannot read a device view. To sum a field at the nodes shared
 * with a neighbour rank, Python gathers the values at these nodes into a small device buffer,
 * copies the buffer to the host (kokkos.deep_copy), exchanges it, copies the received values back
 * and adds them with scatter_add_nodes. Only the buffers cross the bus, not the whole field.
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
}

}  // namespace solver

#endif  // FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_NODE_EXCHANGE_H_
