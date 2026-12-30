#ifndef FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_SEM2D_LTS_H_
#define FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_SEM2D_LTS_H_
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <KokkosExp_InterOp.hpp>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "sem_2d_local_time_step_plan.h"
#include "sem_enums.h"
#include "sem_solver_2d_local_time_step.h"
#include "sem_solver_data.h"

namespace py = pybind11;

namespace solver {

/// SEM2DLocalTimeStepPlan as a dict of scalars and NumPy arrays (copies).
inline py::dict sem2dLtsPlanToDict(const SEM2DLocalTimeStepPlan& plan) {
  auto ints = [](const std::vector<int>& v) {
    py::array_t<int> a(v.size());
    std::copy(v.begin(), v.end(), a.mutable_data());
    return a;
  };
  size_t const n = plan.element_steps.size();
  py::array_t<float> spacing(n), vp(n), estimate(n);
  for (size_t e = 0; e < n; ++e) {
    spacing.mutable_data()[e] = plan.element_steps[e].min_node_spacing;
    vp.mutable_data()[e] = plan.element_steps[e].max_vp;
    estimate.mutable_data()[e] = plan.element_steps[e].estimate;
  }
  py::dict d;
  d["cfl"] = plan.cfl;
  d["coarse_dt"] = plan.coarse_dt;
  d["fine_dt"] = plan.fine_dt;
  d["min_node_spacing"] = spacing;
  d["max_vp"] = vp;
  d["estimate"] = estimate;
  d["coarse_elements"] = ints(plan.coarse_elements);
  d["fine_elements"] = ints(plan.fine_elements);
  d["coarse_nodes"] = ints(plan.coarse_nodes);
  d["fine_nodes"] = ints(plan.fine_nodes);
  d["interface_nodes"] = ints(plan.interface_nodes);
  d["fine_support_elements"] = ints(plan.fine_support_elements);
  return d;
}

/**
 * @brief Binds one instance of SEMsolver2DLocalTimeStep as a subclass of Solver.
 *
 * create_local_time_step_solver_2d() returns a std::shared_ptr<Solver>; pybind11 resolves it
 * to the registered concrete class, so the Solver methods (compute_fe_init, compute_one_step,
 * get_mass_matrix, ...) and the LTS methods below are both available.
 */
template <int ORDER, bool IS_MODEL_ON_NODES>
void bind_sem2d_lts_class(py::module_& m) {
  using T = SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>;
  using PyView = Kokkos::Experimental::python_view_type_t<vectorReal>;
  std::string const name =
      "SEMsolver2DLocalTimeStep_Q" + std::to_string(ORDER) + (IS_MODEL_ON_NODES ? "_onnodes" : "_onelements");
  py::class_<T, Solver, std::shared_ptr<T>>(m, name.c_str(),
                                            "Two-level (2:1) LF-LTS acoustic SEM 2-D solver (experimental). Call "
                                            "compute_fe_init(model), then configure_local_time_step(dt, cfl, nu); "
                                            "compute_one_step(dt, n, data) advances one macro step dt. Source time "
                                            "functions are sampled at the fine step dt/2 (sample 2n = time n dt).")
      .def_property_readonly("order", [](const T&) { return ORDER; })
      .def_property_readonly("model_on_nodes", [](const T&) { return IS_MODEL_ON_NODES; })
      .def("configure_local_time_step", &T::configureLocalTimeStep, py::arg("coarse_dt"), py::arg("cfl") = 0.3f,
           py::arg("nu") = 0.01f, py::arg("extra_fine_nodes") = std::vector<int>(),
           "Fix the macro step and build the fine/coarse partition: elements whose estimate "
           "cfl * min GLL spacing / vp is below coarse_dt advance at coarse_dt / 2. nu in [0, 0.5]. "
           "extra_fine_nodes: on a part of a distributed mesh, the shared nodes that are fine on another rank.")
      .def(
          "compute_uncorrected_forces",
          [](T& self, float dt, int time_sample, Solver::DataStruct& data) {
            self.computeUncorrectedForces(dt, time_sample, data);
          },
          py::arg("dt"), py::arg("time_sample"), py::arg("data"),
          "compute_forces in two parts, for a mesh distributed over MPI ranks. First part: get_force_vector() becomes "
          "R = K u - F_n; sum it over the ranks.")
      .def(
          "compute_fine_correction",
          [](T& self, int time_sample, Solver::DataStruct& data, PyView correction) {
            self.computeFineCorrection(time_sample, data, correction);
          },
          py::arg("time_sample"), py::arg("data"), py::arg("correction"),
          "Second part: correction = -a dt^2 K P M^-1 R and fine source samples (overwritten); sum it over the ranks.")
      .def(
          "add_fine_correction", [](T& self, PyView correction) { self.addFineCorrection(correction); },
          py::arg("correction"), "Force vector += correction, then call update_solution_forward.")
      .def("set_precomputed_support_metric", &T::setPrecomputedSupportMetric, py::arg("enabled"))
      .def(
          "get_local_time_step_plan", [](const T& self) { return sem2dLtsPlanToDict(self.getLocalTimeStepPlan()); },
          "Partition of the configured macro step (dict of NumPy arrays).")
      .def(
          "apply_stiffness", [](T& self, PyView field, PyView result) { self.applyStiffness(field, result); },
          py::arg("field"), py::arg("result"), "result = K field (free-surface rows and columns projected out).")
      .def(
          "apply_fine_support_stiffness",
          [](T& self, PyView field, PyView result) { self.applyFineSupportStiffness(field, result); }, py::arg("field"),
          py::arg("result"))
      .def(
          "apply_effective_stiffness",
          [](T& self, PyView field, PyView result) { self.applyEffectiveStiffness(field, result); }, py::arg("field"),
          py::arg("result"), "result = B field, B = K - a dt^2 K P M^-1 K.")
      .def(
          "initialize_previous_field",
          [](T& self, SEMsolverDataAcoustic& data, std::optional<PyView> velocity) {
            self.initializePreviousField(data, velocity ? vectorReal(*velocity) : vectorReal());
          },
          py::arg("data"), py::arg("velocity") = py::none(),
          "Previous field at t = -dt from the current field and an optional initial velocity "
          "(source-free start). A run driven by sources starts from rest and needs no call.")
      .def(
          "discrete_energy", [](T& self, const SEMsolverDataAcoustic& data) { return self.discreteEnergy(data); },
          py::arg("data"), "Modified discrete energy (sources not included).");
}

template <int ORDER>
void bind_sem2d_lts_order(py::module_& m) {
  bind_sem2d_lts_class<ORDER, false>(m);
  bind_sem2d_lts_class<ORDER, true>(m);
}

template <int ORDER>
std::shared_ptr<Solver> make_sem2d_lts(bool on_nodes) {
  if (on_nodes) return std::make_shared<SEMsolver2DLocalTimeStep<ORDER, true>>();
  return std::make_shared<SEMsolver2DLocalTimeStep<ORDER, false>>();
}

/// LTS classes, their factory and the stand-alone partition diagnostic.
inline void bind_sem2d_local_time_step(py::module_& m) {
#if MAX_SOLVER_ACOUSTIC_ORDER >= 1
  bind_sem2d_lts_order<1>(m);
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 2
  bind_sem2d_lts_order<2>(m);
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 3
  bind_sem2d_lts_order<3>(m);
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 4
  bind_sem2d_lts_order<4>(m);
#endif
  m.def(
      "create_local_time_step_solver_2d",
      [](int order, utils::enums::modelLocationType model_location) -> std::shared_ptr<Solver> {
        bool const on_nodes = model_location == utils::enums::modelLocationType::kOnNodes;
        switch (order) {
#if MAX_SOLVER_ACOUSTIC_ORDER >= 1
          case 1:
            return make_sem2d_lts<1>(on_nodes);
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 2
          case 2:
            return make_sem2d_lts<2>(on_nodes);
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 3
          case 3:
            return make_sem2d_lts<3>(on_nodes);
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 4
          case 4:
            return make_sem2d_lts<4>(on_nodes);
#endif
          default:
            throw std::invalid_argument("create_local_time_step_solver_2d: order " + std::to_string(order) +
                                        " not compiled (MAX_SOLVER_ACOUSTIC_ORDER)");
        }
      },
      py::arg("order"), py::arg("model_location") = utils::enums::modelLocationType::kOnElements,
      "Acoustic SEM 2-D solver with two-level local time stepping (SEMsolver2DLocalTimeStep).");
  m.def(
      "build_sem2d_local_time_step_plan",
      [](const model::ModelUnstruct<float, int>& mesh, float cfl, float coarse_dt) {
        return sem2dLtsPlanToDict(buildSEM2DLocalTimeStepPlan(mesh, cfl, coarse_dt));
      },
      py::arg("model"), py::arg("cfl"), py::arg("coarse_dt"),
      "Partition diagnostic without a solver: per-element estimates cfl * min GLL spacing / max vp "
      "and the fine/coarse lists for coarse_dt (dict of NumPy arrays). With cfl = 1 and a tiny "
      "coarse_dt, 'estimate' is min spacing / vp.");
}

}  // namespace solver
#endif  // FUNTIDES_SOLVER_PYWRAP_INCLUDE_BINDINGS_SEM2D_LTS_H_
