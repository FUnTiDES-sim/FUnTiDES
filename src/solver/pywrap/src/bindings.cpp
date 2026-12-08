#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "bindings_common.h"
#include "bindings_node_exchange.h"
#include "bindings_rhs.h"
#include "bindings_sem_enums.h"
#ifdef COMPILE_SEM
#include "bindings_sem_solver.h"
#include "bindings_wavefield.h"
#endif
#if defined(COMPILE_SEM) && defined(COMPILE_SEM_2D)
#include "bindings_sem2d_lts.h"
#endif
#ifdef COMPILE_DG
#include "bindings_dg_solver.h"
#include "bindings_dg_wavefield.h"
#endif
#ifdef COMPILE_DG_SEM
#include "bindings_dgsem_solver.h"
#include "bindings_dgsem_wavefield.h"
#endif
#ifdef COMPILE_DG_PADAPTIVE
#include "bindings_dgpadaptive_solver.h"
#include "bindings_dgpadaptive_wavefield.h"
#endif

namespace py = pybind11;

PYBIND11_MODULE(solver, m) {
  // Create submodule 'solver'
  m.attr("__name__") = "pyfuntides.solver";

  // Bind Enums
  solver::bind_all_sem_enums(m);

  // Bind RHS
  solver::bind_rhs_base(m);
  solver::bind_rhs_acoustic(m);
  solver::bind_rhs_elastic(m);
  solver::bind_rhs_acoustoelastic(m);

  // Bind the method-agnostic part: the Wavefield, Solver and DataStruct
  // interfaces every method derives from, and the factory every method is
  // built through. They live outside the per-method blocks, so the module
  // imports whatever method set is compiled in (including none).
  solver::bind_wavefield_base(m);
  solver::bind_data_struct(m);
  solver::bind_solver_base(m);
  solver::bind_solver_factory(m);

  // Device-side packing of the nodes shared between MPI ranks
  solver::bind_node_exchange(m);

#ifdef COMPILE_SEM
  // Bind Wavefield
  solver::bind_wavefield_acoustic(m);
  solver::bind_wavefield_elastic(m);
  solver::bind_wavefield_acoustoelastic(m);

  // Bind Data Structures
  solver::bind_acoustic_solver_data(m);
  solver::bind_elastic_solver_data(m);
  solver::bind_acoustoelastic_solver_data(m);
  solver::bind_field_sampler(m);
#endif

#if defined(COMPILE_SEM) && defined(COMPILE_SEM_2D)
  // 2-D acoustic SEM with two-level local time stepping (experimental)
  solver::bind_sem2d_local_time_step(m);
#endif

#ifdef COMPILE_DG
  // Bind DG
  solver::bind_dg_wavefield_acoustic(m);
  solver::bind_dg_acoustic_data(m);
#endif

#ifdef COMPILE_DG_SEM
  // Bind DG-SEM
  solver::bind_dgsem_wavefield_acoustic(m);
  solver::bind_dgsem_rhs_acoustic(m);
  solver::bind_dgsem_acoustic_data(m);
#endif

#ifdef COMPILE_DG_PADAPTIVE
  // Bind DG p-adaptive
  solver::bind_dgpadaptive_wavefield_acoustic(m);
  solver::bind_dgpadaptive_rhs_acoustic(m);
  solver::bind_dgpadaptive_acoustic_data(m);
#endif
}
