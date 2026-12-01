#include "solver_factory.h"

#include <Integrals.h>
#include <model_struct.h>
#include <model_unstruct.h>

#ifdef COMPILE_SEM
#include "sem_solver.h"
#ifdef COMPILE_ACOUSTOELASTIC
#include "sem_solver_acoustoelastic.h"
#endif
#endif
#ifdef COMPILE_DG
#include "dg_solver.h"
#endif
#ifdef COMPILE_DG_SEM
#include "dgsem_solver.h"
#endif
#ifdef COMPILE_DG_PADAPTIVE
#include "dg_padaptive_solver.h"
#endif

namespace solver {
namespace solver_factory {

/**
 * @brief Maps a runtime polynomial order to a compile-time one.
 *
 * Tries CurrentOrder, then CurrentOrder - 1, down to 1.
 *
 * @tparam CurrentOrder Highest order tried first; must be at least 1.
 * @param[in] order Runtime polynomial order.
 * @param[in] func Callable taking a std::integral_constant<int, ORDER> and returning a solver.
 * @return The solver built by func for the matching order.
 * @throws std::runtime_error If order is not in [1, CurrentOrder].
 */
template <int CurrentOrder, typename FUNC>
std::unique_ptr<Solver> orderDispatch(int const order, FUNC&& func) {
  if (order == CurrentOrder) {
    return func(std::integral_constant<int, CurrentOrder>{});
  }

  if constexpr (CurrentOrder > 1) {
    return orderDispatch<CurrentOrder - 1>(order, std::forward<FUNC>(func));
  } else {
    throw std::runtime_error("Unsupported polynomial order: " + std::to_string(order));
  }
}

/**
 * @brief Dispatches a runtime order to a compile-time one from a list of supported orders.
 *
 * @tparam Orders List of supported orders.
 * @param[in] order Runtime polynomial order.
 * @param[in] func Callable taking a std::integral_constant<int, ORDER> and returning a solver.
 * @return The solver built by func for the matching order.
 * @throws std::runtime_error If order is not in the list of supported orders.
 */
template <int... Orders, typename FUNC>
std::unique_ptr<Solver> orderDispatchList(int const order, FUNC&& func) {
  std::unique_ptr<Solver> result = nullptr;
  ((order == Orders ? (void)(result = func(std::integral_constant<int, Orders>{})) : void()), ...);
  if (!result) {
    throw std::runtime_error("Not compiled for order: " + std::to_string(order));
  }
  return result;
}

// ============================================================================
// SEM solver (acoustic, elastic or acousto-elastic)
// ============================================================================
#ifdef COMPILE_SEM

/**
 * @brief Creates a SEM-type solver of physics PHYSIC for one mesh type.
 *
 * @tparam MeshT Mesh type; structured meshes carry the polynomial order as a
 *         template argument, unstructured meshes do not.
 */
template <auto ImplTag, utils::enums::physicType PHYSIC, int ORDER, typename MeshT>
std::unique_ptr<Solver> makeSemSolverForMesh(bool isModelOnNodes) {
  using SelectedIntegral = typename IntegralTypeSelector<ORDER, ImplTag>::type;

#ifdef COMPILE_ACOUSTOELASTIC
  if constexpr (PHYSIC == utils::enums::physicType::kAcoustoElastic) {
    if (isModelOnNodes) return std::make_unique<solver::SEMsolverAcoustoElastic<ORDER, SelectedIntegral, MeshT, true>>();
    return std::make_unique<solver::SEMsolverAcoustoElastic<ORDER, SelectedIntegral, MeshT, false>>();
  } else
#endif
  {
    if (isModelOnNodes) return std::make_unique<solver::SEMsolver<ORDER, SelectedIntegral, MeshT, true, PHYSIC>>();
    return std::make_unique<solver::SEMsolver<ORDER, SelectedIntegral, MeshT, false, PHYSIC>>();
  }
}

/**
 * @brief Creates a SEM-type solver of physics PHYSIC and order ORDER, selecting the mesh type.
 */
template <auto ImplTag, utils::enums::physicType PHYSIC, int ORDER>
std::unique_ptr<Solver> makeSemSolverForOrder(bool isModelOnNodes, utils::enums::meshType mesh) {
  if (mesh == utils::enums::meshType::kStruct) {
    return makeSemSolverForMesh<ImplTag, PHYSIC, ORDER, model::ModelStruct<float, int, ORDER>>(isModelOnNodes);
  }
  return makeSemSolverForMesh<ImplTag, PHYSIC, ORDER, model::ModelUnstruct<float, int>>(isModelOnNodes);
}

/**
 * @brief Creates a SEM-type solver, dispatching the runtime order, mesh type and physics to template arguments.
 *
 * The maximum supported order depends on the physics. Only the physics enabled by the COMPILE_ACOUSTIC,
 * COMPILE_ELASTIC and COMPILE_ACOUSTOELASTIC macros are available.
 *
 * @throws std::runtime_error If the order or the physics is unsupported, or the physics is not compiled.
 */
template <auto ImplTag>
std::unique_ptr<Solver> makeSemSolver(int order, utils::enums::meshType mesh,
                                      utils::enums::modelLocationType modelLocation, utils::enums::physicType physic) {
  bool const isModelOnNodes = (modelLocation == utils::enums::modelLocationType::kOnNodes);

  switch (physic) {
    case utils::enums::physicType::kAcoustic:
#ifdef COMPILE_ACOUSTIC
      return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(order, [&](auto orderIC) {
        return makeSemSolverForOrder<ImplTag, utils::enums::physicType::kAcoustic, decltype(orderIC)::value>(
            isModelOnNodes, mesh);
      });
#else
      throw std::runtime_error("SEM: acoustic physics not compiled in this build (COMPILE_ACOUSTIC=OFF)");
#endif
    case utils::enums::physicType::kElastic:
#ifdef COMPILE_ELASTIC
      return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(order, [&](auto orderIC) {
        return makeSemSolverForOrder<ImplTag, utils::enums::physicType::kElastic, decltype(orderIC)::value>(
            isModelOnNodes, mesh);
      });
#else
      throw std::runtime_error("SEM: elastic physics not compiled in this build (COMPILE_ELASTIC=OFF)");
#endif
    case utils::enums::physicType::kAcoustoElastic:
#ifdef COMPILE_ACOUSTOELASTIC
      return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(order, [&](auto orderIC) {
        return makeSemSolverForOrder<ImplTag, utils::enums::physicType::kAcoustoElastic, decltype(orderIC)::value>(
            isModelOnNodes, mesh);
      });
#else
      throw std::runtime_error(
          "SEM: acousto-elastic physics not compiled in this build (COMPILE_ACOUSTOELASTIC=OFF)");
#endif
    default:
      throw std::runtime_error("Unknown physics type");
  }
}
#endif  // COMPILE_SEM

#ifdef COMPILE_DG
// ============================================================================
// DG solver (acoustic only)
// ============================================================================

/**
 * @brief Creates a DG solver for one mesh type.
 * @throws std::runtime_error If physic is not kAcoustic.
 */
template <auto ImplTag, int ORDER, typename MeshT>
std::unique_ptr<Solver> makeDgSolverForMesh(bool isModelOnNodes, utils::enums::physicType physic) {
  using SelectedIntegral = typename IntegralTypeSelector<ORDER, ImplTag>::type;

  if (physic == utils::enums::physicType::kAcoustic) {
    if (isModelOnNodes)
      return std::make_unique<
          solver::DGsolver<ORDER, SelectedIntegral, MeshT, true, utils::enums::physicType::kAcoustic>>();
    else
      return std::make_unique<
          solver::DGsolver<ORDER, SelectedIntegral, MeshT, false, utils::enums::physicType::kAcoustic>>();
  }
  throw std::runtime_error("DG: unsupported physics type");
}

/**
 * @brief Creates a DG solver of order ORDER, selecting the mesh type.
 */
template <auto ImplTag, int ORDER>
std::unique_ptr<Solver> makeDgSolverForOrder(bool isModelOnNodes, utils::enums::meshType mesh,
                                             utils::enums::physicType physic) {
  if (mesh == utils::enums::meshType::kStruct) {
    return makeDgSolverForMesh<ImplTag, ORDER, model::ModelStruct<float, int, ORDER>>(isModelOnNodes, physic);
  }
  return makeDgSolverForMesh<ImplTag, ORDER, model::ModelUnstruct<float, int>>(isModelOnNodes, physic);
}

/**
 * @brief Creates a DG solver, dispatching the runtime order and mesh type to template arguments.
 * @throws std::runtime_error If the order or the physics is unsupported.
 */
template <auto ImplTag>
std::unique_ptr<Solver> makeDgSolver(int order, utils::enums::meshType mesh,
                                     utils::enums::modelLocationType modelLocation, utils::enums::physicType physic) {
  bool const isModelOnNodes = (modelLocation == utils::enums::modelLocationType::kOnNodes);
  return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(order, [&](auto orderIC) {
    return makeDgSolverForOrder<ImplTag, decltype(orderIC)::value>(isModelOnNodes, mesh, physic);
  });
}
#endif

#ifdef COMPILE_DG_SEM
// ============================================================================
// Coupled DG-SEM solver (acoustic only)
// ============================================================================

/**
 * @brief Creates a coupled DG-SEM solver for one mesh type.
 * @throws std::runtime_error If physic is not kAcoustic.
 */
template <auto ImplTag, int ORDER, typename MeshT>
std::unique_ptr<Solver> makeDgSemSolverForMesh(bool isModelOnNodes, utils::enums::physicType physic) {
  using SelectedIntegral = typename IntegralTypeSelector<ORDER, ImplTag>::type;

  if (physic == utils::enums::physicType::kAcoustic) {
    if (isModelOnNodes)
      return std::make_unique<
          solver::DGSEMsolver<ORDER, SelectedIntegral, MeshT, true, utils::enums::physicType::kAcoustic>>();
    else
      return std::make_unique<
          solver::DGSEMsolver<ORDER, SelectedIntegral, MeshT, false, utils::enums::physicType::kAcoustic>>();
  }
  throw std::runtime_error("DG-SEM: unsupported physics type");
}

/**
 * @brief Creates a coupled DG-SEM solver of order ORDER, selecting the mesh type.
 */
template <auto ImplTag, int ORDER>
std::unique_ptr<Solver> makeDgSemSolverForOrder(bool isModelOnNodes, utils::enums::meshType mesh,
                                                utils::enums::physicType physic) {
  if (mesh == utils::enums::meshType::kStruct) {
    return makeDgSemSolverForMesh<ImplTag, ORDER, model::ModelStruct<float, int, ORDER>>(isModelOnNodes, physic);
  }
  return makeDgSemSolverForMesh<ImplTag, ORDER, model::ModelUnstruct<float, int>>(isModelOnNodes, physic);
}

/**
 * @brief Creates a coupled DG-SEM solver, dispatching the runtime order and mesh type to template arguments.
 * @throws std::runtime_error If the order or the physics is unsupported.
 */
template <auto ImplTag>
std::unique_ptr<Solver> makeDgSemSolver(int order, utils::enums::meshType mesh,
                                        utils::enums::modelLocationType modelLocation,
                                        utils::enums::physicType physic) {
  bool const isModelOnNodes = (modelLocation == utils::enums::modelLocationType::kOnNodes);
  return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(order, [&](auto orderIC) {
    return makeDgSemSolverForOrder<ImplTag, decltype(orderIC)::value>(isModelOnNodes, mesh, physic);
  });
}
#endif

#ifdef COMPILE_DG_PADAPTIVE
// ============================================================================
// DG p-adaptive solver (acoustic only)
// ============================================================================

/**
 * @brief Creates a DG p-adaptive solver for one mesh type.
 *
 * The structured mesh type carries ORDER_MAX as its polynomial order.
 * @throws std::runtime_error If physic is not kAcoustic.
 */
template <auto ImplTag, int ORDER_MIN, int ORDER_MAX, typename MeshT>
std::unique_ptr<Solver> makeDgPAdaptiveSolverForMesh(bool isModelOnNodes, utils::enums::physicType physic) {
  if (physic == utils::enums::physicType::kAcoustic) {
    if (isModelOnNodes)
      return std::make_unique<solver::DGPAdaptiveSolver<ORDER_MIN, ORDER_MAX, IntegralTypeSelector, ImplTag, MeshT,
                                                        true, utils::enums::physicType::kAcoustic>>();
    else
      return std::make_unique<solver::DGPAdaptiveSolver<ORDER_MIN, ORDER_MAX, IntegralTypeSelector, ImplTag, MeshT,
                                                        false, utils::enums::physicType::kAcoustic>>();
  }
  throw std::runtime_error("DG p-adaptive: unsupported physics type");
}

/**
 * @brief Creates a DG p-adaptive solver of orders (ORDER_MIN, ORDER_MAX), selecting the mesh type.
 */
template <auto ImplTag, int ORDER_MIN, int ORDER_MAX>
std::unique_ptr<Solver> makeDgPAdaptiveSolverForOrders(bool isModelOnNodes, utils::enums::meshType mesh,
                                                       utils::enums::physicType physic) {
  if (mesh == utils::enums::meshType::kStruct) {
    return makeDgPAdaptiveSolverForMesh<ImplTag, ORDER_MIN, ORDER_MAX, model::ModelStruct<float, int, ORDER_MAX>>(
        isModelOnNodes, physic);
  }
  return makeDgPAdaptiveSolverForMesh<ImplTag, ORDER_MIN, ORDER_MAX, model::ModelUnstruct<float, int>>(isModelOnNodes,
                                                                                                       physic);
}

/**
 * @brief Creates a DG p-adaptive solver, dispatching the runtime orders and mesh type to template arguments.
 *
 * ORDER_MAX and ORDER_MIN are both dispatched over FUNTIDES_SOLVER_ORDERS; only pairs with
 * ORDER_MIN < ORDER_MAX are instantiated. One explicit instantiation must exist per ordered pair (see
 * generate_padaptive_solver_implementations()).
 *
 * @throws std::runtime_error If the orders or the physics are unsupported.
 */
template <auto ImplTag>
std::unique_ptr<Solver> makeDgPAdaptiveSolver(int order_min, int order_max, utils::enums::meshType mesh,
                                              utils::enums::modelLocationType modelLocation,
                                              utils::enums::physicType physic) {
  bool const isModelOnNodes = (modelLocation == utils::enums::modelLocationType::kOnNodes);
  return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(
      order_max, [&](auto orderMaxIC) -> std::unique_ptr<Solver> {
        constexpr int ORDER_MAX = decltype(orderMaxIC)::value;
      
          return orderDispatchList<FUNTIDES_SOLVER_ORDERS>(
              order_min, [&](auto orderMinIC) -> std::unique_ptr<Solver> {
                constexpr int ORDER_MIN = decltype(orderMinIC)::value;
                if constexpr (ORDER_MIN < ORDER_MAX) {
                  return makeDgPAdaptiveSolverForOrders<ImplTag, ORDER_MIN, ORDER_MAX>(isModelOnNodes, mesh,
                                                                                                         physic);
                }
                else {
                  throw std::runtime_error("DG p-adaptive requires order_min < order_max");
                }
              });
      });
}
#endif

/**
 * @brief Creates the solver matching a run configuration.
 *
 * DG, DG-SEM and p-adaptive solvers are only available when the corresponding COMPILE_* macro is defined.
 *
 * @param[in] order Polynomial order; for the p-adaptive method, the maximum order.
 * @param[in] order_min Minimum polynomial order; only used by the p-adaptive method, where it must satisfy
 *            0 < order_min < order.
 * @return The newly created solver.
 * @throws std::runtime_error If the configuration is not supported.
 */
std::unique_ptr<Solver> createSolver(utils::enums::methodType const methodType,
                                     utils::enums::implemType const implemType, utils::enums::meshType const mesh,
                                     utils::enums::modelLocationType const modelLocation,
                                     utils::enums::physicType const physicType, int const order, int const order_min) {
#ifdef COMPILE_SEM
  if (methodType == utils::enums::methodType::kSem) {
    switch (implemType) {
      case utils::enums::implemType::kMakutu:
        return makeSemSolver<IntegralType::MAKUTU>(order, mesh, modelLocation, physicType);
      default:
        throw std::runtime_error("Unknown implementation type: " + std::to_string(static_cast<int>(implemType)));
    }
  }
#endif  // COMPILE_SEM

#ifdef COMPILE_DG
  if (methodType == utils::enums::methodType::kDg) {
    switch (implemType) {
      case utils::enums::implemType::kMakutu:
        return makeDgSolver<IntegralType::MAKUTU>(order, mesh, modelLocation, physicType);
      default:
        throw std::runtime_error("Unknown DG implementation type: " + std::to_string(static_cast<int>(implemType)));
    }
  }
#endif

#ifdef COMPILE_DG_SEM
  if (methodType == utils::enums::methodType::kDgSem) {
    switch (implemType) {
      case utils::enums::implemType::kMakutu:
        return makeDgSemSolver<IntegralType::MAKUTU>(order, mesh, modelLocation, physicType);
      default:
        throw std::runtime_error("Unknown DG-SEM implementation type: " + std::to_string(static_cast<int>(implemType)));
    }
  }
#endif

#ifdef COMPILE_DG_PADAPTIVE
  if (methodType == utils::enums::methodType::kDgPAdaptive) {
    int const order_max = order;
    switch (implemType) {
      case utils::enums::implemType::kMakutu:
        if (order_min <= 0 || order_min >= order_max)
          throw std::runtime_error("DG p-adaptive requires 0 < order_min < order_max");
        return makeDgPAdaptiveSolver<IntegralType::MAKUTU>(order_min, order_max, mesh, modelLocation, physicType);
      default:
        throw std::runtime_error("Unknown DG p-adaptive implementation type: " +
                                 std::to_string(static_cast<int>(implemType)));
    }
  }
#endif

  throw std::runtime_error(
      "Unsupported solver configuration: methodType=" + std::to_string(static_cast<int>(methodType)) + ", implemType=" +
      std::to_string(static_cast<int>(implemType)) + ", physicType=" + std::to_string(static_cast<int>(physicType)));
}

}  // namespace solver_factory
}  // namespace solver
