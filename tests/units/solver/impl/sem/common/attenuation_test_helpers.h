#ifndef FUNTIDES_TESTS_UNITS_SOLVER_IMPL_SEM_COMMON_ATTENUATION_TEST_HELPERS_H_
#define FUNTIDES_TESTS_UNITS_SOLVER_IMPL_SEM_COMMON_ATTENUATION_TEST_HELPERS_H_

/**
 * @file
 * @brief Helpers shared by the SEM attenuation tests (mesh, simulation, norms).
 */

#include <cmath>
#include <memory>
#include <vector>

#include "cartesian_struct_builder.h"
#include "data_type.h"
#include "device_view_access.h"
#include "rhs_acoustic.h"
#include "sem_solver_data.h"
#include "solver_factory.h"
#include "solver_test_orders.h"
#include "wavefield_acoustic.h"

namespace solver {
namespace test {

inline vectorReal toView(const std::vector<float>& v, const char* name) {
  if (v.empty()) return vectorReal();
  auto view = allocateVector<vectorReal>(v.size(), name);
  test_utils::fillFromHost(view, [&](const auto& host) {
    for (size_t i = 0; i < v.size(); ++i) host(i) = v[i];
  });
  return view;
}

// ======================================================================
// Helper: build a small structured mesh and return the model pointer
// ======================================================================
inline std::shared_ptr<model::ModelApi<float, int>> buildSmallMesh(int order, bool isElastic) {
  // 3x3x3 elements, 300m x 300m x 300m domain => element size = 100m
  constexpr int EX = 3, EY = 3, EZ = 3;
  constexpr float LX = 300.0f, LY = 300.0f, LZ = 300.0f;
  const bool isModelOnNodes = false;

  std::shared_ptr<model::ModelApi<float, int>> mesh;
  test_utils::withCompiledOrder(order, [&](auto o) {
    model::CartesianStructBuilder<float, int, decltype(o)::kOrder> builder(EX, LX, EY, LY, EZ, LZ, isModelOnNodes,
                                                                           isElastic);
    mesh = builder.getModel(false);
  });
  return mesh;
}

// ======================================================================
// Helper: compute L2-norm of a wavefield across all nodes
// ======================================================================
inline float fieldL2Norm(const vectorReal& field, int numNodes) {
  float sum = 0.0f;
  auto host = test_utils::toHost(field);
  for (int i = 0; i < numNodes; ++i) {
    sum += host(i) * host(i);
  }
  return std::sqrt(sum);
}

// ======================================================================
// Helper: set an impulsive source at the center node of a pressure field
// ======================================================================
inline void setImpulseSource(vectorReal& field, int numNodes, float amplitude) {
  int centerNode = numNodes / 2;
  test_utils::setAt(field, amplitude, centerNode);
}

// ======================================================================
// Helper: run a generic acoustic simulation and return L2 norm at the end
// ======================================================================
inline float runAcousticSimulation(std::shared_ptr<model::ModelApi<float, int>> mesh,
                                   const std::vector<float>& slsFreqs, int numTimeSteps, float dt, int order) {
  int numNodes = mesh->getNumberOfNodes();
  int npp = (order + 1) * (order + 1) * (order + 1);

  auto solver = solver_factory::createSolver(
      utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kAcoustic, order);
  solver->setAnisotropyType(model::AnisotropyType::kIso);

  if (!slsFreqs.empty()) {
    solver->setSLSAttenuation(toView(slsFreqs, "f"));
  }
  solver->computeFEInit(*mesh, {0, 0, 0}, false, 0.0f);

  auto pPrev = allocateVector<vectorReal>(numNodes, "pPrev");
  auto pCurr = allocateVector<vectorReal>(numNodes, "pCurr");
  Kokkos::deep_copy(pPrev, 0.0f);
  Kokkos::deep_copy(pCurr, 0.0f);
  setImpulseSource(pCurr, numNodes, 1.0f);

  auto rhsTerm = allocateArray2D<arrayReal>(1, numTimeSteps, "rhsTerm");
  auto rhsElem = allocateVector<vectorInt>(1, "rhsElem");
  auto rhsWeights = allocateArray2D<arrayReal>(1, npp, "rhsWeights");
  Kokkos::deep_copy(rhsElem, 0);
  Kokkos::deep_copy(rhsTerm, 0.0f);
  Kokkos::deep_copy(rhsWeights, 0.0f);

  WavefieldAcoustic wf(pPrev, pCurr);
  RhsAcoustic rhs(rhsTerm, rhsElem, rhsWeights);
  SEMsolverDataAcoustic data(wf, rhs);

  for (int t = 0; t < numTimeSteps; ++t) {
    solver->computeForces(dt, t, data);
    solver->updateSolutionForward(dt, data);
    data.swapWavefields();
  }
  return fieldL2Norm(data.getCurrentField(0), numNodes);
}


}  // namespace test
}  // namespace solver

#endif  // FUNTIDES_TESTS_UNITS_SOLVER_IMPL_SEM_COMMON_ATTENUATION_TEST_HELPERS_H_
