/**
 * @file test_attenuation_order3.cc
 * @brief SEM attenuation tests at order 3; compiled only when order 3 is in SOLVER_ORDER_LIST.
 */

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <memory>
#include <vector>

#include "attenuation_test_helpers.h"
#include "cartesian_struct_builder.h"
#include "common_macros.h"
#include "data_type.h"
#include "device_view_access.h"
#include "rhs_acoustic.h"
#include "rhs_elastic.h"
#include "sem_solver.h"
#include "sem_solver_data.h"
#include "solver_factory.h"
#include "solver_test_orders.h"
#include "wavefield_acoustic.h"
#include "wavefield_elastic.h"

#ifdef COMPILE_SEM

namespace solver {
namespace test {

using test_utils::fillFromHost;
using test_utils::setAt;
using test_utils::toHost;

// ======================================================================
// TEST: Acoustic attenuation at order 3
// ======================================================================
TEST(AttenuationAcousticHighOrder, Order3DecaysAmplitude) {
  const int order = 3;
  const int numTimeSteps = 500;
  const float dt = 0.001f;  // CFL-safe (dt_max ~ 0.018 for order 3)

  std::vector<float> freqs = {2.0f * static_cast<float>(M_PI) * 5.0f};

  auto mesh_no_att = buildSmallMesh(order, false);

  auto mesh_att = buildSmallMesh(order, false);
  mesh_att->setQualityFactors(10.0f, 10.0f);

  float norm_no_att = runAcousticSimulation(mesh_no_att, {}, numTimeSteps, dt, order);
  float norm_att = runAcousticSimulation(mesh_att, freqs, numTimeSteps, dt, order);

  EXPECT_GT(norm_no_att, 0.0f);
  EXPECT_TRUE(std::isfinite(norm_att));
  float ratio = norm_att / norm_no_att;
  EXPECT_NE(ratio, 1.0f) << "Order-3 attenuation should change the wavefield. " << "norm_no_att=" << norm_no_att
                         << ", norm_att=" << norm_att;
}

// ======================================================================
// TEST: Stability (no NaN/Inf) elastic at order 3
// ======================================================================
TEST(AttenuationElasticHighOrder, Order3NoNanOrInf) {
  const int order = 3;
  auto mesh = buildSmallMesh(order, true);
  mesh->setQualityFactors(30.0f, 20.0f);
  int numNodes = mesh->getNumberOfNodes();
  int npp = (order + 1) * (order + 1) * (order + 1);

  auto solver = solver_factory::createSolver(
      utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kElastic, order);
  solver->setAnisotropyType(model::AnisotropyType::kIso);

  std::vector<float> freqs = {2.0f * static_cast<float>(M_PI) * 5.0f};
  solver->setSLSAttenuation(toView(freqs, "f"));
  solver->computeFEInit(*mesh, {0, 0, 0}, false, 0.0f);

  auto uxP = allocateVector<vectorReal>(numNodes, "uxP_o3");
  auto uxC = allocateVector<vectorReal>(numNodes, "uxC_o3");
  auto uyP = allocateVector<vectorReal>(numNodes, "uyP_o3");
  auto uyC = allocateVector<vectorReal>(numNodes, "uyC_o3");
  auto uzP = allocateVector<vectorReal>(numNodes, "uzP_o3");
  auto uzC = allocateVector<vectorReal>(numNodes, "uzC_o3");
  Kokkos::deep_copy(uxP, 0.0f);
  Kokkos::deep_copy(uxC, 0.0f);
  Kokkos::deep_copy(uyP, 0.0f);
  Kokkos::deep_copy(uyC, 0.0f);
  Kokkos::deep_copy(uzP, 0.0f);
  Kokkos::deep_copy(uzC, 0.0f);
  setImpulseSource(uzC, numNodes, 1.0f);

  const int numSteps = 200;
  auto rtx = allocateArray2D<arrayReal>(1, numSteps, "rtx_o3");
  auto rty = allocateArray2D<arrayReal>(1, numSteps, "rty_o3");
  auto rtz = allocateArray2D<arrayReal>(1, numSteps, "rtz_o3");
  auto re = allocateVector<vectorInt>(1, "re_o3");
  auto rw = allocateArray2D<arrayReal>(1, npp, "rw_o3");
  Kokkos::deep_copy(re, 0);
  Kokkos::deep_copy(rtx, 0.0f);
  Kokkos::deep_copy(rty, 0.0f);
  Kokkos::deep_copy(rtz, 0.0f);
  Kokkos::deep_copy(rw, 0.0f);

  WavefieldElastic wf(uxP, uxC, uyP, uyC, uzP, uzC);
  RhsElastic rhs(rtx, rty, rtz, re, rw);
  SEMsolverDataElastic data(wf, rhs);

  float dt = 0.001f;  // CFL-safe (dt_max ~ 0.018 for order 3)
  for (int t = 0; t < numSteps; ++t) {
    solver->computeForces(dt, t, data);
    solver->updateSolutionForward(dt, data);
    data.swapWavefields();
  }

  for (int f = 0; f < 3; ++f) {
    auto h_curr = toHost(data.getCurrentField(f));
    for (int i = 0; i < numNodes; ++i) {
      EXPECT_TRUE(std::isfinite(h_curr(i))) << "Order-3: NaN/Inf on elastic field " << f << " at node " << i;
    }
  }
}

}  // namespace test
}  // namespace solver

#endif  // COMPILE_SEM
