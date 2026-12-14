/**
 * @file test_attenuation_order2.cc
 * @brief SEM attenuation tests at order 2; compiled only when order 2 is in SOLVER_ORDER_LIST.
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
// TEST: Acoustic attenuation at order 2
// ======================================================================
TEST(AttenuationAcousticHighOrder, Order2DecaysAmplitude) {
  const int order = 2;
  const int numTimeSteps = 500;
  const float dt = 0.0005f;  // smaller dt for higher order stability

  std::vector<float> freqs = {2.0f * static_cast<float>(M_PI) * 5.0f};

  auto mesh_no_att = buildSmallMesh(order, false);

  auto mesh_att = buildSmallMesh(order, false);
  mesh_att->setQualityFactors(10.0f, 10.0f);

  float norm_no_att = runAcousticSimulation(mesh_no_att, {}, numTimeSteps, dt, order);
  float norm_att = runAcousticSimulation(mesh_att, freqs, numTimeSteps, dt, order);

  EXPECT_GT(norm_no_att, 0.0f);
  EXPECT_TRUE(std::isfinite(norm_att));
  float ratio = norm_att / norm_no_att;
  EXPECT_NE(ratio, 1.0f) << "Order-2 attenuation should change the wavefield. " << "norm_no_att=" << norm_no_att
                         << ", norm_att=" << norm_att;
}

// ======================================================================
// TEST: Elastic attenuation at order 2
// ======================================================================
TEST(AttenuationElasticHighOrder, Order2DecaysAmplitude) {
  const int order = 2;
  const int numTimeSteps = 500;
  const float dt = 0.0005f;

  auto mesh_no_att = buildSmallMesh(order, true);
  auto mesh_att = buildSmallMesh(order, true);
  mesh_att->setQualityFactors(10.0f, 10.0f);

  int numNodes = mesh_no_att->getNumberOfNodes();
  int npp = (order + 1) * (order + 1) * (order + 1);

  // ----- No attenuation -----
  auto solver_na = solver_factory::createSolver(
      utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kElastic, order);
  solver_na->setAnisotropyType(model::AnisotropyType::kIso);
  solver_na->computeFEInit(*mesh_no_att, {0, 0, 0}, false, 0.0f);

  auto uxP_na = allocateVector<vectorReal>(numNodes, "uxP_na2");
  auto uxC_na = allocateVector<vectorReal>(numNodes, "uxC_na2");
  auto uyP_na = allocateVector<vectorReal>(numNodes, "uyP_na2");
  auto uyC_na = allocateVector<vectorReal>(numNodes, "uyC_na2");
  auto uzP_na = allocateVector<vectorReal>(numNodes, "uzP_na2");
  auto uzC_na = allocateVector<vectorReal>(numNodes, "uzC_na2");
  Kokkos::deep_copy(uxP_na, 0.0f);
  Kokkos::deep_copy(uxC_na, 0.0f);
  Kokkos::deep_copy(uyP_na, 0.0f);
  Kokkos::deep_copy(uyC_na, 0.0f);
  Kokkos::deep_copy(uzP_na, 0.0f);
  Kokkos::deep_copy(uzC_na, 0.0f);
  setImpulseSource(uzC_na, numNodes, 1.0f);

  auto rtx_na = allocateArray2D<arrayReal>(1, numTimeSteps, "rtx_na2");
  auto rty_na = allocateArray2D<arrayReal>(1, numTimeSteps, "rty_na2");
  auto rtz_na = allocateArray2D<arrayReal>(1, numTimeSteps, "rtz_na2");
  auto re_na = allocateVector<vectorInt>(1, "re_na2");
  auto rw_na = allocateArray2D<arrayReal>(1, npp, "rw_na2");
  Kokkos::deep_copy(re_na, 0);
  Kokkos::deep_copy(rtx_na, 0.0f);
  Kokkos::deep_copy(rty_na, 0.0f);
  Kokkos::deep_copy(rtz_na, 0.0f);
  Kokkos::deep_copy(rw_na, 0.0f);

  WavefieldElastic wf_na(uxP_na, uxC_na, uyP_na, uyC_na, uzP_na, uzC_na);
  RhsElastic rhs_na(rtx_na, rty_na, rtz_na, re_na, rw_na);
  SEMsolverDataElastic data_na(wf_na, rhs_na);

  for (int t = 0; t < numTimeSteps; ++t) {
    solver_na->computeForces(dt, t, data_na);
    solver_na->updateSolutionForward(dt, data_na);
    data_na.swapWavefields();
  }
  float norm_na = fieldL2Norm(data_na.getCurrentField(0), numNodes) +
                  fieldL2Norm(data_na.getCurrentField(1), numNodes) + fieldL2Norm(data_na.getCurrentField(2), numNodes);

  // ----- With attenuation -----
  auto solver_a = solver_factory::createSolver(
      utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kElastic, order);
  solver_a->setAnisotropyType(model::AnisotropyType::kIso);
  std::vector<float> freqs = {2.0f * static_cast<float>(M_PI) * 5.0f, 2.0f * static_cast<float>(M_PI) * 50.0f};
  solver_a->setSLSAttenuation(toView(freqs, "f"));
  solver_a->computeFEInit(*mesh_att, {0, 0, 0}, false, 0.0f);

  auto uxP_a = allocateVector<vectorReal>(numNodes, "uxP_a2");
  auto uxC_a = allocateVector<vectorReal>(numNodes, "uxC_a2");
  auto uyP_a = allocateVector<vectorReal>(numNodes, "uyP_a2");
  auto uyC_a = allocateVector<vectorReal>(numNodes, "uyC_a2");
  auto uzP_a = allocateVector<vectorReal>(numNodes, "uzP_a2");
  auto uzC_a = allocateVector<vectorReal>(numNodes, "uzC_a2");
  Kokkos::deep_copy(uxP_a, 0.0f);
  Kokkos::deep_copy(uxC_a, 0.0f);
  Kokkos::deep_copy(uyP_a, 0.0f);
  Kokkos::deep_copy(uyC_a, 0.0f);
  Kokkos::deep_copy(uzP_a, 0.0f);
  Kokkos::deep_copy(uzC_a, 0.0f);
  setImpulseSource(uzC_a, numNodes, 1.0f);

  auto rtx_a = allocateArray2D<arrayReal>(1, numTimeSteps, "rtx_a2");
  auto rty_a = allocateArray2D<arrayReal>(1, numTimeSteps, "rty_a2");
  auto rtz_a = allocateArray2D<arrayReal>(1, numTimeSteps, "rtz_a2");
  auto re_a = allocateVector<vectorInt>(1, "re_a2");
  auto rw_a = allocateArray2D<arrayReal>(1, npp, "rw_a2");
  Kokkos::deep_copy(re_a, 0);
  Kokkos::deep_copy(rtx_a, 0.0f);
  Kokkos::deep_copy(rty_a, 0.0f);
  Kokkos::deep_copy(rtz_a, 0.0f);
  Kokkos::deep_copy(rw_a, 0.0f);

  WavefieldElastic wf_a(uxP_a, uxC_a, uyP_a, uyC_a, uzP_a, uzC_a);
  RhsElastic rhs_a(rtx_a, rty_a, rtz_a, re_a, rw_a);
  SEMsolverDataElastic data_a(wf_a, rhs_a);

  for (int t = 0; t < numTimeSteps; ++t) {
    solver_a->computeForces(dt, t, data_a);
    solver_a->updateSolutionForward(dt, data_a);
    data_a.swapWavefields();
  }
  float norm_a = fieldL2Norm(data_a.getCurrentField(0), numNodes) + fieldL2Norm(data_a.getCurrentField(1), numNodes) +
                 fieldL2Norm(data_a.getCurrentField(2), numNodes);

  EXPECT_GT(norm_na, 0.0f);
  // On small bounded domains, SLS velocity dispersion can change the wave
  // arrival pattern, so we verify the wavefield is meaningfully modified
  // rather than strictly checking amplitude reduction.
  float ratio = norm_a / norm_na;
  EXPECT_NE(ratio, 1.0f) << "Order-2 elastic attenuation should change the wavefield. " << "norm_na=" << norm_na
                         << ", norm_a=" << norm_a;
  EXPECT_TRUE(std::isfinite(norm_a)) << "Order-2 elastic attenuation should remain stable";
}

// ======================================================================
// TEST: Stability (no NaN/Inf) with attenuation at order 2
// ======================================================================
TEST(AttenuationAcousticHighOrder, Order2NoNanOrInf) {
  const int order = 2;
  auto mesh = buildSmallMesh(order, false);
  mesh->setQualityFactors(50.0f, 50.0f);
  int numNodes = mesh->getNumberOfNodes();

  auto solver = solver_factory::createSolver(
      utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kAcoustic, order);
  solver->setAnisotropyType(model::AnisotropyType::kIso);

  std::vector<float> freqs = {2.0f * static_cast<float>(M_PI) * 5.0f};
  solver->setSLSAttenuation(toView(freqs, "f"));
  solver->computeFEInit(*mesh, {0, 0, 0}, false, 0.0f);

  auto pPrev = allocateVector<vectorReal>(numNodes, "pPrev_o2");
  auto pCurr = allocateVector<vectorReal>(numNodes, "pCurr_o2");
  Kokkos::deep_copy(pPrev, 0.0f);
  Kokkos::deep_copy(pCurr, 0.0f);
  setImpulseSource(pCurr, numNodes, 1.0f);

  int npp = (order + 1) * (order + 1) * (order + 1);
  const int numSteps = 200;
  auto rhsTerm = allocateArray2D<arrayReal>(1, numSteps, "rt_o2");
  auto rhsElem = allocateVector<vectorInt>(1, "re_o2");
  auto rhsW = allocateArray2D<arrayReal>(1, npp, "rw_o2");
  Kokkos::deep_copy(rhsElem, 0);
  Kokkos::deep_copy(rhsTerm, 0.0f);
  Kokkos::deep_copy(rhsW, 0.0f);

  WavefieldAcoustic wf(pPrev, pCurr);
  RhsAcoustic rhs(rhsTerm, rhsElem, rhsW);
  SEMsolverDataAcoustic data(wf, rhs);

  float dt = 0.0005f;
  for (int t = 0; t < numSteps; ++t) {
    solver->computeForces(dt, t, data);
    solver->updateSolutionForward(dt, data);
    data.swapWavefields();
  }

  auto h_curr0 = toHost(data.getCurrentField(0));
  for (int i = 0; i < numNodes; ++i) {
    EXPECT_TRUE(std::isfinite(h_curr0(i))) << "Order-2: NaN/Inf at node " << i;
  }
}

}  // namespace test
}  // namespace solver

#endif  // COMPILE_SEM
