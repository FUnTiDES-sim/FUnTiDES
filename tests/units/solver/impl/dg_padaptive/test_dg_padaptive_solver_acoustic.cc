/**
 * @file test_dg_padaptive_solver_acoustic.cc
 * @brief Integration and kernel tests for DGPAdaptiveSolver (acoustic, lowest compiled ORDER_MIN < ORDER_MAX pair).
 *
 * The solver is directly instantiated with ModelStruct<float,int,ORDER_MAX> so all
 * template specialisations in dg_padaptive_solver_impl.h are exercised without going
 * through the solver factory. A 2×2×2 element Cartesian mesh (domain 2000³)
 * is built via CartesianStructBuilder; each element is a 1000×1000×1000 cube.
 *
 * Key numerical invariants verified:
 *   - Zero field + zero source: field remains zero (linearity sanity check).
 *   - Uniform field p=1 + zero source: field remains 1 everywhere.
 *     Proof: for p^n=p^{n-1}=1, stiffness=0 (DG consistency on constants),
 *     interface penalty=0 (no jump). Verlet formula then gives
 *     (2M - (M - ½dt·D)) / (M + ½dt·D) = 1 identically.
 */
#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <stdexcept>

#include "Integrals.h"
#include "cartesian_struct_builder.h"
#include "common_macros.h"
#include "data_type.h"
#include "device_view_access.h"
#include "dg_padaptive_solver_data.h"
#include "dg_padaptive_solver_impl.h"
#include "model_struct.h"
#include "solver_test_orders.h"

namespace solver {
namespace test {

using test_utils::fillFromHost;
using test_utils::setAt;
using test_utils::toHost;

// ============================================================
// Type aliases for the DG p-adaptive acoustic solver on structured mesh, at the lowest compiled order pair
// ============================================================

static constexpr int kOrder_max = test_utils::kPAdaptiveOrderMax;
static constexpr int kNDof_max = (kOrder_max + 1) * (kOrder_max + 1) * (kOrder_max + 1);
static constexpr int kOrder_min = test_utils::kPAdaptiveOrderMin;
static constexpr int kNDof_min = (kOrder_min + 1) * (kOrder_min + 1) * (kOrder_min + 1);

using MeshType = model::ModelStruct<float, int, kOrder_max>;
using DGPAdaptiveSolverT = DGPAdaptiveSolver<kOrder_min, kOrder_max, IntegralTypeSelector, IntegralType::MAKUTU,
                                             MeshType, false, physicType::kAcoustic>;

// ============================================================
// Fixture
// ============================================================

class DGPAdaptiveSolverAcousticTest : public ::testing::Test {
 protected:
  void SetUp() override {
    model::CartesianStructBuilder<float, int, kOrder_max> builder(2, 2000.0f, 2, 2000.0f, 2, 2000.0f, false, false, 0.0,
                                                                  0.0, 0.0, -1.0, -1.0, -1.0, 0.0, 0.0, 0.0, false,
                                                                  0.0f);  // default parameters from the builder
    mesh_ = builder.getModel(false);
    nElem_ = mesh_->getNumberOfElements();  // 8 here
    nNode_ = mesh_->getNumberOfNodes();
    solver_.computeFEInit(*mesh_, {0.0f, 0.0f, 0.0f}, false, 0.0f);
  }

  /**
   * @brief Build a DGSEMsolverData with uniform initial field values
   *        and an optional single point source.
   *
   * @param p_min_CurrVal  Uniform initial value for pnPMinDGCurr.
   * @param p_min_PrevVal  Uniform initial value for pnPMinDGPrev.
   * @param p_max_CurrVal  Uniform initial value for pnPMaxDGCurr.
   * @param p_max_PrevVal  Uniform initial value for pnPMaxDGPrev.
   * @param nSample   Number of time samples in the RHS term (0 = no source).
   * @param srcElem   Source element index (ignored when nSample == 0).
   * @param wavelet   Constant wavelet value for all time samples (ignored when nSample == 0).
   */
  DGPAdaptiveSolverData makeData(float p_min_CurrVal, float p_min_PrevVal, float p_max_CurrVal, float p_max_PrevVal,
                                 int nSample = 0, int srcElem = 0, float wavelet = 0.0f) {
    auto p_min_Curr = allocateArray2D<arrayReal>(nElem_, kNDof_min, "pnPMinDGCurr");
    auto p_min_Prev = allocateArray2D<arrayReal>(nElem_, kNDof_min, "pnPMinDGPrev");
    auto p_max_Curr = allocateArray2D<arrayReal>(nElem_, kNDof_max, "pnPMaxDGCurr");
    auto p_max_Prev = allocateArray2D<arrayReal>(nElem_, kNDof_max, "pnPMaxDGPrev");

    Kokkos::deep_copy(p_min_Curr, p_min_CurrVal);
    Kokkos::deep_copy(p_min_Prev, p_min_PrevVal);
    Kokkos::deep_copy(p_max_Curr, p_max_CurrVal);
    Kokkos::deep_copy(p_max_Prev, p_max_PrevVal);
    int const nSrc = (nSample > 0) ? 1 : 0;
    auto rhsTerm_pmin = allocateArray2D<arrayReal>(nSrc, (nSample > 0 ? nSample : 1), "rhsTermPMin");
    auto rhsTerm_pmax = allocateArray2D<arrayReal>(nSrc, (nSample > 0 ? nSample : 1), "rhsTermPMax");
    auto rhsElem = allocateVector<vectorInt>(nSrc, "rhsElem");
    auto rhsWeights_pmin = allocateArray2D<arrayReal>(nSrc, kNDof_min, "rhsWeightsPMin");
    auto rhsWeights_pmax = allocateArray2D<arrayReal>(nSrc, kNDof_max, "rhsWeightsPMax");

    if (nSrc > 0) {
      setAt(rhsElem, srcElem, 0);
      Kokkos::deep_copy(rhsTerm_pmin, wavelet);
      Kokkos::deep_copy(rhsTerm_pmax, wavelet);
      Kokkos::deep_copy(rhsWeights_pmin, 1.0f / kNDof_min);
      Kokkos::deep_copy(rhsWeights_pmax, 1.0f / kNDof_max);
    }

    DGPAdaptiveWavefieldAcoustic wavefield(p_min_Prev, p_min_Curr, p_max_Prev, p_max_Curr);
    DGPAdaptiveRhsAcoustic rhs(rhsTerm_pmin, rhsTerm_pmax, rhsElem, rhsWeights_pmin, rhsWeights_pmax);
    return DGPAdaptiveSolverData(wavefield, rhs);
  }

  DGPAdaptiveSolverT solver_;
  std::shared_ptr<model::ModelApi<float, int>> mesh_;
  int nElem_, nNode_;
};

// ============================================================
// computeFEInit
// ============================================================

TEST_F(DGPAdaptiveSolverAcousticTest, ComputeFEInit_Succeeds) {
  // SetUp already calls computeFEInit; if it threw, the fixture would fail.
  EXPECT_EQ(nElem_, 8);
}

// Nothing else in this suite checks what TagElements() and BuildInteriorFaceLists() produced, so a
// fixture that tagged every element with the same order would still pass every test below while
// leaving the whole mortar coupling kernel unexecuted.
TEST_F(DGPAdaptiveSolverAcousticTest, ElementPartitionIsConsistent) {
  const int kNPMin = solver_.getNumPMinElements();
  const int kNPMax = solver_.getNumPMaxElements();

  EXPECT_GT(kNPMin, 0) << "no pMin element: the p-adaptive path is never taken";
  EXPECT_GT(kNPMax, 0) << "no pMax element: the p-adaptive path is never taken";
  EXPECT_EQ(kNPMin + kNPMax, nElem_) << "every element must carry exactly one order";
  EXPECT_GT(solver_.getNumInterfaceFaces(), 0) << "a split mesh must have pMin/pMax interface faces";
}

// TagElements() has two paths and the fixture only ever takes the Z-threshold one. See the same
// test in the DG-SEM suite for why the caller-provided split needs its own coverage.
TEST_F(DGPAdaptiveSolverAcousticTest, SetElementTagsOverridesZThreshold) {
  auto tags = allocateVector<vectorInt>(nElem_, "elementTags");
  fillFromHost(tags, [&](const auto& h) {
    for (int e = 0; e < nElem_; ++e) h(e) = (e < 2) ? kElementTypePMin : kElementTypePMax;
  });

  DGPAdaptiveSolverT tagged_solver;
  tagged_solver.setElementTags(tags);
  tagged_solver.computeFEInit(*mesh_, {0.0f, 0.0f, 0.0f}, false, 0.0f);

  // The Z-threshold cuts this 2x2x2 mesh along a horizontal plane, so it can only ever produce
  // 0, 4 or 8 pMin elements. A count of 2 can therefore only come from the tags.
  EXPECT_EQ(tagged_solver.getNumPMinElements(), 2);
  EXPECT_EQ(tagged_solver.getNumPMaxElements(), nElem_ - 2);
  EXPECT_GT(tagged_solver.getNumInterfaceFaces(), 0) << "a 2/6 split still has pMin/pMax interface faces";
}

TEST_F(DGPAdaptiveSolverAcousticTest, ComputeFEInit_IncompatibleMeshThrows) {
  // A ModelStruct of another order is a different C++ type from the solver's mesh type.
  // The dynamic_cast in computeFEInit must fail and throw.
  constexpr int kOtherOrder = (kOrder_max == 1) ? 2 : 1;
  model::CartesianStructBuilder<float, int, kOtherOrder> builder2(2, 2000.0f, 2, 2000.0f, 2, 2000.0f, false, false, 0.0,
                                                                  0.0, 0.0, -1.0, -1.0, -1.0, 0.0, 0.0, 0.0, false,
                                                                  0.0f);  // default parameters from the builder
  auto mesh2 = builder2.getModel(false);

  DGPAdaptiveSolverT fresh_solver;
  EXPECT_THROW(fresh_solver.computeFEInit(*mesh2, {0.0f, 0.0f, 0.0f}, false, 0.0f), std::runtime_error);
}

// ============================================================
// computeOneStep control flow
// ============================================================

TEST_F(DGPAdaptiveSolverAcousticTest, ComputeOneStep_Serial_DoesNotThrow) {
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f);
  EXPECT_NO_THROW(solver_.computeOneStep(0.001f, 0, data));
}

TEST_F(DGPAdaptiveSolverAcousticTest, ComputeOneStep_DistributedThrows) {
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f);
  data.isDistributed = true;
  EXPECT_THROW(solver_.computeOneStep(0.001f, 0, data), std::runtime_error);
}

// ============================================================
// Numerical invariants
// ============================================================

TEST_F(DGPAdaptiveSolverAcousticTest, ZeroFieldZeroSource_StaysZero) {
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f);
  solver_.computeOneStep(0.001f, 0, data);

  // After one step from p=0 with no source, p must remain 0.
  auto pmin_prev = toHost(data.m_wavefield.getPMinPreviousField(0));
  auto pmax_prev = toHost(data.m_wavefield.getPMaxPreviousField(0));
  for (int e = 0; e < nElem_; ++e) {
    for (int d = 0; d < kNDof_min; ++d) EXPECT_FLOAT_EQ(pmin_prev(e, d), 0.0f) << "elem=" << e << " dof=" << d;
    for (int d = 0; d < kNDof_max; ++d) EXPECT_FLOAT_EQ(pmax_prev(e, d), 0.0f) << "elem=" << e << " dof=" << d;
  }
}

TEST_F(DGPAdaptiveSolverAcousticTest, UniformFieldZeroSource_StaysUniform) {
  // p^n = p^{n-1} = 1 everywhere, no source.
  // DG stiffness of a constant field = 0 (consistency).
  // Interface flux and penalty are both 0 (no jump across faces).
  // Verlet: (2M*1 - 0 - (M - ½dt·D)*1) / (M + ½dt·D) = 1 analytically.
  auto data = makeData(1.0f, 1.0f, 1.0f, 1.0f);
  solver_.computeOneStep(0.001f, 0, data);

  auto pmin_prev = toHost(data.m_wavefield.getPMinPreviousField(0));
  auto pmax_prev = toHost(data.m_wavefield.getPMaxPreviousField(0));
  for (int e = 0; e < nElem_; ++e) {
    for (int d = 0; d < kNDof_min; ++d) EXPECT_NEAR(pmin_prev(e, d), 1.0f, 1e-4f) << "elem=" << e << " dof=" << d;
    for (int d = 0; d < kNDof_max; ++d) EXPECT_NEAR(pmax_prev(e, d), 1.0f, 1e-4f) << "elem=" << e << " dof=" << d;
  }
}

TEST_F(DGPAdaptiveSolverAcousticTest, NonzeroSourcePMin_FieldChangesAtSourceElem) {
  // A non-zero RHS term at element 0 with uniform weights must move the
  // solution away from zero at every DOF of that element.
  constexpr float kWavelet = 1.0f;
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f, /*nSample=*/1, /*srcElem=*/0, kWavelet);
  solver_.computeOneStep(0.001f, 0, data);

  // rhs_elem(0,d) = -kWavelet * (1/kNDof) < 0
  // Verlet (curr=prev=0): new_prev = -dt^2 * rhs / (M + ...) > 0
  auto pmin_prev = toHost(data.m_wavefield.getPMinPreviousField(0));
  for (int d = 0; d < kNDof_min; ++d) EXPECT_GT(pmin_prev(0, d), 0.0f) << "dof=" << d;
}

TEST_F(DGPAdaptiveSolverAcousticTest, NonzeroSourcePMax_FieldChangesAtSourceElem) {
  // A non-zero RHS term at element 0 with uniform weights must move the
  // solution away from zero at every DOF of that element.
  constexpr float kWavelet = 1.0f;
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f, /*nSample=*/1, /*srcElem=*/7, kWavelet);
  solver_.computeOneStep(0.001f, 0, data);

  // rhs_elem(0,d) = -kWavelet * (1/kNDof) < 0
  // Verlet (curr=prev=0): new_prev = -dt^2 * rhs / (M + ...) > 0
  auto pmax_prev = toHost(data.m_wavefield.getPMaxPreviousField(0));
  for (int d = 0; d < kNDof_max; ++d) EXPECT_GT(pmax_prev(7, d), 0.0f) << "dof=" << d;
}

TEST_F(DGPAdaptiveSolverAcousticTest, NoSourceElements_UnaffectedBySource) {
  // Elements other than the source element must remain zero when starting
  // from a zero initial field (the stiffness of the zero field is zero).
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f, /*nSample=*/1, /*srcElem=*/0, 1.0f);  // source in DG
  solver_.computeOneStep(0.001f, 0, data);

  // Elements != 0 should have zero field (the source kernel only writes
  // to element 0; interface flux from zero field is also zero).
  auto pmin_prev = toHost(data.m_wavefield.getPMinPreviousField(0));
  auto pmax_prev = toHost(data.m_wavefield.getPMaxPreviousField(0));
  for (int e = 1; e < nElem_; ++e) {
    for (int d = 0; d < kNDof_min; ++d) EXPECT_FLOAT_EQ(pmin_prev(e, d), 0.0f) << "elem=" << e << " dof=" << d;
    for (int d = 0; d < kNDof_max; ++d) EXPECT_FLOAT_EQ(pmax_prev(e, d), 0.0f) << "elem=" << e << " dof=" << d;
  }
}

// ============================================================
// Multi-step stability
// ============================================================

TEST_F(DGPAdaptiveSolverAcousticTest, MultipleSteps_NoNanOrInf) {
  constexpr int kNumSteps = 5;
  constexpr float kDt = 0.001f;

  auto p_min_Curr = allocateArray2D<arrayReal>(nElem_, kNDof_min, "pnPMinDGCurr");
  auto p_min_Prev = allocateArray2D<arrayReal>(nElem_, kNDof_min, "pnPMinDGPrev");
  auto p_max_Curr = allocateArray2D<arrayReal>(nNode_, kNDof_max, "pnPMaxDGCurr");
  auto p_max_Prev = allocateArray2D<arrayReal>(nNode_, kNDof_max, "pnPMaxDGPrev");
  auto rhsTerm_pmin = allocateArray2D<arrayReal>(1, kNumSteps, "rhsTermPMin");
  auto rhsTerm_pmax = allocateArray2D<arrayReal>(1, kNumSteps, "rhsTermPMax");
  auto rhsElem = allocateVector<vectorInt>(1, "rhsElem");
  auto rhsWeights_pmin = allocateArray2D<arrayReal>(1, kNDof_min, "rhsWeightsPMin");
  auto rhsWeights_pmax = allocateArray2D<arrayReal>(1, kNDof_max, "rhsWeightsPMax");

  Kokkos::deep_copy(rhsElem, 0);
  fillFromHost(rhsTerm_pmin, [&](const auto& h) {
    for (int t = 0; t < kNumSteps; ++t) h(0, t) = std::sin(t * 0.1f);
  });
  Kokkos::deep_copy(rhsTerm_pmax, rhsTerm_pmin);
  Kokkos::deep_copy(rhsWeights_pmin, 1.0f / kNDof_min);
  Kokkos::deep_copy(rhsWeights_pmax, 1.0f / kNDof_max);

  DGPAdaptiveWavefieldAcoustic wavefield(p_min_Prev, p_min_Curr, p_max_Prev, p_max_Curr);
  DGPAdaptiveRhsAcoustic rhs(rhsTerm_pmin, rhsTerm_pmax, rhsElem, rhsWeights_pmin, rhsWeights_pmax);

  DGPAdaptiveSolverData data(wavefield, rhs);

  for (int t = 0; t < kNumSteps; ++t) {
    ASSERT_NO_THROW(solver_.computeOneStep(kDt, t, data));
    data.swapWavefields();
  }

  auto pmin_curr = toHost(data.m_wavefield.getPMinCurrentField(0));
  auto pmax_curr = toHost(data.m_wavefield.getPMaxCurrentField(0));
  for (int e = 0; e < nElem_; ++e) {
    for (int d = 0; d < kNDof_min; ++d)
      EXPECT_TRUE(std::isfinite(pmin_curr(e, d))) << "NaN/Inf at elem=" << e << " dof=" << d;
    for (int d = 0; d < kNDof_max; ++d)
      EXPECT_TRUE(std::isfinite(pmax_curr(e, d))) << "NaN/Inf at elem=" << e << " dof=" << d;
  }
}

// ============================================================
// Stub getters: must throw (not implemented for DG p-adaptive)
// ============================================================

TEST_F(DGPAdaptiveSolverAcousticTest, GettersThrowAsExpected) {
  EXPECT_THROW(solver_.getMassMatrixAcoustic(), std::runtime_error);
  EXPECT_THROW(solver_.getMassMatrixElastic(), std::runtime_error);
  EXPECT_THROW(solver_.getDampingMatrix(0), std::runtime_error);
  EXPECT_THROW(solver_.getForceVector(0), std::runtime_error);
}

// ============================================================
// outputSolutionValues
// ============================================================

TEST_F(DGPAdaptiveSolverAcousticTest, OutputSolutionValues_ArrayView_DoesNotCrash) {
  auto field_pmin = allocateArray2D<arrayReal>(nElem_, kNDof_min, "field");
  int t = 0, e = 0;
  EXPECT_NO_THROW(solver_.outputSolutionValues(t, e, field_pmin, "pressurePMin"));
}

TEST_F(DGPAdaptiveSolverAcousticTest, OutputSolutionValues_VectorView_DoesNotCrash) {
  // DG p-adaptive has no node-based (SEM) domain: this overload is a no-op stub.
  auto field_vec = allocateVector<vectorReal>(nNode_, "field_vec");
  int t = 0, e = 0;
  EXPECT_NO_THROW(solver_.outputSolutionValues(t, e, field_vec, "pressureVec"));
}

}  // namespace test
}  // namespace solver
