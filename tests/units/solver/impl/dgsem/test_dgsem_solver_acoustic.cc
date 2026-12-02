/**
 * @file test_dgsem_solver_acoustic.cc
 * @brief Integration and kernel tests for DGSEMsolver (acoustic, lowest compiled order).
 *
 * The solver is directly instantiated with ModelStruct<float,int,ORDER> so all
 * template specialisations in dg_solver_impl.h are exercised without going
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
#include "dgsem_solver_data.h"
#include "dgsem_solver_impl.h"
#include "model_struct.h"
#include "solver_test_orders.h"

namespace solver {
namespace test {

using test_utils::fillFromHost;
using test_utils::setAt;
using test_utils::toHost;

// ============================================================
// Type aliases for the DG-SEM acoustic solver on structured mesh, at the lowest compiled order
// ============================================================

static constexpr int kOrder = test_utils::kMinCompiledOrder;
static constexpr int kNDof = (kOrder + 1) * (kOrder + 1) * (kOrder + 1);

using MeshType = model::ModelStruct<float, int, kOrder>;
using IntType = typename IntegralTypeSelector<kOrder, IntegralType::MAKUTU>::type;
using DGSEMSolverT = DGSEMsolver<kOrder, IntType, MeshType, false, physicType::kAcoustic>;

// ============================================================
// Fixture
// ============================================================

class DGSEMsolverAcousticTest : public ::testing::Test {
 protected:
  void SetUp() override {
    model::CartesianStructBuilder<float, int, kOrder> builder(2, 2000.0f, 2, 2000.0f, 2, 2000.0f, false, false, 0.0,
                                                              0.0, 0.0, -1.0, -1.0, -1.0, 0.0, 0.0, 0.0, false,
                                                              0.0f,      // default parameters from the builder
                                                              1000.0f);  // DgSemBoundaryZ
    mesh_ = builder.getModel(false);
    nElem_ = mesh_->getNumberOfElements();  // 8 here
    nNode_ = mesh_->getNumberOfNodes();
    solver_.computeFEInit(*mesh_, {0.0f, 0.0f, 0.0f}, false, 0.0f);
  }

  /**
   * @brief Build a DGSEMsolverData with uniform initial field values
   *        and an optional single point source.
   *
   * @param pCurrVal  Uniform initial value for pnCurr.
   * @param pPrevVal  Uniform initial value for pnPrev.
   * @param nSample   Number of time samples in the RHS term (0 = no source).
   * @param srcElem   Source element index (ignored when nSample == 0).
   * @param wavelet   Constant wavelet value for all time samples (ignored when nSample == 0).
   */
  DGSEMsolverData makeData(float p_dg_CurrVal, float p_dg_PrevVal, float p_sem_CurrVal, float p_sem_PrevVal,
                           int nSample = 0, int srcElem = 0, float wavelet = 0.0f) {
    auto p_dg_Curr = allocateArray2D<arrayReal>(nElem_, kNDof, "pCurrDG");
    auto p_dg_Prev = allocateArray2D<arrayReal>(nElem_, kNDof, "pPrevDG");
    auto p_sem_Curr = allocateVector<vectorReal>(nNode_, "pCurrSEM");
    auto p_sem_Prev = allocateVector<vectorReal>(nNode_, "pPrevSEM");

    Kokkos::deep_copy(p_dg_Curr, p_dg_CurrVal);
    Kokkos::deep_copy(p_dg_Prev, p_dg_PrevVal);
    Kokkos::deep_copy(p_sem_Curr, p_sem_CurrVal);
    Kokkos::deep_copy(p_sem_Prev, p_sem_PrevVal);
    int const nSrc = (nSample > 0) ? 1 : 0;
    auto rhsTerm_dg = allocateArray2D<arrayReal>(nSrc, (nSample > 0 ? nSample : 1), "rhsTermDG");
    auto rhsTerm_sem = allocateArray2D<arrayReal>(nSrc, (nSample > 0 ? nSample : 1), "rhsTermSEM");
    auto rhsElem = allocateVector<vectorInt>(nSrc, "rhsElem");
    auto rhsWeights = allocateArray2D<arrayReal>(nSrc, kNDof, "rhsWeights");

    if (nSrc > 0) {
      setAt(rhsElem, srcElem, 0);
      Kokkos::deep_copy(rhsTerm_dg, wavelet);
      Kokkos::deep_copy(rhsTerm_sem, wavelet);
      Kokkos::deep_copy(rhsWeights, 1.0f / kNDof);
    }

    DGSEMWavefieldAcoustic wavefield(p_dg_Prev, p_dg_Curr, p_sem_Prev, p_sem_Curr);
    DGSEMRhsAcoustic rhs(rhsTerm_dg, rhsTerm_sem, rhsElem, rhsWeights);
    return DGSEMsolverData(wavefield, rhs);
  }

  DGSEMSolverT solver_;
  std::shared_ptr<model::ModelApi<float, int>> mesh_;
  int nElem_, nNode_;
};

// ============================================================
// computeFEInit
// ============================================================

TEST_F(DGSEMsolverAcousticTest, ComputeFEInit_Succeeds) {
  // SetUp already calls computeFEInit; if it threw, the fixture would fail.
  EXPECT_EQ(nElem_, 8);
}

// Nothing else in this suite checks how the mesh was split between the two sub-solvers, so a
// fixture that put every element on one side would still pass every test below while leaving the
// whole DG/SEM coupling kernel unexecuted.
TEST_F(DGSEMsolverAcousticTest, ElementPartitionIsConsistent) {
  const int kNDG = solver_.getNumDGElements();
  const int kNSEm = solver_.getNumSEmElements();

  EXPECT_GT(kNDG, 0) << "no DG element: the coupling path is never taken";
  EXPECT_GT(kNSEm, 0) << "no SEM element: the coupling path is never taken";
  EXPECT_EQ(kNDG + kNSEm, nElem_) << "every element belongs to exactly one sub-solver";
  EXPECT_GT(solver_.getNumInterfaceFaces(), 0) << "a coupled mesh must have DG/SEM interface faces";
}

// TagElements() has two paths and the fixture only ever takes the Z-threshold one. The other path
// is what the pipelines use on deformed meshes, where probing a single node's Z no longer picks out
// the intended cut plane, so it needs a test of its own.
TEST_F(DGSEMsolverAcousticTest, SetElementTagsOverridesZThreshold) {
  auto tags = allocateVector<vectorInt>(nElem_, "elementTags");
  fillFromHost(tags, [&](const auto& h) {
    for (int e = 0; e < nElem_; ++e) h(e) = (e < 2) ? kElementTypeDG : kElementTypeSEM;
  });

  DGSEMSolverT tagged_solver;
  tagged_solver.setElementTags(tags);
  tagged_solver.computeFEInit(*mesh_, {0.0f, 0.0f, 0.0f}, false, 0.0f);

  // The Z-threshold cuts this 2x2x2 mesh along a horizontal plane, so it can only ever produce
  // 0, 4 or 8 DG elements. A count of 2 can therefore only come from the tags.
  EXPECT_EQ(tagged_solver.getNumDGElements(), 2);
  EXPECT_EQ(tagged_solver.getNumSEmElements(), nElem_ - 2);
  EXPECT_GT(tagged_solver.getNumInterfaceFaces(), 0) << "a 2/6 split still has DG/SEM interface faces";
}

TEST_F(DGSEMsolverAcousticTest, ComputeFEInit_IncompatibleMeshThrows) {
  // A ModelStruct of another order is a different C++ type from the solver's mesh type.
  // The dynamic_cast in computeFEInit must fail and throw.
  constexpr int kOtherOrder = (kOrder == 1) ? 2 : 1;
  model::CartesianStructBuilder<float, int, kOtherOrder> builder2(2, 2000.0f, 2, 2000.0f, 2, 2000.0f, false, false, 0.0,
                                                                  0.0, 0.0, -1.0, -1.0, -1.0, 0.0, 0.0, 0.0, false,
                                                                  0.0f,      // default parameters from the builder
                                                                  1000.0f);  // DgSemBoundaryZ
  auto mesh2 = builder2.getModel(false);

  DGSEMSolverT fresh_solver;
  EXPECT_THROW(fresh_solver.computeFEInit(*mesh2, {0.0f, 0.0f, 0.0f}, false, 0.0f), std::runtime_error);
}

// ============================================================
// computeOneStep control flow
// ============================================================

TEST_F(DGSEMsolverAcousticTest, ComputeOneStep_Serial_DoesNotThrow) {
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f);
  EXPECT_NO_THROW(solver_.computeOneStep(0.001f, 0, data));
}

TEST_F(DGSEMsolverAcousticTest, ComputeOneStep_DistributedThrows) {
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f);
  data.isDistributed = true;
  EXPECT_THROW(solver_.computeOneStep(0.001f, 0, data), std::runtime_error);
}

// ============================================================
// Numerical invariants
// ============================================================

TEST_F(DGSEMsolverAcousticTest, ZeroFieldZeroSource_StaysZero) {
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f);
  solver_.computeOneStep(0.001f, 0, data);

  // After one step from p=0 with no source, p must remain 0.
  auto dg_prev = toHost(data.m_wavefield.getDGPreviousField(0));
  auto sem_prev = toHost(data.m_wavefield.getSEMPreviousField(0));
  for (int e = 0; e < nElem_; ++e)
    for (int d = 0; d < kNDof; ++d) EXPECT_FLOAT_EQ(dg_prev(e, d), 0.0f) << "elem=" << e << " dof=" << d;
  for (int n = 0; n < nNode_; ++n) EXPECT_FLOAT_EQ(sem_prev(n), 0.0f) << "node=" << n;
}

TEST_F(DGSEMsolverAcousticTest, UniformFieldZeroSource_StaysUniform) {
  // p^n = p^{n-1} = 1 everywhere, no source.
  // DG stiffness of a constant field = 0 (consistency).
  // Interface flux and penalty are both 0 (no jump across faces).
  // Verlet: (2M*1 - 0 - (M - ½dt·D)*1) / (M + ½dt·D) = 1 analytically.
  auto data = makeData(1.0f, 1.0f, 1.0f, 1.0f);
  solver_.computeOneStep(0.001f, 0, data);

  auto dg_prev = toHost(data.m_wavefield.getDGPreviousField(0));
  auto sem_prev = toHost(data.m_wavefield.getSEMPreviousField(0));
  for (int e = 0; e < nElem_; ++e)
    for (int d = 0; d < kNDof; ++d) EXPECT_NEAR(dg_prev(e, d), 1.0f, 1e-4f) << "elem=" << e << " dof=" << d;
  for (int n = 0; n < nNode_; ++n) EXPECT_NEAR(sem_prev(n), 1.0f, 1e-4f) << "node=" << n;
}

TEST_F(DGSEMsolverAcousticTest, NonzeroSourceDG_FieldChangesAtSourceElem) {
  // A non-zero RHS term at element 0 with uniform weights must move the
  // solution away from zero at every DOF of that element.
  constexpr float kWavelet = 1.0f;
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f, /*nSample=*/1, /*srcElem=*/0, kWavelet);
  solver_.computeOneStep(0.001f, 0, data);

  // rhs_elem(0,d) = -kWavelet * (1/kNDof) < 0
  // Verlet (curr=prev=0): new_prev = -dt^2 * rhs / (M + ...) > 0
  auto dg_prev = toHost(data.m_wavefield.getDGPreviousField(0));
  for (int d = 0; d < kNDof; ++d) EXPECT_GT(dg_prev(0, d), 0.0f) << "dof=" << d;
}

TEST_F(DGSEMsolverAcousticTest, NonzeroSourceSEM_FieldChangesAtSourceElem) {
  // A non-zero RHS term at element 0 with uniform weights must move the
  // solution away from zero at every DOF of that element.
  constexpr float kWavelet = 1.0f;
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f, /*nSample=*/1, /*srcElem=*/7, kWavelet);
  solver_.computeOneStep(0.001f, 0, data);

  // rhs_elem(0,d) = -kWavelet * (1/kNDof) < 0
  // Verlet (curr=prev=0): new_prev = -dt^2 * rhs / (M + ...) > 0
  // The last global node is the top corner of element 7.
  EXPECT_GT(toHost(data.m_wavefield.getSEMPreviousField(0))(nNode_ - 1), 0.0f);
}

TEST_F(DGSEMsolverAcousticTest, NoSourceElements_UnaffectedBySource) {
  // Elements other than the source element must remain zero when starting
  // from a zero initial field (the stiffness of the zero field is zero).
  auto data = makeData(0.0f, 0.0f, 0.0f, 0.0f, /*nSample=*/1, /*srcElem=*/0, 1.0f);  // source in DG
  solver_.computeOneStep(0.001f, 0, data);

  // Elements != 0 should have zero field (the source kernel only writes
  // to element 0; interface flux from zero field is also zero).
  auto dg_prev = toHost(data.m_wavefield.getDGPreviousField(0));
  auto sem_prev = toHost(data.m_wavefield.getSEMPreviousField(0));
  for (int e = 1; e < nElem_; ++e)
    for (int d = 0; d < kNDof; ++d) EXPECT_FLOAT_EQ(dg_prev(e, d), 0.0f) << "elem=" << e << " dof=" << d;
  // SEM nodes (iz >= kOrder: interface layer and above) that do not touch element 0 should have zero field.
  // Element 0 spans the global node positions [0, kOrder] along each axis.
  constexpr int kNodesPerAxis = 2 * kOrder + 1;
  for (int n = 0; n < nNode_; ++n) {
    int const ix = n % kNodesPerAxis;
    int const iy = (n / kNodesPerAxis) % kNodesPerAxis;
    int const iz = n / (kNodesPerAxis * kNodesPerAxis);
    bool const touchesElem0 = ix <= kOrder && iy <= kOrder && iz <= kOrder;
    if (iz >= kOrder && !touchesElem0) EXPECT_FLOAT_EQ(sem_prev(n), 0.0f) << "node=" << n;
  }
}

// ============================================================
// Multi-step stability
// ============================================================

TEST_F(DGSEMsolverAcousticTest, MultipleSteps_NoNanOrInf) {
  constexpr int kNumSteps = 5;
  constexpr float kDt = 0.001f;

  auto p_dg_Curr = allocateArray2D<arrayReal>(nElem_, kNDof, "pCurrDG");
  auto p_dg_Prev = allocateArray2D<arrayReal>(nElem_, kNDof, "pPrevDG");
  auto p_sem_Curr = allocateVector<vectorReal>(nNode_, "pCurrSEM");
  auto p_sem_Prev = allocateVector<vectorReal>(nNode_, "pPrevSEM");
  auto rhsTerm_dg = allocateArray2D<arrayReal>(1, kNumSteps, "rhsTermDG");
  auto rhsTerm_sem = allocateArray2D<arrayReal>(1, kNumSteps, "rhsTermSEM");
  auto rhsElem = allocateVector<vectorInt>(1, "rhsElem");
  auto rhsWeights = allocateArray2D<arrayReal>(1, kNDof, "rhsWeights");

  Kokkos::deep_copy(rhsElem, 0);
  fillFromHost(rhsTerm_dg, [&](const auto& h) {
    for (int t = 0; t < kNumSteps; ++t) h(0, t) = std::sin(t * 0.1f);
  });
  Kokkos::deep_copy(rhsTerm_sem, rhsTerm_dg);
  Kokkos::deep_copy(rhsWeights, 1.0f / kNDof);

  DGSEMWavefieldAcoustic wavefield(p_dg_Prev, p_dg_Curr, p_sem_Prev, p_sem_Curr);
  DGSEMRhsAcoustic rhs(rhsTerm_dg, rhsTerm_sem, rhsElem, rhsWeights);

  DGSEMsolverData data(wavefield, rhs);

  for (int t = 0; t < kNumSteps; ++t) {
    ASSERT_NO_THROW(solver_.computeOneStep(kDt, t, data));
    data.swapWavefields();
  }

  auto dg_curr = toHost(data.m_wavefield.getDGCurrentField(0));
  auto sem_curr = toHost(data.m_wavefield.getSEMCurrentField(0));
  for (int e = 0; e < nElem_; ++e)
    for (int d = 0; d < kNDof; ++d)
      EXPECT_TRUE(std::isfinite(dg_curr(e, d))) << "NaN/Inf at elem=" << e << " dof=" << d;
  for (int n = 0; n < nNode_; ++n) EXPECT_TRUE(std::isfinite(sem_curr(n))) << "NaN/Inf at node=" << n;
}

// ============================================================
// Stub getters: must throw (not implemented for DG-SEM)
// ============================================================

TEST_F(DGSEMsolverAcousticTest, GettersThrowAsExpected) {
  EXPECT_THROW(solver_.getMassMatrixAcoustic(), std::runtime_error);
  EXPECT_THROW(solver_.getMassMatrixElastic(), std::runtime_error);
  EXPECT_THROW(solver_.getDampingMatrix(0), std::runtime_error);
  EXPECT_THROW(solver_.getForceVector(0), std::runtime_error);
}

// ============================================================
// outputSolutionValues
// ============================================================

TEST_F(DGSEMsolverAcousticTest, OutputSolutionValues_ArrayView_DoesNotCrash) {
  auto field_dg = allocateArray2D<arrayReal>(nElem_, kNDof, "field");
  int t = 0, e = 0;
  EXPECT_NO_THROW(solver_.outputSolutionValues(t, e, field_dg, "pressureDG"));
}

TEST_F(DGSEMsolverAcousticTest, OutputSolutionValues_VectorView_DoesNotCrash) {
  auto field_sem = allocateVector<vectorReal>(nNode_, "field_vec");
  int t = 0, e = 0;
  EXPECT_NO_THROW(solver_.outputSolutionValues(t, e, field_sem, "pressureSEM"));
}

}  // namespace test
}  // namespace solver
