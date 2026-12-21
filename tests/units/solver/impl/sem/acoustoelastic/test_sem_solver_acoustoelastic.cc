#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <vector>

#include "Integrals.h"
#include "common_macros.h"
#include "data_type.h"
#include "device_view_access.h"
#include "model_struct.h"
#include "sem_solver_acoustoelastic.h"

#ifdef COMPILE_SEM

namespace solver {
namespace test {

using test_utils::fillFromHost;
using test_utils::fillFromList;
using test_utils::getAt;
using test_utils::setAt;
using test_utils::toHost;

// =============================================================================
// Order wrappers
// =============================================================================

struct Order1 {
  static constexpr int kOrder = 1;
};
struct Order2 {
  static constexpr int kOrder = 2;
};

using AEOrderTypes = ::testing::Types<Order1, Order2>;

// =============================================================================
// Helper: 1×1×2 bilayer mesh, IS_MODEL_ON_NODES = false.
//
//   element 0  (z ∈ [0, dz])    elastic   — vs=1500, rho=2000  → mu ≫ kMuTolerance
//   element 1  (z ∈ [dz, 2dz])  acoustic  — vs=0,    rho=1000  → mu = 0
//
// The (ORDER+1)² nodes at z=dz are shared by both elements → interface.
// =============================================================================

template <int ORDER>
model::ModelStruct<float, int, ORDER> makeBilayerMesh() {
  constexpr int kNumElems = 2;

  model::ModelStructData<float, int> d;
  d.ex_ = 1;
  d.ey_ = 1;
  d.ez_ = 2;
  d.dx_ = 1.0f;
  d.dy_ = 1.0f;
  d.dz_ = 1.0f;
  d.ox_ = 0.0f;
  d.oy_ = 0.0f;
  d.oz_ = 0.0f;
  d.isModelOnNodes_ = false;
  d.isElastic_ = false;

  // Filled on the host; the ModelStruct constructor copies them to the device.
  d.model_vp_element_ = allocateVector<dualVectorReal>(kNumElems, "vp");
  d.model_vs_element_ = allocateVector<dualVectorReal>(kNumElems, "vs");
  d.model_rho_element_ = allocateVector<dualVectorReal>(kNumElems, "rho");
  auto vp = d.model_vp_element_.view_host();
  auto vs = d.model_vs_element_.view_host();
  auto rho = d.model_rho_element_.view_host();
  vp(0) = 3000.0f;
  vs(0) = 1500.0f;
  rho(0) = 2000.0f;  // elastic
  vp(1) = 1500.0f;
  vs(1) = 0.0f;
  rho(1) = 1000.0f;  // acoustic
  d.model_vp_element_.modify_host();
  d.model_vs_element_.modify_host();
  d.model_rho_element_.modify_host();

  return model::ModelStruct<float, int, ORDER>(d);
}

// =============================================================================
// Fixture
// =============================================================================

template <typename OrderWrapper>
class AEsolverOnElemTest : public ::testing::Test {
 protected:
  static constexpr int kOrder = OrderWrapper::kOrder;
  /// DOF per element: (ORDER+1)^3
  static constexpr int kNdof = (kOrder + 1) * (kOrder + 1) * (kOrder + 1);
  static constexpr float kDt = 0.001f;
  static constexpr int kNumSamples = 10;

  using Mesh = model::ModelStruct<float, int, kOrder>;
  using Integral = typename IntegralTypeSelector<kOrder, IntegralType::MAKUTU>::type;
  using Solver = SEMsolverAcoustoElastic<kOrder, Integral, Mesh, false>;

  void SetUp() override {
    mesh_ = makeBilayerMesh<kOrder>();
    solver_.computeFEInit(mesh_, {0.0f, 0.0f, 0.0f}, false, 0.0f);
    nNodes_ = mesh_.getNumberOfNodes();

    p_prev_ = allocateVector<vectorReal>(nNodes_, "pPrev");
    p_curr_ = allocateVector<vectorReal>(nNodes_, "pCurr");
    ux_prev_ = allocateVector<vectorReal>(nNodes_, "uxPrev");
    ux_curr_ = allocateVector<vectorReal>(nNodes_, "uxCurr");
    uy_prev_ = allocateVector<vectorReal>(nNodes_, "uyPrev");
    uy_curr_ = allocateVector<vectorReal>(nNodes_, "uyCurr");
    uz_prev_ = allocateVector<vectorReal>(nNodes_, "uzPrev");
    uz_curr_ = allocateVector<vectorReal>(nNodes_, "uzCurr");
    p_pp_ = allocateVector<vectorReal>(nNodes_, "pPrevPrev");
    ux_pp_ = allocateVector<vectorReal>(nNodes_, "uxPrevPrev");
    uy_pp_ = allocateVector<vectorReal>(nNodes_, "uyPrevPrev");
    uz_pp_ = allocateVector<vectorReal>(nNodes_, "uzPrevPrev");
    zeroWavefields();

    rhs_term_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTerm");
    rhs_termx_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermX");
    rhs_termy_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermY");
    rhs_termz_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermZ");
    rhs_elem_ = allocateVector<vectorInt>(1, "rhsElem");
    rhs_wts_ = allocateArray2D<arrayReal>(1, kNdof, "rhsWts");
    Kokkos::deep_copy(rhs_elem_, 0);
    Kokkos::deep_copy(rhs_term_, 0.0f);
    Kokkos::deep_copy(rhs_termx_, 0.0f);
    Kokkos::deep_copy(rhs_termy_, 0.0f);
    Kokkos::deep_copy(rhs_termz_, 0.0f);
    Kokkos::deep_copy(rhs_wts_, 0.0f);
  }

  void zeroWavefields() {
    for (auto* v : {&p_prev_, &p_curr_, &ux_prev_, &ux_curr_, &uy_prev_, &uy_curr_, &uz_prev_, &uz_curr_, &p_pp_,
                    &ux_pp_, &uy_pp_, &uz_pp_})
      Kokkos::deep_copy(*v, 0.0f);
  }

  /// Build a DataStruct whose views alias the fixture wavefields/rhs.
  SEMsolverDataAcoustoElastic makeData() const {
    WavefieldAcoustoElastic wf(p_prev_, p_curr_, ux_prev_, ux_curr_, uy_prev_, uy_curr_, uz_prev_, uz_curr_);
    RhsAcoustoElastic rhs(rhs_term_, rhs_elem_, rhs_wts_, rhs_termx_, rhs_termy_, rhs_termz_);
    return SEMsolverDataAcoustoElastic(wf, rhs);
  }

  /// Same, but with the three-buffer wavefield the adjoint mode requires.
  SEMsolverDataAcoustoElastic makeAdjointData() const {
    WavefieldAcoustoElastic wf(p_pp_, p_prev_, p_curr_, ux_pp_, ux_prev_, ux_curr_, uy_pp_, uy_prev_, uy_curr_, uz_pp_,
                               uz_prev_, uz_curr_);
    RhsAcoustoElastic rhs(rhs_term_, rhs_elem_, rhs_wts_, rhs_termx_, rhs_termy_, rhs_termz_);
    return SEMsolverDataAcoustoElastic(wf, rhs);
  }

  Solver solver_;
  Mesh mesh_;
  int nNodes_{0};

  vectorReal p_prev_, p_curr_;
  vectorReal ux_prev_, ux_curr_;
  vectorReal uy_prev_, uy_curr_;
  vectorReal uz_prev_, uz_curr_;
  vectorReal p_pp_, ux_pp_, uy_pp_, uz_pp_;

  arrayReal rhs_term_, rhs_termx_, rhs_termy_, rhs_termz_;
  vectorInt rhs_elem_;
  arrayReal rhs_wts_;
};

TYPED_TEST_SUITE(AEsolverOnElemTest, AEOrderTypes);

// =============================================================================
// TagElements / TagNodes
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, TagElementsClassifiesOneAcousticOneElastic) {
  EXPECT_EQ(this->solver_.getNumAcousticElements(), 1);
  EXPECT_EQ(this->solver_.getNumElasticElements(), 1);
}

TYPED_TEST(AEsolverOnElemTest, TagNodesDetectsCorrectInterfaceNodeCount) {
  // 1×1 shared face between element 0 and element 1: (ORDER+1)^2 interface nodes.
  constexpr int kExpected = (TestFixture::kOrder + 1) * (TestFixture::kOrder + 1);
  EXPECT_EQ(this->solver_.getNumInterfaceNodes(), kExpected);
}

// =============================================================================
// Mass / damping matrices
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, AcousticMassMatrixNonZeroInDomain) {
  auto& m = this->solver_.getMassMatrixAcoustic();
  float total = 0.0f;
  auto h_m = toHost(m);
  for (int i = 0; i < this->nNodes_; ++i) total += h_m(i);
  EXPECT_GT(total, 0.0f);
}

TYPED_TEST(AEsolverOnElemTest, ElasticMassMatrixNonZeroInDomain) {
  auto& m = this->solver_.getMassMatrixElastic();
  float total = 0.0f;
  auto h_m = toHost(m);
  for (int i = 0; i < this->nNodes_; ++i) total += h_m(i);
  EXPECT_GT(total, 0.0f);
}

TYPED_TEST(AEsolverOnElemTest, DampingMatrixNonNegativeAbsorbingBC) {
  // computeDampingMatrix assembles absorbing-BC coefficients on boundary faces,
  // not a sponge — entries are always >= 0 and at least one boundary node is > 0.
  for (int c = 0; c < 4; ++c) {
    auto& d = this->solver_.getDampingMatrix(c);
    float total = 0.0f;
    auto h_d = toHost(d);
    for (int i = 0; i < this->nNodes_; ++i) {
      EXPECT_GE(h_d(i), 0.0f) << "component " << c << " node " << i;
      total += h_d(i);
    }
    EXPECT_GT(total, 0.0f) << "no absorbing-BC damping for component " << c;
  }
}

// =============================================================================
// resetGlobalVectors
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, ResetGlobalVectorsZerosForceArrays) {
  for (int c = 0; c < 4; ++c) {
    Kokkos::deep_copy(this->solver_.getForceVector(c), 1.0f);
  }
  this->solver_.resetGlobalVectors(this->nNodes_);
  FENCE
  for (int c = 0; c < 4; ++c) {
    auto& f = this->solver_.getForceVector(c);
    auto h_f = toHost(f);
    for (int i = 0; i < this->nNodes_; ++i) EXPECT_FLOAT_EQ(h_f(i), 0.0f) << "comp=" << c << " node=" << i;
  }
}

// =============================================================================
// Coupling coefficients (tested indirectly via ApplyCouplingAcousticToElastic)
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, CouplingCoeffZNonZeroForHorizontalInterface) {
  // Horizontal z-interface: normal is ±z → coupling modifies uz, not ux/uy.
  // Apply A→E with uniform p=1 from zero uz; at least one node must change.
  Kokkos::deep_copy(this->p_curr_, 1.0f);
  auto data = this->makeData();
  this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/false);
  FENCE
  float sum = 0.0f;
  auto h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) sum += std::fabs(h_uz_prev(i));
  EXPECT_GT(sum, 0.0f);
}

TYPED_TEST(AEsolverOnElemTest, CouplingCoeffXYZeroForHorizontalInterface) {
  // Horizontal z-interface: cx=cy=0 → ux and uy unchanged.
  Kokkos::deep_copy(this->p_curr_, 1.0f);
  auto data = this->makeData();
  this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/false);
  FENCE
  float sum_ux = 0.0f, sum_uy = 0.0f;
  auto h_ux_prev = toHost(this->ux_prev_);
  auto h_uy_prev = toHost(this->uy_prev_);
  for (int i = 0; i < this->nNodes_; ++i) {
    sum_ux += std::fabs(h_ux_prev(i));
    sum_uy += std::fabs(h_uy_prev(i));
  }
  EXPECT_NEAR(sum_ux, 0.0f, 1e-6f);
  EXPECT_NEAR(sum_uy, 0.0f, 1e-6f);
}

// =============================================================================
// ApplyCouplingAcousticToElastic
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, CouplingAEZeroPressureNoDisplacement) {
  // p=0 everywhere → coupling formula gives 0 increment.
  Kokkos::deep_copy(this->p_curr_, 0.0f);
  Kokkos::deep_copy(this->uz_prev_, 5.0f);
  auto data = this->makeData();
  this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/false);
  FENCE
  auto h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) EXPECT_FLOAT_EQ(h_uz_prev(i), 5.0f);
}

TYPED_TEST(AEsolverOnElemTest, CouplingAEDtScalingIsBoundedByTheDampedLaw) {
  // u += -dt^2*c*p*taper / (M_e + dt/2*C_e), the same denominator the Verlet
  // update applies to the physical RHS.  Doubling dt therefore multiplies the
  // correction by 4*(M_e + dt/2*C_e)/(M_e + dt*C_e), which is 4 undamped and
  // tends to 2 as the damping dominates.  Every node of this fixture sits on an
  // absorbing face, so only the bracket can be asserted here.
  Kokkos::deep_copy(this->p_curr_, 100.0f);

  {
    auto data = this->makeData();
    this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/false);
    FENCE
  }
  float delta1 = 0.0f;
  auto h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) delta1 += h_uz_prev(i);

  Kokkos::deep_copy(this->uz_prev_, 0.0f);
  {
    auto data = this->makeData();
    this->solver_.ApplyCouplingAcousticToElastic(2.0f * this->kDt, data, /*backward=*/false);
    FENCE
  }
  float delta2 = 0.0f;
  h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) delta2 += h_uz_prev(i);

  if (std::fabs(delta1) <= 1e-10f) GTEST_SKIP() << "coupling coefficient is zero; cannot verify the dt scaling";

  float const ratio = delta2 / delta1;
  EXPECT_GT(ratio, 2.0f);
  EXPECT_LE(ratio, 4.0f + 1e-4f);
}

// =============================================================================
// Backward (adjoint) coupling
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, CouplingAEBackwardCorrectsPrevPrevAndLeavesPrevAlone) {
  // The backward Verlet writes the new level into the prevPrev buffer, so the
  // traction correction must land there.  Before the fix the adjoint solid was
  // never driven and stayed identically zero.
  Kokkos::deep_copy(this->p_curr_, 1.0f);
  auto data = this->makeAdjointData();
  this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/true);
  FENCE
  float sum_pp = 0.0f, sum_prev = 0.0f;
  auto h_uz_pp = toHost(this->uz_pp_);
  auto h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) {
    sum_pp += std::fabs(h_uz_pp(i));
    sum_prev += std::fabs(h_uz_prev(i));
  }
  EXPECT_GT(sum_pp, 0.0f);
  EXPECT_FLOAT_EQ(sum_prev, 0.0f);
}

TYPED_TEST(AEsolverOnElemTest, CouplingAEBackwardAppliesSecondDifferenceOfPressure) {
  // Forward the solid is driven by p^n.  Backward the transpose drives it by
  // the second time difference of the adjoint pressure instead, the derivative
  // having moved off the fluid row.  Feeding the forward kernel the pressure
  // -(p_tt)/dt^2, which is what makes its own -dt^2 p^n factor reproduce that
  // difference, must therefore give the very same increment.
  constexpr float kPnew = 3.0f, kPn = 1.0f, kPother = -2.0f;
  float const second_diff = kPnew - 2.0f * kPn + kPother;
  float const dt2 = this->kDt * this->kDt;

  std::vector<float> fwd_inc(this->nNodes_);
  {
    auto data = this->makeData();
    Kokkos::deep_copy(this->p_curr_, -second_diff / dt2);
    this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/false);
    FENCE
    auto h_uz_prev = toHost(this->uz_prev_);
    for (int i = 0; i < this->nNodes_; ++i) fwd_inc[i] = h_uz_prev(i);
  }

  this->zeroWavefields();
  {
    auto data = this->makeAdjointData();
    Kokkos::deep_copy(this->p_pp_, kPnew);
    Kokkos::deep_copy(this->p_curr_, kPn);
    Kokkos::deep_copy(this->p_prev_, kPother);
    this->solver_.ApplyCouplingAcousticToElastic(this->kDt, data, /*backward=*/true);
    FENCE
  }

  float total = 0.0f;
  for (int i = 0; i < this->nNodes_; ++i) total += std::fabs(fwd_inc[i]);
  ASSERT_GT(total, 0.0f) << "no coupling happened, so the comparison proves nothing";
  auto h_uz_pp = toHost(this->uz_pp_);
  for (int i = 0; i < this->nNodes_; ++i)
    EXPECT_NEAR(h_uz_pp(i), fwd_inc[i], 1e-5f * std::fabs(fwd_inc[i]) + 1e-20f) << "node " << i;
}

TYPED_TEST(AEsolverOnElemTest, CouplingEABackwardReadsCurrentDisplacement) {
  // Backward the transpose feeds the fluid the adjoint displacement itself, at
  // level n: the second difference belongs to the forward direction only.  A
  // prevPrev displacement alone must therefore leave the pressure untouched.
  Kokkos::deep_copy(this->uz_pp_, 1.0f);
  {
    auto data = this->makeAdjointData();
    this->solver_.ApplyCouplingElasticToAcoustic(this->kDt, data, /*backward=*/true);
    FENCE
  }
  auto h_p_pp = toHost(this->p_pp_);
  for (int i = 0; i < this->nNodes_; ++i) EXPECT_FLOAT_EQ(h_p_pp(i), 0.0f) << "node " << i;

  // while the level-n displacement does move it, into prevPrev.
  this->zeroWavefields();
  Kokkos::deep_copy(this->uz_curr_, 1.0f);
  {
    auto data = this->makeAdjointData();
    this->solver_.ApplyCouplingElasticToAcoustic(this->kDt, data, /*backward=*/true);
    FENCE
  }
  float sum_p_pp = 0.0f, sum_p_prev = 0.0f;
  h_p_pp = toHost(this->p_pp_);
  auto h_p_prev = toHost(this->p_prev_);
  for (int i = 0; i < this->nNodes_; ++i) {
    sum_p_pp += std::fabs(h_p_pp(i));
    sum_p_prev += std::fabs(h_p_prev(i));
  }
  EXPECT_GT(sum_p_pp, 0.0f);
  EXPECT_FLOAT_EQ(sum_p_prev, 0.0f);
}

TYPED_TEST(AEsolverOnElemTest, InterfaceCouplingBackwardExchangesEnergyBothWays) {
  // The composite step must move information in both directions, which is what
  // makes the coupled adjoint carry the fluid residual into the solid.
  // Backward the fluid reacts to the level-n displacement rather than to its
  // acceleration, so that level is the one that has to be excited here.
  Kokkos::deep_copy(this->p_curr_, 2.0f);
  Kokkos::deep_copy(this->uz_curr_, 1.0f);
  auto data = this->makeAdjointData();
  this->solver_.ApplyInterfaceCoupling(this->kDt, data, /*backward=*/true);
  FENCE
  float sum_u = 0.0f, sum_p = 0.0f;
  auto h_uz_pp = toHost(this->uz_pp_);
  auto h_p_pp = toHost(this->p_pp_);
  for (int i = 0; i < this->nNodes_; ++i) {
    sum_u += std::fabs(h_uz_pp(i));
    sum_p += std::fabs(h_p_pp(i));
  }
  EXPECT_GT(sum_u, 0.0f) << "fluid pressure did not drive the solid";
  EXPECT_GT(sum_p, 0.0f) << "solid acceleration did not react on the fluid";
}

// =============================================================================
// ApplyCouplingElasticToAcoustic
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, CouplingEAZeroDisplacementNoEffect) {
  // u^{n+1}=u^n=u^{n-1}=0 → FD(u)=0 → p unchanged.
  auto data = this->makeData();
  this->solver_.ApplyCouplingElasticToAcoustic(this->kDt, data, /*backward=*/false);
  FENCE
  auto h_p_prev = toHost(this->p_prev_);
  for (int i = 0; i < this->nNodes_; ++i) EXPECT_FLOAT_EQ(h_p_prev(i), 0.0f);
}

TYPED_TEST(AEsolverOnElemTest, CouplingEANonZeroAccelerationChangesP) {
  // uz_prev (= u^{n+1}) = 1, uz_curr (= u^n) = 0, nm1 = 0 (initialized by TagNodes)
  // FD_z = 1 - 0 + 0 = 1 ≠ 0 → pressure at interface nodes must change.
  Kokkos::deep_copy(this->uz_prev_, 1.0f);
  Kokkos::deep_copy(this->uz_curr_, 0.0f);
  auto data = this->makeData();
  this->solver_.ApplyCouplingElasticToAcoustic(this->kDt, data, /*backward=*/false);
  FENCE
  float sum_p = 0.0f;
  auto h_p_prev = toHost(this->p_prev_);
  for (int i = 0; i < this->nNodes_; ++i) sum_p += std::fabs(h_p_prev(i));
  EXPECT_GT(sum_p, 0.0f);
}

// =============================================================================
// computeOneStep
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, ComputeOneStepDoesNotCrash) {
  auto data = this->makeData();
  EXPECT_NO_THROW(this->solver_.computeOneStep(this->kDt, 0, data));
}

TYPED_TEST(AEsolverOnElemTest, ComputeOneStepZeroFieldsStayNearZero) {
  // No source, zero IC → fields remain near zero after one step.
  auto data = this->makeData();
  this->solver_.computeOneStep(this->kDt, 0, data);
  FENCE
  float max_p = 0.0f, max_uz = 0.0f;
  auto h_p_prev = toHost(this->p_prev_);
  auto h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) {
    max_p = std::fmax(max_p, std::fabs(h_p_prev(i)));
    max_uz = std::fmax(max_uz, std::fabs(h_uz_prev(i)));
  }
  EXPECT_NEAR(max_p, 0.0f, 1e-10f);
  EXPECT_NEAR(max_uz, 0.0f, 1e-10f);
}

TYPED_TEST(AEsolverOnElemTest, ComputeOneStepRunsMultipleSteps) {
  auto data = this->makeData();
  for (int t = 0; t < this->kNumSamples; ++t) EXPECT_NO_THROW(this->solver_.computeOneStep(this->kDt, t, data));
}

// =============================================================================
// computeForces / updateSolutionForward
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, ComputeForcesDoesNotCrash) {
  auto data = this->makeData();
  EXPECT_NO_THROW(this->solver_.computeForces(this->kDt, 0, data));
}

TYPED_TEST(AEsolverOnElemTest, updateSolutionForwardWith2BuffersWorks) {
  auto data = this->makeData();
  EXPECT_NO_THROW(this->solver_.updateSolutionForward(this->kDt, data));
}

TYPED_TEST(AEsolverOnElemTest, updateSolutionForwardWith3BuffersThrows) {
  // Allocate prevprev buffers for 3-buffer mode
  auto p_prevprev = allocateVector<vectorReal>(this->nNodes_, "pPrevPrev");
  auto ux_prevprev = allocateVector<vectorReal>(this->nNodes_, "uxPrevPrev");
  auto uy_prevprev = allocateVector<vectorReal>(this->nNodes_, "uyPrevPrev");
  auto uz_prevprev = allocateVector<vectorReal>(this->nNodes_, "uzPrevPrev");
  Kokkos::deep_copy(p_prevprev, 0.0f);
  Kokkos::deep_copy(ux_prevprev, 0.0f);
  Kokkos::deep_copy(uy_prevprev, 0.0f);
  Kokkos::deep_copy(uz_prevprev, 0.0f);
  WavefieldAcoustoElastic wf(p_prevprev, this->p_prev_, this->p_curr_, ux_prevprev, this->ux_prev_, this->ux_curr_,
                             uy_prevprev, this->uy_prev_, this->uy_curr_, uz_prevprev, this->uz_prev_, this->uz_curr_);
  RhsAcoustoElastic rhs(this->rhs_term_, this->rhs_elem_, this->rhs_wts_, this->rhs_termx_, this->rhs_termy_,
                        this->rhs_termz_);
  SEMsolverDataAcoustoElastic data(wf, rhs);
  EXPECT_THROW(this->solver_.updateSolutionForward(this->kDt, data), std::runtime_error);
}

TYPED_TEST(AEsolverOnElemTest, updateSolutionBackwardWith2BuffersThrows) {
  auto data = this->makeData();
  EXPECT_THROW(this->solver_.updateSolutionBackward(this->kDt, data), std::runtime_error);
}

TYPED_TEST(AEsolverOnElemTest, updateSolutionBackwardWith3BuffersWorks) {
  // Allocate prevprev buffers for 3-buffer mode
  auto p_prevprev = allocateVector<vectorReal>(this->nNodes_, "pPrevPrev");
  auto ux_prevprev = allocateVector<vectorReal>(this->nNodes_, "uxPrevPrev");
  auto uy_prevprev = allocateVector<vectorReal>(this->nNodes_, "uyPrevPrev");
  auto uz_prevprev = allocateVector<vectorReal>(this->nNodes_, "uzPrevPrev");
  Kokkos::deep_copy(p_prevprev, 0.0f);
  Kokkos::deep_copy(ux_prevprev, 0.0f);
  Kokkos::deep_copy(uy_prevprev, 0.0f);
  Kokkos::deep_copy(uz_prevprev, 0.0f);
  WavefieldAcoustoElastic wf(p_prevprev, this->p_prev_, this->p_curr_, ux_prevprev, this->ux_prev_, this->ux_curr_,
                             uy_prevprev, this->uy_prev_, this->uy_curr_, uz_prevprev, this->uz_prev_, this->uz_curr_);
  RhsAcoustoElastic rhs(this->rhs_term_, this->rhs_elem_, this->rhs_wts_, this->rhs_termx_, this->rhs_termy_,
                        this->rhs_termz_);
  SEMsolverDataAcoustoElastic data(wf, rhs);
  EXPECT_NO_THROW(this->solver_.updateSolutionBackward(this->kDt, data));
}

// =============================================================================
// The backward interface coupling is the ADJOINT of the forward one
//
// In the (u, p) variables the coupled operator is not symmetric, because the
// fluid row carries the second time derivative of the solid:
//
//   [ Me d_tt + Ke         C       ] [u]   [fu]
//   [   -C^T d_tt    Mf d_tt + Kf  ] [p] = [fp]
//
// Its transpose moves that derivative onto the solid row.  The adjoint-state
// gradient needs the transpose, so replaying the forward coupling backwards is
// wrong at interface nodes however time-reversible it looks -- and it is only
// wrong there, which is why the bulk gradient checks out while the seabed does
// not.  Writing Me, Mf for the lumped masses, the kernels must satisfy
//
//   Me * d u_new_d / d p^n     |fwd  ==  Mf * d p_new / d u^n_d     |bwd
//   Mf * d p_new   / d u_new_d |fwd  ==  Me * d u_new_d / d p_new   |bwd
//
// and both sides are the bare coupling coefficient, times -dt^2 for the first.
// A dropped dt^2 or a sign slip on either side breaks one of the identities.
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, BackwardInterfaceCouplingIsTheTransposeOfForward) {
  // Damping would make the two denominators differ and is not what is tested.
  for (int c = 0; c < 4; ++c) {
    auto damping = this->solver_.getDampingMatrix(c);
    Kokkos::deep_copy(damping, 0.0f);
  }
  auto M_e = this->solver_.getMassMatrixElastic();
  auto M_f = this->solver_.getMassMatrixAcoustic();
  auto cz = this->solver_.getInterfaceCouplingCoeff(2);

  // Pick an interface node from the coupling coefficient itself: it is non-zero
  // exactly there, so no private index list is needed.
  int node = -1;
  auto h_cz = toHost(cz);
  auto h_m_e = toHost(M_e);
  auto h_m_f = toHost(M_f);
  for (int i = 0; i < this->nNodes_ && node < 0; ++i)
    if (std::fabs(h_cz(i)) > 0.0f && h_m_e(i) > 0.0f && h_m_f(i) > 0.0f) node = i;
  ASSERT_GE(node, 0) << "no interface node carries a coupling coefficient";

  constexpr float kDtC = 1.0f;  // no stiffness here, so dt is free; keeps dt^2 visible

  auto fwd = this->makeData();
  auto bwd = this->makeAdjointData();

  // d u_new_z / d p^n, forward: the new displacement level lives in prev.
  this->zeroWavefields();
  setAt(this->p_curr_, 1.0f, node);
  this->solver_.ApplyInterfaceCoupling(kDtC, fwd, /*backward=*/false);
  float const dU_dP_fwd = getAt(this->uz_prev_, node);

  // d p_new / d u_new_z, forward.
  this->zeroWavefields();
  setAt(this->uz_prev_, 1.0f, node);
  this->solver_.ApplyInterfaceCoupling(kDtC, fwd, /*backward=*/false);
  float const dP_dU_fwd = getAt(this->p_prev_, node);

  // d p_new / d u^n_z, backward: the new level lives in prevPrev.
  this->zeroWavefields();
  setAt(this->uz_curr_, 1.0f, node);
  this->solver_.ApplyInterfaceCoupling(kDtC, bwd, /*backward=*/true);
  float const dP_dU_bwd = getAt(this->p_pp_, node);

  // d u_new_z / d p_new, backward.
  this->zeroWavefields();
  setAt(this->p_pp_, 1.0f, node);
  this->solver_.ApplyInterfaceCoupling(kDtC, bwd, /*backward=*/true);
  float const dU_dP_bwd = getAt(this->uz_pp_, node);

  ASSERT_NE(dU_dP_fwd, 0.0f) << "the fluid never reached the solid; test is vacuous";
  ASSERT_NE(dP_dU_fwd, 0.0f) << "the solid never reached the fluid; test is vacuous";

  float const lhs1 = getAt(M_e, node) * dU_dP_fwd;
  float const rhs1 = getAt(M_f, node) * dP_dU_bwd;
  float const lhs2 = getAt(M_f, node) * dP_dU_fwd;
  float const rhs2 = getAt(M_e, node) * dU_dP_bwd;

  EXPECT_NEAR(lhs1, rhs1, 1e-5f * std::fabs(lhs1))
      << "Me du/dp (fwd) != Mf dp/du (bwd): the adjoint solid forcing is wrong";
  EXPECT_NEAR(lhs2, rhs2, 1e-5f * std::fabs(lhs2))
      << "Mf dp/du (fwd) != Me du/dp (bwd): the adjoint fluid forcing is wrong";

  // Pin the closed forms too, so a matching pair of errors cannot pass.
  EXPECT_NEAR(lhs1, -kDtC * kDtC * getAt(cz, node), 1e-5f * std::fabs(lhs1));
  EXPECT_NEAR(lhs2, getAt(cz, node), 1e-5f * std::fabs(lhs2));
}

// =============================================================================
// Misc methods
// =============================================================================

TYPED_TEST(AEsolverOnElemTest, InitSpongeValuesDoesNotCrash) { EXPECT_NO_THROW(this->solver_.initSpongeValues()); }

TYPED_TEST(AEsolverOnElemTest, InitFEarraysDoesNotCrash) { EXPECT_NO_THROW(this->solver_.initFEarrays()); }

TYPED_TEST(AEsolverOnElemTest, OutputSolutionValuesDoesNotCrash) {
  int e = 1;  // acoustic element
  EXPECT_NO_THROW(this->solver_.outputSolutionValues(0, e, this->p_prev_, "pressure"));
}

TYPED_TEST(AEsolverOnElemTest, GetNumComponentsReturnsFour) { EXPECT_EQ(this->solver_.getNumComponents(), 4); }

TYPED_TEST(AEsolverOnElemTest, SetAnisotropyTypeDoesNotCrash) {
  EXPECT_NO_THROW(this->solver_.setAnisotropyType(model::AnisotropyType::kIso));
}

TYPED_TEST(AEsolverOnElemTest, SetSLSAttenuationDoesNotCrash) {
  auto ref = allocateVector<vectorReal>(2, "sls_ref_ae");
  fillFromList(ref, {6.28f, 62.8f});
  EXPECT_NO_THROW(this->solver_.setSLSAttenuation(ref));
}

TYPED_TEST(AEsolverOnElemTest, DataStructPrintDoesNotCrash) {
  auto data = this->makeData();
  EXPECT_NO_THROW(data.print());
}

TYPED_TEST(AEsolverOnElemTest, DataStructSwapWavefieldsDoesNotCrash) {
  auto data = this->makeData();
  EXPECT_NO_THROW(data.swapWavefields());
}

// =============================================================================
// Bilayer mesh helper — IS_MODEL_ON_NODES = true
//
//   Same 1×1×2 topology as makeBilayerMesh, but properties stored on nodes.
//   Interface nodes (shared z-layer at iz=ORDER) carry fluid props (>= conv.)
// =============================================================================

// vs_on_interface is stored on the shared plane only: the element type is
// probed at the element centre, so putting shear anywhere else in the fluid
// would turn that element elastic instead of exercising the interface.
template <int ORDER>
model::ModelStruct<float, int, ORDER> makeBilayerMeshOnNodes(float vs_on_interface = 0.0f) {
  int const nx = ORDER + 1, ny = ORDER + 1, nz = 2 * ORDER + 1;
  int const nNodes = nx * ny * nz;

  model::ModelStructData<float, int> d;
  d.ex_ = 1;
  d.ey_ = 1;
  d.ez_ = 2;
  d.dx_ = 1.0f;
  d.dy_ = 1.0f;
  d.dz_ = 1.0f;
  d.ox_ = 0.0f;
  d.oy_ = 0.0f;
  d.oz_ = 0.0f;
  d.isModelOnNodes_ = true;
  d.isElastic_ = false;

  // Filled on the host; the ModelStruct constructor copies them to the device.
  d.model_vp_node_ = allocateVector<dualVectorReal>(nNodes, "vp_node_n");
  d.model_vs_node_ = allocateVector<dualVectorReal>(nNodes, "vs_node_n");
  d.model_rho_node_ = allocateVector<dualVectorReal>(nNodes, "rho_node_n");
  auto vp_node = d.model_vp_node_.view_host();
  auto vs_node = d.model_vs_node_.view_host();
  auto rho_node = d.model_rho_node_.view_host();

  for (int iz = 0; iz < nz; ++iz)
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix) {
        int const n = ix + nx * (iy + ny * iz);
        if (iz < ORDER) {
          vp_node(n) = 3000.0f;
          vs_node(n) = 1500.0f;
          rho_node(n) = 2000.0f;
        } else {
          vp_node(n) = 1500.0f;
          vs_node(n) = (iz == ORDER) ? vs_on_interface : 0.0f;
          rho_node(n) = 1000.0f;
        }
      }
  d.model_vp_node_.modify_host();
  d.model_vs_node_.modify_host();
  d.model_rho_node_.modify_host();

  return model::ModelStruct<float, int, ORDER>(d);
}

// =============================================================================
// Fixture — IS_MODEL_ON_NODES = true
// =============================================================================

template <typename OrderWrapper>
class AEsolverOnNodesTest : public ::testing::Test {
 protected:
  static constexpr int kOrder = OrderWrapper::kOrder;
  static constexpr int kNdof = (kOrder + 1) * (kOrder + 1) * (kOrder + 1);
  static constexpr float kDt = 0.001f;
  static constexpr int kNumSamples = 10;

  using Mesh = model::ModelStruct<float, int, kOrder>;
  using Integral = typename IntegralTypeSelector<kOrder, IntegralType::MAKUTU>::type;
  using Solver = SEMsolverAcoustoElastic<kOrder, Integral, Mesh, true>;

  void SetUp() override {
    mesh_ = makeBilayerMeshOnNodes<kOrder>();
    solver_.computeFEInit(mesh_, {0.0f, 0.0f, 0.0f}, false, 0.0f);
    nNodes_ = mesh_.getNumberOfNodes();

    p_prev_ = allocateVector<vectorReal>(nNodes_, "pPrev_n");
    p_curr_ = allocateVector<vectorReal>(nNodes_, "pCurr_n");
    ux_prev_ = allocateVector<vectorReal>(nNodes_, "uxPrev_n");
    ux_curr_ = allocateVector<vectorReal>(nNodes_, "uxCurr_n");
    uy_prev_ = allocateVector<vectorReal>(nNodes_, "uyPrev_n");
    uy_curr_ = allocateVector<vectorReal>(nNodes_, "uyCurr_n");
    uz_prev_ = allocateVector<vectorReal>(nNodes_, "uzPrev_n");
    uz_curr_ = allocateVector<vectorReal>(nNodes_, "uzCurr_n");
    Kokkos::deep_copy(p_prev_, 0.0f);
    Kokkos::deep_copy(p_curr_, 0.0f);
    Kokkos::deep_copy(ux_prev_, 0.0f);
    Kokkos::deep_copy(ux_curr_, 0.0f);
    Kokkos::deep_copy(uy_prev_, 0.0f);
    Kokkos::deep_copy(uy_curr_, 0.0f);
    Kokkos::deep_copy(uz_prev_, 0.0f);
    Kokkos::deep_copy(uz_curr_, 0.0f);

    rhs_term_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTerm_n");
    rhs_termx_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermX_n");
    rhs_termy_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermY_n");
    rhs_termz_ = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermZ_n");
    rhs_elem_ = allocateVector<vectorInt>(1, "rhsElem_n");
    rhs_wts_ = allocateArray2D<arrayReal>(1, kNdof, "rhsWts_n");
    Kokkos::deep_copy(rhs_elem_, 0);
    Kokkos::deep_copy(rhs_term_, 0.0f);
    Kokkos::deep_copy(rhs_termx_, 0.0f);
    Kokkos::deep_copy(rhs_termy_, 0.0f);
    Kokkos::deep_copy(rhs_termz_, 0.0f);
    Kokkos::deep_copy(rhs_wts_, 0.0f);
  }

  SEMsolverDataAcoustoElastic makeData() const {
    WavefieldAcoustoElastic wf(p_prev_, p_curr_, ux_prev_, ux_curr_, uy_prev_, uy_curr_, uz_prev_, uz_curr_);
    RhsAcoustoElastic rhs(rhs_term_, rhs_elem_, rhs_wts_, rhs_termx_, rhs_termy_, rhs_termz_);
    return SEMsolverDataAcoustoElastic(wf, rhs);
  }

  Solver solver_;
  Mesh mesh_;
  int nNodes_{0};

  vectorReal p_prev_, p_curr_;
  vectorReal ux_prev_, ux_curr_;
  vectorReal uy_prev_, uy_curr_;
  vectorReal uz_prev_, uz_curr_;

  arrayReal rhs_term_, rhs_termx_, rhs_termy_, rhs_termz_;
  vectorInt rhs_elem_;
  arrayReal rhs_wts_;
};

TYPED_TEST_SUITE(AEsolverOnNodesTest, AEOrderTypes);

TYPED_TEST(AEsolverOnNodesTest, TagElementsClassifiesOneAcousticOneElastic) {
  EXPECT_EQ(this->solver_.getNumAcousticElements(), 1);
  EXPECT_EQ(this->solver_.getNumElasticElements(), 1);
}

TYPED_TEST(AEsolverOnNodesTest, TagNodesDetectsCorrectInterfaceNodeCount) {
  constexpr int kExpected = (TestFixture::kOrder + 1) * (TestFixture::kOrder + 1);
  EXPECT_EQ(this->solver_.getNumInterfaceNodes(), kExpected);
}

TYPED_TEST(AEsolverOnNodesTest, ComputeOneStepDoesNotCrash) {
  auto data = this->makeData();
  EXPECT_NO_THROW(this->solver_.computeOneStep(this->kDt, 0, data));
}

TYPED_TEST(AEsolverOnNodesTest, ComputeOneStepZeroFieldsStayNearZero) {
  auto data = this->makeData();
  this->solver_.computeOneStep(this->kDt, 0, data);
  FENCE
  float max_p = 0.0f, max_uz = 0.0f;
  auto h_p_prev = toHost(this->p_prev_);
  auto h_uz_prev = toHost(this->uz_prev_);
  for (int i = 0; i < this->nNodes_; ++i) {
    max_p = std::fmax(max_p, std::fabs(h_p_prev(i)));
    max_uz = std::fmax(max_uz, std::fabs(h_uz_prev(i)));
  }
  EXPECT_NEAR(max_p, 0.0f, 1e-10f);
  EXPECT_NEAR(max_uz, 0.0f, 1e-10f);
}

TYPED_TEST(AEsolverOnNodesTest, ComputeForcesDoesNotCrash) {
  auto data = this->makeData();
  EXPECT_NO_THROW(this->solver_.computeForces(this->kDt, 0, data));
}

TYPED_TEST(AEsolverOnNodesTest, MassMatricesNonZero) {
  float total_a = 0.0f, total_e = 0.0f;
  auto& ma = this->solver_.getMassMatrixAcoustic();
  auto& me = this->solver_.getMassMatrixElastic();
  auto h_ma = toHost(ma);
  auto h_me = toHost(me);
  for (int i = 0; i < this->nNodes_; ++i) {
    total_a += h_ma(i);
    total_e += h_me(i);
  }
  EXPECT_GT(total_a, 0.0f);
  EXPECT_GT(total_e, 0.0f);
}

// =============================================================================
// Interface property convention and coupling scheme
// =============================================================================

namespace {

/// Run a few coupled steps from a seeded pressure pulse and return the
/// resulting pressure and vertical displacement.
template <int ORDER, typename SolverT, typename MeshT>
void runSeededSteps(float vs_on_interface, std::vector<float>& p_out, std::vector<float>& uz_out, float dt = 2.0e-4f) {
  constexpr int kNdof = (ORDER + 1) * (ORDER + 1) * (ORDER + 1);
  constexpr int kNumSamples = 4;

  MeshT mesh = makeBilayerMeshOnNodes<ORDER>(vs_on_interface);
  SolverT solver;
  solver.setInterfacePropertyConvention(utils::enums::interfacePropertyConvention::kSharedOnInterfaceNodes);
  solver.computeFEInit(mesh, {0.0f, 0.0f, 0.0f}, false, 0.0f);

  int const n = mesh.getNumberOfNodes();
  auto p_prev = allocateVector<vectorReal>(n, "pPrev_c");
  auto p_curr = allocateVector<vectorReal>(n, "pCurr_c");
  auto ux_prev = allocateVector<vectorReal>(n, "uxPrev_c");
  auto ux_curr = allocateVector<vectorReal>(n, "uxCurr_c");
  auto uy_prev = allocateVector<vectorReal>(n, "uyPrev_c");
  auto uy_curr = allocateVector<vectorReal>(n, "uyCurr_c");
  auto uz_prev = allocateVector<vectorReal>(n, "uzPrev_c");
  auto uz_curr = allocateVector<vectorReal>(n, "uzCurr_c");
  // A smooth, non-symmetric seed so every coupling term is exercised.
  auto seed = [&](vectorReal view, float factor) {
    fillFromHost(view, [&](const auto& h) {
      for (int i = 0; i < n; ++i) h(i) = factor * static_cast<float>(i % 7) / 7.0f;
    });
  };
  seed(p_prev, 1.0f);
  seed(p_curr, 1.0f);
  seed(ux_prev, 0.5f);
  seed(ux_curr, 0.5f);
  seed(uy_prev, -0.25f);
  seed(uy_curr, -0.25f);
  seed(uz_prev, 0.75f);
  seed(uz_curr, 0.75f);

  auto rhs_term = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTerm_c");
  auto rhs_termx = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermX_c");
  auto rhs_termy = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermY_c");
  auto rhs_termz = allocateArray2D<arrayReal>(1, kNumSamples, "rhsTermZ_c");
  auto rhs_elem = allocateVector<vectorInt>(1, "rhsElem_c");
  auto rhs_wts = allocateArray2D<arrayReal>(1, kNdof, "rhsWts_c");
  Kokkos::deep_copy(rhs_elem, 0);
  Kokkos::deep_copy(rhs_term, 0.0f);
  Kokkos::deep_copy(rhs_termx, 0.0f);
  Kokkos::deep_copy(rhs_termy, 0.0f);
  Kokkos::deep_copy(rhs_termz, 0.0f);
  Kokkos::deep_copy(rhs_wts, 0.0f);

  WavefieldAcoustoElastic wf(p_prev, p_curr, ux_prev, ux_curr, uy_prev, uy_curr, uz_prev, uz_curr);
  RhsAcoustoElastic rhs(rhs_term, rhs_elem, rhs_wts, rhs_termx, rhs_termy, rhs_termz);
  SEMsolverDataAcoustoElastic data(wf, rhs);

  solver.computeForces(dt, 0, data);
  FENCE
  solver.updateSolutionForward(dt, data);
  FENCE

  auto p_host = toHost(p_prev);
  auto uz_host = toHost(uz_prev);
  p_out.assign(p_host.data(), p_host.data() + n);
  uz_out.assign(uz_host.data(), uz_host.data() + n);
}

}  // namespace

// Under the shared convention the interface node holds one state used by both
// sides, so the shear speed stored there is what the elastic kernel sees.  It
// must reach the solution: zeroing it removes the tangential stiffness that
// holds the interface together and the coupled run diverges.
TYPED_TEST(AEsolverOnNodesTest, SharedConventionPassesInterfaceShearToTheElasticKernel) {
  using MeshT = typename TestFixture::Mesh;
  using SolverT = typename TestFixture::Solver;
  constexpr int kOrder = TestFixture::kOrder;

  if constexpr (kOrder < 2) {
    // At order 1 the element centre is a corner, i.e. an interface node, so
    // the shear cannot be varied without also changing the element type.
    GTEST_SKIP() << "needs an element centre that is not on the interface";
  } else {
    std::vector<float> p_no_shear, uz_no_shear, p_shear, uz_shear;
    runSeededSteps<kOrder, SolverT, MeshT>(0.0f, p_no_shear, uz_no_shear);
    runSeededSteps<kOrder, SolverT, MeshT>(800.0f, p_shear, uz_shear);

    ASSERT_EQ(p_no_shear.size(), p_shear.size());
    double diff = 0.0;
    for (size_t i = 0; i < uz_no_shear.size(); ++i) diff += std::fabs(uz_shear[i] - uz_no_shear[i]);
    EXPECT_GT(diff, 0.0) << "the interface shear speed never reached the elastic kernel";
  }
}

// A solid side given per node must replace the one borrowed from a neighbouring
// node. The elastic mass on the interface is rescaled by rho_solid / rho_fluid,
// so a solid density of 2500 instead of the neighbour's 2000 scales it by 1.25.
TYPED_TEST(AEsolverOnNodesTest, SolidOnInterfaceNodesSetsTheInterfaceElasticMass) {
  using MeshT = typename TestFixture::Mesh;
  using SolverT = typename TestFixture::Solver;
  constexpr int kOrder = TestFixture::kOrder;
  constexpr int kN = kOrder + 1;

  MeshT mesh_borrowed = makeBilayerMeshOnNodes<kOrder>();
  SolverT borrowed;
  borrowed.computeFEInit(mesh_borrowed, {0.0f, 0.0f, 0.0f}, false, 0.0f);

  MeshT mesh_given = makeBilayerMeshOnNodes<kOrder>();
  int const n = mesh_given.getNumberOfNodes();
  auto vp = allocateVector<vectorReal>(n, "solidVp");
  auto vs = allocateVector<vectorReal>(n, "solidVs");
  auto rho = allocateVector<vectorReal>(n, "solidRho");
  Kokkos::deep_copy(vp, 3000.0f);
  Kokkos::deep_copy(vs, 1500.0f);
  Kokkos::deep_copy(rho, 2500.0f);
  SolverT given;
  given.setSolidOnInterfaceNodes(vp, vs, rho);
  given.computeFEInit(mesh_given, {0.0f, 0.0f, 0.0f}, false, 0.0f);
  FENCE

  auto& m_borrowed = borrowed.getMassMatrixElastic();
  auto& m_given = given.getMassMatrixElastic();
  auto h_borrowed = toHost(m_borrowed);
  auto h_given = toHost(m_given);
  for (int iy = 0; iy < kN; ++iy)
    for (int ix = 0; ix < kN; ++ix) {
      int const i = ix + kN * (iy + kN * kOrder);
      ASSERT_GT(h_borrowed(i), 0.0f);
      EXPECT_NEAR(h_given(i) / h_borrowed(i), 2500.0f / 2000.0f, 1e-5f) << "interface node " << i;
    }
}

namespace {

/// vp, vs and rho of every node as the device kernels read them.
template <typename MeshT>
std::array<std::vector<float>, 3> deviceNodeProps(const MeshT& mesh) {
  int const n = mesh.getNumberOfNodes();
  auto vp = allocateVector<vectorReal>(n, "propsVp");
  auto vs = allocateVector<vectorReal>(n, "propsVs");
  auto rho = allocateVector<vectorReal>(n, "propsRho");
  auto m = mesh;
  Kokkos::parallel_for(
      "readNodeProps", n, KOKKOS_LAMBDA(const int i) {
        vp(i) = m.getModelVpOnNodes(i);
        vs(i) = m.getModelVsOnNodes(i);
        rho(i) = m.getModelRhoOnNodes(i);
      });
  Kokkos::fence();
  std::array<std::vector<float>, 3> out;
  for (auto [k, v] : {std::pair{0, vp}, std::pair{1, vs}, std::pair{2, rho}}) {
    auto h = toHost(v);
    out[k].assign(h.data(), h.data() + n);
  }
  return out;
}

}  // namespace

// A gradient kernel that reads the model (TTI) must see the solid side of the interface nodes, as the
// elastic kernel does; between time steps the model holds the fluid side there (vs = 0).
TYPED_TEST(AEsolverOnNodesTest, InterfaceNodeSideSwapsTheSolidAndFluidProperties) {
  using MeshT = typename TestFixture::Mesh;
  using SolverT = typename TestFixture::Solver;
  constexpr int kOrder = TestFixture::kOrder;
  constexpr int kN = kOrder + 1;

  MeshT mesh = makeBilayerMeshOnNodes<kOrder>();
  int const n = mesh.getNumberOfNodes();
  auto vp = allocateVector<vectorReal>(n, "sideVp");
  auto vs = allocateVector<vectorReal>(n, "sideVs");
  auto rho = allocateVector<vectorReal>(n, "sideRho");
  Kokkos::deep_copy(vp, 3100.0f);
  Kokkos::deep_copy(vs, 1600.0f);
  Kokkos::deep_copy(rho, 2500.0f);
  SolverT solver;
  solver.setSolidOnInterfaceNodes(vp, vs, rho);
  solver.computeFEInit(mesh, {0.0f, 0.0f, 0.0f}, false, 0.0f);

  int const iface = kN * kN * kOrder;  // first node of the shared plane
  int const solid = 0;                 // a node of the solid element only
  solver.setInterfaceNodeSide(true);
  auto on_solid = deviceNodeProps(mesh);
  solver.setInterfaceNodeSide(false);
  auto on_fluid = deviceNodeProps(mesh);

  for (int i = iface; i < iface + kN * kN; ++i) {
    EXPECT_FLOAT_EQ(on_solid[0][i], 3100.0f) << "node " << i;
    EXPECT_FLOAT_EQ(on_solid[1][i], 1600.0f) << "node " << i;
    EXPECT_FLOAT_EQ(on_solid[2][i], 2500.0f) << "node " << i;
    EXPECT_FLOAT_EQ(on_fluid[0][i], 1500.0f) << "node " << i;
    EXPECT_FLOAT_EQ(on_fluid[1][i], 0.0f) << "node " << i;
    EXPECT_FLOAT_EQ(on_fluid[2][i], 1000.0f) << "node " << i;
  }
  for (auto const& props : {on_solid, on_fluid}) {
    EXPECT_FLOAT_EQ(props[0][solid], 3000.0f);
    EXPECT_FLOAT_EQ(props[1][solid], 1500.0f);
    EXPECT_FLOAT_EQ(props[2][solid], 2000.0f);
  }
}

}  // namespace test
}  // namespace solver

#endif  // COMPILE_SEM
