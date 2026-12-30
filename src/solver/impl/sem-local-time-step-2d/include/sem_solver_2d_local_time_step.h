#ifndef FUNTIDES_SOLVER_IMPL_SEM_LOCAL_TIME_STEP_2D_INCLUDE_SEM_SOLVER_2D_LOCAL_TIME_STEP_H_
#define FUNTIDES_SOLVER_IMPL_SEM_LOCAL_TIME_STEP_2D_INCLUDE_SEM_SOLVER_2D_LOCAL_TIME_STEP_H_

#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "sem_2d_local_time_step_plan.h"
#include "sem_solver_2d.h"

namespace solver {

/**
 * @brief Experimental two-level (2:1) stabilized LF-LTS integrator.
 *
 * With lumped mass M, stiffness K and projection P onto fine nodes, the p=2
 * specialization of Grote/Michel/Sauter, arXiv:2005.13350v4, section 2.4, uses
 * B = K - a dt^2 K P M^-1 K, a = (2 delta^2 - 1)/(16 delta^2), delta = 1 + nu/4.
 * One global K application and one application on fine_support_elements suffice.
 * The recurrence is u_next = 2 u - u_prev - dt^2 M^-1 B u; the caller swaps fields.
 * Initialization and discreteEnergy() use this same symmetric modified operator.
 *
 * Sources (LF-LTS of Diaz and Grote, 2009, specialized to p=2): the source time functions are
 * sampled at the FINE step dt/2, sample 2n being the macro time t_n = n dt (rhs term of
 * extent >= 2 n_steps). With F_n = F(t_n), Fbar = (F(t_n + dt/2) + F(t_n - dt/2)) / 2 and
 * R = K u - F_n, the force of the macro step is
 *   R - P (Fbar - F_n) / 2 - a dt^2 K P M^-1 R,
 * the coarse part of the source frozen at t_n, the fine part averaged over the substeps.
 * F(t) = 0 for t < 0 (causal sources, start from rest). Without fine nodes this is Verlet at
 * dt with the samples 2n; with P = I and nu = 0 it equals Verlet at dt/2 with every sample.
 * Second order in time.
 *
 * Rigid walls, homogeneous free surfaces and first-order absorbing boundaries are supported.
 * Diagonal damping D uses the centered derivative D (u_next-u_prev)/(2 dt).
 * Sponge and adjoint runs are rejected. The plan's
 * geometric CFL estimate does NOT certify the spectrum of M^-1 B: choose a safe
 * step and validate the configuration. Reinitialize after model/geometry changes.
 *
 * Mesh distributed over MPI ranks: the step has two assemblies, so the nodes shared by the ranks are
 * summed twice. The caller sums the mass and damping matrices after computeFEInit, gives the shared
 * nodes that are fine on another rank to configureLocalTimeStep, then at each step:
 *   computeUncorrectedForces(dt, n, data);         sum the force vector over the ranks
 *   computeFineCorrection(n, data, correction);    sum correction over the ranks
 *   addFineCorrection(correction);  updateSolutionForward(dt, data);
 * computeForces, applyEffectiveStiffness and discreteEnergy only see the local elements.
 *
 * Kernel launchers are public for nvcc extended-lambda compatibility. Each template
 * instantiation lives in one generated translation unit, as for SEMsolver2D.
 */
template <int ORDER, bool IS_MODEL_ON_NODES>
class SEMsolver2DLocalTimeStep : public SEMsolver2D<ORDER, IS_MODEL_ON_NODES> {
 public:
  using Base = SEMsolver2D<ORDER, IS_MODEL_ON_NODES>;
  using MeshType = typename Base::MeshType;
  using Element = typename Base::Element;
  using DataType = typename Base::DataType;
  static constexpr int kN1d = Base::kN1d;
  static constexpr int kPointsPerElement = Base::kPointsPerElement;

  void computeFEInit(model::ModelApi<float, int>& mesh, const std::array<float, 3>& sponge_size, bool surface_sponge,
                     float taper_delta) override;

  /// Select a fixed macro step and build its fine/coarse partition. nu is in [0, 0.5].
  /// nu=0 is the original, unstabilized LTS scheme; default nu=0.01 adds stabilization.
  /// extra_fine_nodes: see buildSEM2DLocalTimeStepPlan (mesh distributed over MPI ranks).
  void configureLocalTimeStep(float coarse_dt, float cfl = 0.3f, float nu = 0.01f,
                              const std::vector<int>& extra_fine_nodes = {});

  /// Correction kernel with the geometric factors of the support elements precomputed at
  /// configuration (default), or recomputed at each step as the global stiffness of sem2d
  /// (to compare both integrators with the same element kernel).
  void setPrecomputedSupportMetric(bool enabled) { precomputed_support_metric_ = enabled; }

  const SEM2DLocalTimeStepPlan& getLocalTimeStepPlan() const {
    requireConfigured();
    return plan_;
  }

  /// Apply K to any nodal field, with homogeneous Dirichlet rows/columns projected out.
  /// Overwrites result; input and result must not overlap. No time-step configuration needed.
  void applyStiffness(const vectorReal& field, const vectorReal& result);

  /// Apply only the element contributions in fine_support_elements. Equals the full
  /// operator on fields supported on fine_nodes; for a general field it is a partial sum.
  void applyFineSupportStiffness(const vectorReal& field, const vectorReal& result);

  /// Apply B at the configured macro step, overwriting result. Uses internal scratch.
  void applyEffectiveStiffness(const vectorReal& field, const vectorReal& result);

  /// In place: r <- r - a dt^2 K P M^-1 r (fine-region correction of a residual r, for
  /// instance K u - F). Public only because nvcc requires public kernel launchers.
  void applyFineCorrection(const vectorReal& residual) { accumulateFineCorrection(residual, residual); }

  /// result <- result - a dt^2 K P M^-1 residual; result can be the residual itself.
  void accumulateFineCorrection(const vectorReal& residual, const vectorReal& result);

  /// Set the previous field at t=-dt from current u0 and optional initial velocity:
  /// u_prev = u0 - dt v0 - dt^2 M^-1 (B u0 + D v0) / 2. Empty velocity means zero velocity.
  /// Free-surface values are zeroed in both fields; the caller must not swap here.
  /// Sources are not used here: a run driven by sources starts from rest (zero fields), and
  /// then needs no call, as with SEMsolver2D.
  void initializePreviousField(DataType& data, const vectorReal& velocity = vectorReal());

  /// Force vector of the macro step timeSample = n: R - P (Fbar - F_n) / 2 - a dt^2 K P M^-1 R,
  /// R = K u - F_n, source samples 2n - 1, 2n, 2n + 1 at the fine step (see the class notes).
  /// @throws std::out_of_range If a source has no sample 2n + 1.
  void computeForces(const float& dt, const int& timeSample, Solver::DataStruct& data) override;

  /// First part of computeForces: the force vector becomes R = K u - F_n.
  void computeUncorrectedForces(float dt, int timeSample, Solver::DataStruct& data);
  /// Second part: correction = -P (Fbar - F_n) / 2 - a dt^2 K P M^-1 R (overwritten), R being the
  /// force vector, already summed over the ranks. correction has one entry per node.
  void computeFineCorrection(int timeSample, Solver::DataStruct& data, const vectorReal& correction);
  /// Force vector += correction, after its sum over the ranks.
  void addFineCorrection(const vectorReal& correction);
  /// The fine correction needs the assembled forces: no computation in two parts.
  bool hasSplitForces() const override { return false; }
  /// @throws std::runtime_error Always, see hasSplitForces().
  void computeForcesBegin(const float& dt, const int& timeSample, Solver::DataStruct& data,
                          const vectorInt& elements) override {
    Solver::computeForcesBegin(dt, timeSample, data, elements);
  }
  /// @throws std::runtime_error Always, see hasSplitForces().
  void computeForcesEnd(Solver::DataStruct& data, const vectorInt& elements) override {
    Solver::computeForcesEnd(data, elements);
  }
  void updateSolutionForward(const float& dt, Solver::DataStruct& data) override;
  void computeOneStep(const float& dt, const int& timeSample, Solver::DataStruct& data) override {
    computeForces(dt, timeSample, data);
    updateSolutionForward(dt, data);
  }

  /// E(n-1/2) = ((u-u_prev)^T M (u-u_prev)/dt^2 + u_prev^T B u)/2 (sources not included).
  /// Conserved without damping; with D>=0 its loss is dt*v_center^T D v_center per step.
  /// Positivity requires the actual spectral CFL condition.
  double discreteEnergy(const DataType& data);

  /// Internal assembly launcher: result = scale * K_e field summed over the elements, or
  /// result += ... with accumulate=true. elements contains validated mesh indices; all=true
  /// ignores that view. Free-surface (Dirichlet) masking is applied only in the elements
  /// that touch the free surface. Public only because nvcc requires public kernel launchers.
  void assembleStiffness(const vectorReal& field, const vectorReal& result, const vectorInt& elements, bool all,
                         float scale = 1.f, bool accumulate = false);

  /// Internal launcher of the correction: result -= factor * K field over the fine support
  /// elements, with their geometric factors precomputed at configuration. Public only because
  /// nvcc requires public kernel launchers.
  void subtractFineSupportStiffness(const vectorReal& field, const vectorReal& result, float factor);

  /// Internal launcher: precomputes w alpha B at the quadrature points of the support elements.
  void buildSupportMetric();

  /// Internal launcher: result -= P (Fbar - F_n) / 2 on the fine nodes for the macro step n.
  /// Public only because nvcc requires public kernel launchers.
  void applyFineSourceAverage(int macro_step, const DataType& data, const vectorReal& result);

 private:
  void requireInitialized() const {
    if (!initialized_) throw std::logic_error("SEM2D LTS: call computeFEInit first");
  }
  void requireConfigured() const {
    requireInitialized();
    if (!configured_) throw std::logic_error("SEM2D LTS: call configureLocalTimeStep first");
  }
  void validateFields(const vectorReal& field, const vectorReal& result) const;
  void validateData(const DataType& data) const;
  void validateStep(float dt, const DataType& data) const {
    requireConfigured();
    if (dt != plan_.coarse_dt) throw std::invalid_argument("SEM2D LTS: dt must equal the configured macro step");
    validateData(data);
  }

  MeshType mesh_;
  SEM2DLocalTimeStepPlan plan_{};
  vectorInt fine_nodes_, support_elements_;
  vectorInt fine_mask_;           // 1 on the fine nodes (projection P), 0 elsewhere
  vectorInt surface_elements_;    // 1 for the elements with a free-surface node
  vectorReal fine_acceleration_;  // M^-1 K u on the fine nodes, zero elsewhere (set at configuration)
  vectorReal energy_force_;
  // w_q alpha_q B_q (B in Voigt order xi xi, eta eta, xi eta) of the fine support elements,
  // index (item * kPointsPerElement + q) * 3 + c
  vectorReal support_metric_;
  float correction_factor_{0};  // a * coarse_dt^2
  bool precomputed_support_metric_{true};
  bool initialized_{false};
  bool configured_{false};
};

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::computeFEInit(model::ModelApi<float, int>& mesh,
                                                                       const std::array<float, 3>& sponge_size,
                                                                       bool surface_sponge, float taper_delta) {
  initialized_ = configured_ = false;
  auto* typed = dynamic_cast<MeshType*>(&mesh);
  if (!typed || typed->getDimension() != 2 || typed->getOrder() != ORDER ||
      typed->isModelOnNodes() != IS_MODEL_ON_NODES)
    throw std::invalid_argument("SEM2D LTS: incompatible mesh, order or model location");
  for (float size : sponge_size)
    if (size != 0) throw std::invalid_argument("SEM2D LTS: sponge is not supported yet");
  if (typed->getNumberOfNodes() < 1 || typed->getNumberOfElements() < 1)
    throw std::invalid_argument("SEM2D LTS: the mesh must be nonempty");
  auto model = *typed;
  int const count = IS_MODEL_ON_NODES ? model.getNumberOfNodes() : model.getNumberOfElements();
  int invalid_material = 0;
  Kokkos::parallel_reduce(
      "SEM2D LTS validate material", Kokkos::RangePolicy<>(0, count),
      KOKKOS_LAMBDA(int const i, int& bad) {
        float const vp = IS_MODEL_ON_NODES ? model.getModelVpOnNodes(i) : model.getModelVpOnElement(i);
        float const rho = IS_MODEL_ON_NODES ? model.getModelRhoOnNodes(i) : model.getModelRhoOnElement(i);
        if (!(vp > 0) || !(rho > 0) || !Kokkos::isfinite(vp) || !Kokkos::isfinite(rho)) ++bad;
      },
      invalid_material);
  if (invalid_material) throw std::invalid_argument("SEM2D LTS: velocities and densities must be finite and positive");
  Base::computeFEInit(mesh, sponge_size, surface_sponge, taper_delta);
  auto h_mass = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), this->getMassMatrixAcoustic());
  auto h_damping = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), this->getDampingMatrix(0));
  for (size_t i = 0; i < h_mass.extent(0); ++i) {
    if (!(h_mass(i) > 0) || !std::isfinite(h_mass(i)))
      throw std::invalid_argument("SEM2D LTS: mass must be finite and positive at every node");
    if (!(h_damping(i) >= 0) || !std::isfinite(h_damping(i)))
      throw std::invalid_argument("SEM2D LTS: damping must be finite and nonnegative");
  }
  mesh_ = *typed;
  int const n = mesh_.getNumberOfNodes();
  fine_acceleration_ = vectorReal("SEM2D LTS fine acceleration", n);
  energy_force_ = vectorReal("SEM2D LTS energy force", n);
  surface_elements_ = vectorInt("SEM2D LTS free-surface elements", mesh_.getNumberOfElements());
  auto surface = surface_elements_;
  auto geometry = mesh_;
  Kokkos::parallel_for(
      "SEM2D LTS free-surface elements", Kokkos::RangePolicy<>(0, geometry.getNumberOfElements()),
      KOKKOS_LAMBDA(int const e) {
        int touches = 0;
        for (int q = 0; q < kPointsPerElement; ++q)
          touches |= geometry.isFreeSurface(geometry.globalNodeIndex(e, q % kN1d, 0, q / kN1d)) ? 1 : 0;
        surface(e) = touches;
      });
  FENCE
  initialized_ = true;
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::configureLocalTimeStep(
    float coarse_dt, float cfl, float nu, const std::vector<int>& extra_fine_nodes) {
  requireInitialized();
  if (!std::isfinite(nu) || nu < 0 || nu > 0.5f)
    throw std::invalid_argument("SEM2D LTS: stabilization nu must be in [0, 0.5]");
  auto next_plan = buildSEM2DLocalTimeStepPlan(mesh_, cfl, coarse_dt, extra_fine_nodes);
  vectorInt nodes("SEM2D LTS fine nodes", next_plan.fine_nodes.size());
  vectorInt support("SEM2D LTS support elements", next_plan.fine_support_elements.size());
  auto h_nodes = Kokkos::create_mirror_view(nodes);
  auto h_support = Kokkos::create_mirror_view(support);
  for (size_t i = 0; i < next_plan.fine_nodes.size(); ++i) h_nodes(i) = next_plan.fine_nodes[i];
  for (size_t i = 0; i < next_plan.fine_support_elements.size(); ++i) h_support(i) = next_plan.fine_support_elements[i];
  Kokkos::deep_copy(nodes, h_nodes);
  Kokkos::deep_copy(support, h_support);
  double const delta = 1.0 + nu / 4.0;
  correction_factor_ = static_cast<float>((2 * delta * delta - 1) / (16 * delta * delta) * coarse_dt * coarse_dt);
  Kokkos::deep_copy(fine_acceleration_, 0.f);  // only the fine nodes are written afterwards
  vectorInt mask("SEM2D LTS fine mask", mesh_.getNumberOfNodes());
  Kokkos::parallel_for(
      "SEM2D LTS fine mask", Kokkos::RangePolicy<>(0, nodes.extent(0)),
      KOKKOS_LAMBDA(int const j) { mask(nodes(j)) = 1; });
  FENCE
  plan_ = std::move(next_plan);
  fine_nodes_ = nodes;
  fine_mask_ = mask;
  support_elements_ = support;
  buildSupportMetric();
  configured_ = true;
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::validateFields(const vectorReal& field,
                                                                        const vectorReal& result) const {
  requireInitialized();
  auto const n = static_cast<size_t>(mesh_.getNumberOfNodes());
  if (field.extent(0) != n || result.extent(0) != n)
    throw std::invalid_argument("SEM2D LTS: wavefields must have one entry per node");
  auto const less = std::less<const float*>();
  if (less(field.data(), result.data() + n) && less(result.data(), field.data() + n))
    throw std::invalid_argument("SEM2D LTS: input and output fields must not overlap");
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::validateData(const DataType& data) const {
  validateFields(data.getCurrentField(0), data.getPreviousField(0));
  if (data.getPrevPrevField(0).extent(0) || data.isDistributed)
    throw std::invalid_argument("SEM2D LTS: only two-buffer, single-process forward runs are supported");
  auto const n_src = data.getRhsElement().extent(0);
  if (data.getRhsTerm(0).extent(0) != n_src || data.getRhsWeights(0).extent(0) != n_src ||
      (n_src && data.getRhsWeights(0).extent(1) != static_cast<size_t>(kPointsPerElement)))
    throw std::invalid_argument("SEM2D LTS: sources need one term row and (order+1)^2 weights per element");
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::applyStiffness(const vectorReal& field,
                                                                        const vectorReal& result) {
  validateFields(field, result);
  assembleStiffness(field, result, vectorInt(), true);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::applyFineSupportStiffness(const vectorReal& field,
                                                                                   const vectorReal& result) {
  requireConfigured();
  validateFields(field, result);
  assembleStiffness(field, result, support_elements_, false);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::assembleStiffness(const vectorReal& field,
                                                                           const vectorReal& result,
                                                                           const vectorInt& elements, bool all,
                                                                           float scale, bool accumulate) {
  if (!accumulate) Kokkos::deep_copy(result, 0.f);
  auto mesh = mesh_;
  auto surface = surface_elements_;
  int const count = all ? mesh.getNumberOfElements() : static_cast<int>(elements.extent(0));
  Kokkos::parallel_for(
      "SEM2D LTS stiffness", Kokkos::RangePolicy<>(0, count), KOKKOS_LAMBDA(int const item) {
        int const e = all ? item : elements(item);
        bool const masked = surface(e) != 0;
        real_t u[kPointsPerElement], v[kPointsPerElement] = {0};
        int nodes[kPointsPerElement];
        for (int q = 0; q < kPointsPerElement; ++q) {
          nodes[q] = mesh.globalNodeIndex(e, q % kN1d, 0, q / kN1d);
          u[q] = masked && mesh.isFreeSurface(nodes[q]) ? 0.f : field(nodes[q]);
        }
        real_t X[4][2];
        for (int c = 0; c < 4; ++c) {
          int const node = nodes[Element::meshIndexToLinearIndex2D(c)];
          X[c][0] = mesh.nodeCoord(node, 0);
          X[c][1] = mesh.nodeCoord(node, 2);
        }
        real_t inv_rho = 0;
        if constexpr (!IS_MODEL_ON_NODES) inv_rho = 1.f / mesh.getModelRhoOnElement(e);
        Element::computeStiffnessTermSumFact(X, u, v, [&](int qa, int qb) -> real_t {
          if constexpr (IS_MODEL_ON_NODES)
            return 1.f / mesh.getModelRhoOnNodes(nodes[qa + qb * kN1d]);
          else
            return inv_rho;
        });
        for (int q = 0; q < kPointsPerElement; ++q)
          if (!(masked && mesh.isFreeSurface(nodes[q]))) ATOMICADD(result(nodes[q]), scale * v[q]);
      });
  FENCE
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::applyEffectiveStiffness(const vectorReal& field,
                                                                                 const vectorReal& result) {
  requireConfigured();
  applyStiffness(field, result);
  applyFineCorrection(result);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::accumulateFineCorrection(const vectorReal& residual,
                                                                                  const vectorReal& result) {
  requireConfigured();
  if (plan_.fine_nodes.empty()) return;
  // fine_acceleration_ is zero outside the fine nodes since configureLocalTimeStep
  auto acceleration = fine_acceleration_;
  auto nodes = fine_nodes_;
  auto mass = this->getMassMatrixAcoustic();
  auto mesh = mesh_;
  Kokkos::parallel_for(
      "SEM2D LTS project fine acceleration", Kokkos::RangePolicy<>(0, nodes.extent(0)), KOKKOS_LAMBDA(int const j) {
        int const i = nodes(j);
        if (!mesh.isFreeSurface(i)) acceleration(i) = residual(i) / mass(i);
      });
  FENCE
  // The restricted assembly subtracts a dt^2 K P M^-1 r directly into result
  if (precomputed_support_metric_)
    subtractFineSupportStiffness(acceleration, result, correction_factor_);
  else
    assembleStiffness(acceleration, result, support_elements_, false, -correction_factor_, true);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::buildSupportMetric() {
  int const count = static_cast<int>(support_elements_.extent(0));
  support_metric_ = vectorReal("SEM2D LTS support metric", static_cast<size_t>(count) * kPointsPerElement * 3);
  auto metric = support_metric_;
  auto elements = support_elements_;
  auto mesh = mesh_;
  Kokkos::parallel_for(
      "SEM2D LTS support metric", Kokkos::RangePolicy<>(0, count), KOKKOS_LAMBDA(int const item) {
        int const e = elements(item);
        real_t X[4][2];
        for (int c = 0; c < 4; ++c) {
          int const local = Element::meshIndexToLinearIndex2D(c);
          int const node = mesh.globalNodeIndex(e, local % kN1d, 0, local / kN1d);
          X[c][0] = mesh.nodeCoord(node, 0);
          X[c][1] = mesh.nodeCoord(node, 2);
        }
        for (int qb = 0; qb < kN1d; ++qb)
          for (int qa = 0; qa < kN1d; ++qa) {
            int const q = Element::linearIndex2D(qa, qb);
            real_t J[2][2], B[3];
            Element::computeBMatrix(qa, qb, X, J, B);
            real_t alpha;
            if constexpr (IS_MODEL_ON_NODES)
              alpha = 1.f / mesh.getModelRhoOnNodes(mesh.globalNodeIndex(e, qa, 0, qb));
            else
              alpha = 1.f / mesh.getModelRhoOnElement(e);
            real_t const scale = Element::quadratureWeight(qa) * Element::quadratureWeight(qb) * alpha;
            for (int c = 0; c < 3; ++c) metric((item * kPointsPerElement + q) * 3 + c) = scale * B[c];
          }
      });
  FENCE
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::subtractFineSupportStiffness(const vectorReal& field,
                                                                                      const vectorReal& result,
                                                                                      float factor) {
  auto mesh = mesh_;
  auto surface = surface_elements_;
  auto elements = support_elements_;
  auto metric = support_metric_;
  Kokkos::parallel_for(
      "SEM2D LTS fine correction", Kokkos::RangePolicy<>(0, elements.extent(0)), KOKKOS_LAMBDA(int const item) {
        int const e = elements(item);
        bool const masked = surface(e) != 0;
        real_t u[kPointsPerElement], G_xi[kPointsPerElement], G_eta[kPointsPerElement];
        int nodes[kPointsPerElement];
        for (int b = 0; b < kN1d; ++b)
          for (int a = 0; a < kN1d; ++a) {
            int const q = Element::linearIndex2D(a, b);
            nodes[q] = mesh.globalNodeIndex(e, a, 0, b);
            u[q] = masked && mesh.isFreeSurface(nodes[q]) ? 0.f : field(nodes[q]);
          }
        // Weighted parent-coordinate fluxes (as Element::computeStiffnessTermSumFact)
        for (int qb = 0; qb < kN1d; ++qb)
          for (int qa = 0; qa < kN1d; ++qa) {
            real_t dxi = 0, deta = 0;
            for (int i = 0; i < kN1d; ++i) {
              dxi += Element::basisGradientAt(i, qa) * u[Element::linearIndex2D(i, qb)];
              deta += Element::basisGradientAt(i, qb) * u[Element::linearIndex2D(qa, i)];
            }
            int const q = Element::linearIndex2D(qa, qb);
            int const m = (item * kPointsPerElement + q) * 3;
            G_xi[q] = metric(m) * dxi + metric(m + 2) * deta;
            G_eta[q] = metric(m + 2) * dxi + metric(m + 1) * deta;
          }
        for (int ib = 0; ib < kN1d; ++ib)
          for (int ia = 0; ia < kN1d; ++ia) {
            real_t v = 0;
            for (int qq = 0; qq < kN1d; ++qq) {
              v += Element::basisGradientAt(ia, qq) * G_xi[Element::linearIndex2D(qq, ib)];
              v += Element::basisGradientAt(ib, qq) * G_eta[Element::linearIndex2D(ia, qq)];
            }
            int const q = Element::linearIndex2D(ia, ib);
            if (!(masked && mesh.isFreeSurface(nodes[q]))) ATOMICADD(result(nodes[q]), -factor * v);
          }
      });
  FENCE
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::initializePreviousField(DataType& data,
                                                                                 const vectorReal& velocity) {
  requireConfigured();
  validateData(data);
  int const n = mesh_.getNumberOfNodes();
  if (velocity.extent(0) != 0 && velocity.extent(0) != static_cast<size_t>(n))
    throw std::invalid_argument("SEM2D LTS: initial velocity must be empty or have one entry per node");
  auto cur = data.getCurrentField(0);
  auto prev = data.getPreviousField(0);
  if (velocity.extent(0)) {
    validateFields(velocity, cur);
    validateFields(velocity, prev);
  }
  auto force = this->getForceVector(0);
  applyEffectiveStiffness(cur, force);
  auto mass = this->getMassMatrixAcoustic();
  auto damping = this->getDampingMatrix(0);
  auto mesh = mesh_;
  float const dt = plan_.coarse_dt;
  bool const moving = velocity.extent(0) != 0;
  Kokkos::parallel_for(
      "SEM2D LTS initial previous field", Kokkos::RangePolicy<>(0, n), KOKKOS_LAMBDA(int const i) {
        if (mesh.isFreeSurface(i))
          cur(i) = prev(i) = 0.f;
        else
          prev(i) = cur(i) - (moving ? dt * velocity(i) : 0.f) -
                    0.5f * dt * dt * (force(i) + (moving ? damping(i) * velocity(i) : 0.f)) / mass(i);
      });
  FENCE
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::computeForces(const float& dt, const int& timeSample,
                                                                       Solver::DataStruct& data) {
  computeUncorrectedForces(dt, timeSample, data);  // R = K u - F_n
  auto& acoustic = dynamic_cast<DataType&>(data);
  auto force = this->getForceVector(0);
  applyFineCorrection(force);  // R - a dt^2 K P M^-1 R
  applyFineSourceAverage(timeSample, acoustic, force);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::computeUncorrectedForces(float dt, int timeSample,
                                                                                  Solver::DataStruct& data) {
  auto& acoustic = dynamic_cast<DataType&>(data);
  validateStep(dt, acoustic);
  auto force = this->getForceVector(0);
  applyStiffness(acoustic.getCurrentField(0), force);  // K u
  if (acoustic.getRhsElement().extent(0) != 0) {
    if (timeSample < 0 || static_cast<size_t>(2 * timeSample + 1) >= acoustic.getRhsTerm(0).extent(1))
      throw std::out_of_range("SEM2D LTS: the source needs samples up to 2 n + 1 at the fine step dt/2");
    Base::applyRHSTerm(2 * timeSample, dt, acoustic);  // R = K u - F_n
    FENCE
  }
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::computeFineCorrection(int timeSample, Solver::DataStruct& data,
                                                                               const vectorReal& correction) {
  auto& acoustic = dynamic_cast<DataType&>(data);
  requireConfigured();
  validateData(acoustic);
  auto force = this->getForceVector(0);
  validateFields(force, correction);
  Kokkos::deep_copy(correction, 0.f);
  accumulateFineCorrection(force, correction);
  applyFineSourceAverage(timeSample, acoustic, correction);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::addFineCorrection(const vectorReal& correction) {
  requireConfigured();
  auto force = this->getForceVector(0);
  validateFields(correction, force);
  Kokkos::parallel_for(
      "SEM2D LTS add fine correction", Kokkos::RangePolicy<>(0, mesh_.getNumberOfNodes()),
      KOKKOS_LAMBDA(int const i) { force(i) += correction(i); });
  FENCE
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::applyFineSourceAverage(int macro_step, const DataType& data,
                                                                                const vectorReal& result) {
  if (data.getRhsElement().extent(0) == 0 || plan_.fine_nodes.empty()) return;
  if (macro_step < 0 || static_cast<size_t>(2 * macro_step + 1) >= data.getRhsTerm(0).extent(1))
    throw std::out_of_range("SEM2D LTS: the source needs samples up to 2 n + 1 at the fine step dt/2");
  auto const rhs_element = data.getRhsElement();
  auto const rhs_term = data.getRhsTerm(0);
  auto const rhs_weights = data.getRhsWeights(0);
  auto mesh = mesh_;
  auto mask = fine_mask_;
  int const k = 2 * macro_step;
  int const n = rhs_element.extent(0) * kPointsPerElement;
  Kokkos::parallel_for(
      "SEM2D LTS fine source average", Kokkos::RangePolicy<>(0, n), KOKKOS_LAMBDA(int const t) {
        int const i = t / kPointsPerElement;
        int const l = t - i * kPointsPerElement;
        int const node = mesh.globalNodeIndex(rhs_element(i), l % kN1d, 0, l / kN1d);
        if (!mask(node)) return;
        float const before = k > 0 ? rhs_term(i, k - 1) : 0.f;  // causal source: zero before t = 0
        float const average = 0.5f * (rhs_term(i, k + 1) + before);
        ATOMICADD(result(node), -0.5f * (average - rhs_term(i, k)) * rhs_weights(i, l));
      });
  FENCE
}

template <int ORDER, bool IS_MODEL_ON_NODES>
void SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::updateSolutionForward(const float& dt,
                                                                               Solver::DataStruct& data) {
  validateStep(dt, dynamic_cast<DataType&>(data));
  Base::updateSolutionForward(dt, data);
}

template <int ORDER, bool IS_MODEL_ON_NODES>
double SEMsolver2DLocalTimeStep<ORDER, IS_MODEL_ON_NODES>::discreteEnergy(const DataType& data) {
  requireConfigured();
  validateData(data);
  auto cur = data.getCurrentField(0);
  auto prev = data.getPreviousField(0);
  applyEffectiveStiffness(cur, energy_force_);
  auto force = energy_force_;
  auto mass = this->getMassMatrixAcoustic();
  auto mesh = mesh_;
  double const dt = plan_.coarse_dt;
  double energy = 0;
  Kokkos::parallel_reduce(
      "SEM2D LTS discrete energy", Kokkos::RangePolicy<>(0, mesh.getNumberOfNodes()),
      KOKKOS_LAMBDA(int const i, double& sum) {
        if (!mesh.isFreeSurface(i)) {
          double const v = (static_cast<double>(cur(i)) - prev(i)) / dt;
          sum += 0.5 * (mass(i) * v * v + static_cast<double>(prev(i)) * force(i));
        }
      },
      energy);
  return energy;
}

#ifndef FUNTIDES_SEM2D_LTS_INSTANTIATION
#define FUNTIDES_SEM2D_LTS_EXTERN(O)                        \
  extern template class SEMsolver2DLocalTimeStep<O, false>; \
  extern template class SEMsolver2DLocalTimeStep<O, true>;
#if MAX_SOLVER_ACOUSTIC_ORDER >= 1
FUNTIDES_SEM2D_LTS_EXTERN(1)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 2
FUNTIDES_SEM2D_LTS_EXTERN(2)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 3
FUNTIDES_SEM2D_LTS_EXTERN(3)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 4
FUNTIDES_SEM2D_LTS_EXTERN(4)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 5
FUNTIDES_SEM2D_LTS_EXTERN(5)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 6
FUNTIDES_SEM2D_LTS_EXTERN(6)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 7
FUNTIDES_SEM2D_LTS_EXTERN(7)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 8
FUNTIDES_SEM2D_LTS_EXTERN(8)
#endif
#if MAX_SOLVER_ACOUSTIC_ORDER >= 9
FUNTIDES_SEM2D_LTS_EXTERN(9)
#endif
#undef FUNTIDES_SEM2D_LTS_EXTERN
#endif

}  // namespace solver

#endif  // FUNTIDES_SOLVER_IMPL_SEM_LOCAL_TIME_STEP_2D_INCLUDE_SEM_SOLVER_2D_LOCAL_TIME_STEP_H_
