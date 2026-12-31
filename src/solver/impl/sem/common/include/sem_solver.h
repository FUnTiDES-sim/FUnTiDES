#ifndef FUNTIDES_SOLVER_IMPL_SEM_COMMON_INCLUDE_SEM_SOLVER_H_
#define FUNTIDES_SOLVER_IMPL_SEM_COMMON_INCLUDE_SEM_SOLVER_H_
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "data_type.h"
#include "elastic_flux.h"
#include "face_connectivity_unstruct.h"
#include "model.h"
#include "parallel_topology.h"
#include "physics_traits.h"
#include "physics_traits_acoustic.h"
#include "physics_traits_elastic.h"
#include "sem_enums.h"
#include "sem_solver_data.h"
#include "solver.h"
#include "sponge_profile.h"

namespace solver {

namespace detail {
/**
 * @brief Adds the light-weight hint to a Kokkos policy.
 *
 * Launches then queue without the host waiting for the previous kernel.
 * @param[in] policy Execution policy.
 * @return The same policy with the light-weight hint.
 */
template <typename Policy>
auto lightWeight(Policy const& policy) {
  return Kokkos::Experimental::require(policy, Kokkos::Experimental::WorkItemProperty::HintLightWeight);
}

/// @brief lightWeight() of a RangePolicy on [0, n).
inline auto lightWeightRange(int const n) { return lightWeight(Kokkos::RangePolicy<>(0, n)); }

/// @brief Four floats read as one 16-byte load.
struct alignas(16) Float4 {
  float v[4];
};

// Resident-block limit per SM of the target GPU: asking for more is out of range and ignored by the compiler.
#if defined(KOKKOS_ARCH_ADA89) || defined(KOKKOS_ARCH_BLACKWELL120)
inline constexpr int kMaxTeamsPerSM = 24;
#elif defined(KOKKOS_ARCH_TURING75) || defined(KOKKOS_ARCH_AMPERE86) || defined(KOKKOS_ARCH_AMPERE87)
inline constexpr int kMaxTeamsPerSM = 16;
#else
inline constexpr int kMaxTeamsPerSM = 32;
#endif

/// Resident threads per SM targeted by the elastic Iso_Team kernel; caps its registers through LaunchBounds.
inline constexpr int kIsoTeamThreadsPerSM = 1536;
/// Same target for the elastic z-deformed TeamZ kernels; a higher target makes the TTI flux spill registers.
inline constexpr int kTeamZThreadsPerSM = 1024;

}  // namespace detail

/**
 * @brief Spectral-element solver advancing one physics with an explicit Verlet time scheme.
 *
 * Owns the global mass, damping and work vectors indexed by global node. Each time step
 * assembles the element contributions into the work vectors, then updates the wavefield.
 * The step can be split (computeForces, then updateSolutionForward) so that a caller can
 * synchronize shared nodes in between.
 *
 * @tparam ORDER Polynomial order of the elements.
 * @tparam INTEGRAL_TYPE Element integral back-end.
 * @tparam MESH_TYPE Mesh type held by the solver.
 * @tparam IS_MODEL_ON_NODES True if the model properties are stored per node, false if per element.
 * @tparam PHYSICS Physics solved.
 */
template <int ORDER, typename INTEGRAL_TYPE, typename MESH_TYPE, bool IS_MODEL_ON_NODES,
          utils::enums::physicType PHYSICS>
class SEMsolver : public Solver {
 public:
  using Traits = PhysicsTraits<PHYSICS>;
  using DataType = SEMsolverData<PHYSICS>;

  static constexpr int kNumFields = Traits::WavefieldType::kNumFields;  ///< Wavefield components.
  static constexpr int kNumRhs = Traits::RhsType::kNumRhsComponents;    ///< Source components.

  SEMsolver() = default;
  ~SEMsolver() = default;

  int getNumComponents() const override { return kNumFields; }

  vectorReal& getMassMatrixAcoustic() override { return massMatrixGlobal_; }
  vectorReal& getMassMatrixElastic() override { return massMatrixGlobal_; }

  vectorReal& getDampingMatrix(int c) override { return dampingMatrixGlobal_[c]; }

  /// @return Device copy of the sponge taper coefficients (a view sharing the solver's memory).
  /// @todo VERIFY: size and indexing of the taper vector (per node?).
  /// @return Sponge taper exp(-rate dt) per node, for the dt of the last update (device).
  vectorReal getSpongeTaperCoeff() const { return spongeTaperCoeff_.view_device(); }

  vectorReal& getForceVector(int c) override { return workVectorsGlobal_[c]; }

  void setSpongeDomain(const std::array<float, 3>& lower, const std::array<float, 3>& upper, float vmax) override {
    sponge_domain_ = {true, lower, upper, vmax};
  }

  void computeFEInit(model::ModelApi<float, int>& mesh, const std::array<float, 3>& sponge_size,
                     const bool surface_sponge, const float taper_delta) override;

  void computeForces(const float& dt, const int& timeSample, DataStruct& data) override;
  bool hasSplitForces() const override { return true; }
  /// The attenuation terms of all the elements are computed here: they go to vectors of their own.
  void computeForcesBegin(const float& dt, const int& timeSample, DataStruct& data, const vectorInt& elements) override;
  void computeForcesEnd(DataStruct& data, const vectorInt& elements) override;
  void updateSolutionForward(const float& dt, DataStruct& data) override;
  void updateSolutionBackward(const float& dt, DataStruct& data) override;

  /**
   * @brief Advance one forward time step without any inter-rank synchronization.
   *
   * Calls computeForces() then updateSolutionForward().
   * @throws std::runtime_error if the data is flagged as distributed.
   */
  void computeOneStep(const float& dt, const int& timeSample, DataStruct& data) override {
    auto& myData = dynamic_cast<DataType&>(data);
    if (myData.isDistributed) {
      throw std::runtime_error(
          "computeOneStep called in distributed mode. Use computeForces() -> "
          "synchronize() -> updateSolutionForward().");
    }
    computeForces(dt, timeSample, data);
    updateSolutionForward(dt, data);
  }

  void initFEarrays() override;
  void allocateFEarrays() override;
  void initSpongeValues() override;
  /// Sets the sponge taper to exp(-rate dt) if dt differs from the one of the last call.
  void updateSpongeTaper(float dt);
  void resetGlobalVectors(int numNodes) override;
  void computeGlobalMassMatrix() override;
  void computeDampingMatrix() override;

  /**
   * @brief Assemble the mass matrix over the elements carrying a given tag.
   *
   * Same as computeGlobalMassMatrix() but skips elements whose tag differs from @p active_value.
   *
   * @param elem_mask Per-element integer tag, size numElements.
   * @param active_value Only elements with this tag are accumulated.
   */
  void computeGlobalMassMatrixMasked(const vectorInt& elem_mask, int active_value);

  /**
   * @brief Assemble the damping matrix over the elements carrying a given tag.
   *
   * Same as computeDampingMatrix() but skips elements whose tag differs from @p active_value.
   *
   * @param elem_mask Per-element integer tag, size numElements.
   * @param active_value Only elements with this tag are accumulated.
   */
  void computeDampingMatrixMasked(const vectorInt& elem_mask, int active_value);

  void outputSolutionValues(const int& t, int& e, const vectorReal& field, const char* fieldName) override;

  void outputSolutionValues(const int& t, int& e, const arrayReal& field, const char* fieldName) override {};

  /**
   * @brief Add the external source term to the global work vectors.
   *
   * @param timeSample Current time sample index.
   * @param dt Time step.
   * @param data Solver data holding the source and the fields.
   */
  void applyRHSTerm(int timeSample, float dt, const DataType& data);

  /**
   * @brief Assemble the element stiffness contributions into the global work vectors.
   *
   * @param data Solver data holding the wavefield.
   */
  void computeElementContributions(const DataType& data);

  /**
   * @brief Assemble the element stiffness contributions over the elements carrying a given tag.
   *
   * Same as computeElementContributions() but skips elements whose tag differs from @p active_value.
   *
   * @param data Solver data holding the wavefield.
   * @param elem_mask Per-element integer tag, size numElements.
   * @param active_value Only elements with this tag are accumulated.
   */
  void computeElementContributionsMasked(const DataType& data, const vectorInt& elem_mask, int active_value);

  /**
   * @brief Assemble the element stiffness contributions over an explicit list of elements.
   *
   * @param data Solver data holding the wavefield.
   * @param elem_list Compact array of element indices to process.
   * @param n_elems Number of valid entries in @p elem_list.
   */
  void computeElementContributionsFromList(const DataType& data, const vectorInt& elem_list, int n_elems);

  /**
   * @brief Verlet update of the wavefield at all nodes, forward in time.
   *
   * @param dt Time step.
   * @param data Solver data holding the wavefield.
   */
  void updateFieldsForward(float dt, const DataType& data);

  /**
   * @brief Verlet update of the wavefield at all nodes for adjoint time stepping.
   *
   * Same as updateFieldsForward() but writes the result to the prevprev buffer instead of prev.
   *
   * @param dt Time step.
   * @param data Solver data holding the wavefield; the prevprev buffer must be allocated.
   */
  void updateFieldsBackward(float dt, const DataType& data);

  /**
   * @brief Forward Verlet update restricted to a list of nodes.
   *
   * @param dt Time step.
   * @param data Solver data holding the wavefield.
   * @param node_list Compact array of node indices to update.
   * @param n_nodes Number of valid entries in @p node_list.
   */
  void updateFieldsFromListForward(float dt, const DataType& data, const vectorInt& node_list, int n_nodes);

  /**
   * @brief updateFieldsFromListForward() that also zeroes the force vectors of the listed nodes once read.
   *
   * Replaces resetGlobalVectorsFromList() on the same list at the start of the next step.
   *
   * @param dt Time step.
   * @param data Solver data holding the wavefield.
   * @param node_list Compact array of node indices to update.
   * @param n_nodes Number of valid entries in @p node_list.
   */
  void updateFieldsFromListForwardAndReset(float dt, const DataType& data, const vectorInt& node_list, int n_nodes);

  /**
   * @brief Zeroes the force vectors on a list of nodes only.
   *
   * @param node_list Compact array of node indices to reset.
   * @param n_nodes Number of valid entries in @p node_list.
   */
  void resetGlobalVectorsFromList(const vectorInt& node_list, int n_nodes);

  /**
   * @brief Backward Verlet update restricted to a list of nodes.
   *
   * @param dt Time step.
   * @param data Solver data holding the wavefield; the prevprev buffer must be allocated.
   * @param node_list Compact array of node indices to update.
   * @param n_nodes Number of valid entries in @p node_list.
   */
  void updateFieldsFromListBackward(float dt, const DataType& data, const vectorInt& node_list, int n_nodes);

  /**
   * @brief Read-only access to the f-th work vector.
   *
   * After the element contributions are assembled, it holds the source plus the stiffness
   * term applied to the current field, for component f.
   *
   * @param f Component index, 0 <= f < kNumFields.
   * @return Const reference to the view.
   */
  const vectorReal& getForceVector(int f) const { return workVectorsGlobal_[f]; }

  /// Acoustic stiffness assembly: default, flat (one thread per element) and GEMM variants.
  void computeElementContributions_Acoustic(const DataType& data);
  void computeElementContributions_Acoustic_Flat(const DataType& data);
  void computeElementContributions_Acoustic_Gemm(const DataType& data);

  /**
   * @brief Flat acoustic kernel for meshes whose elements are deformed along z only.
   *
   * Reads the per-element geometry built by prepareZDeformedGeometry() instead of rebuilding the
   * full Jacobian at every quadrature point.
   */
  void computeElementContributions_Acoustic_FlatZ(const DataType& data);

  /**
   * @brief Team version of computeElementContributions_Acoustic_FlatZ(): one thread per node, several
   * elements per team, the next element's fields loaded while the current one is computed.
   */
  void computeElementContributions_Acoustic_TeamZ(const DataType& data);

  /**
   * @brief Checks whether every element keeps its xi and eta edges parallel to x and y, and if
   * so builds the tables read by computeElementContributions_Acoustic_FlatZ() and
   * computeElementContributions_Tti_TeamZ().
   *
   * Runs once per model; cheap to call repeatedly.
   */
  void prepareZDeformedGeometry();

  /**
   * @brief Global node indices of the elements visited by the z-deformed kernels, in visiting order.
   *
   * Indexed by the position in the element list in list mode, so the kernels find the nodes of
   * their element without first reading the list. The tables of the last two element lists are kept,
   * for a step computed in two parts (computeForcesBegin(), computeForcesEnd()).
   * @return Device pointer to the table.
   */
  int const* zDeformedNodeTable(bool element_major = PHYSICS != utils::enums::physicType::kAcoustic);

  /**
   * @brief 1/rho at every global node, read by the z-deformed acoustic kernels.
   * @return Device pointer to zDeformedInvRhoNodes_.
   */
  float const* zDeformedInvRhoNodeTable();

  /**
   * @brief Highest order still served by the one-thread-per-element kernels.
   *
   * The team kernels give a whole warp to the kPointsPerElement quadrature points of an
   * element, so at order 1 (8 points) most of the warp idles at the barriers while the flat
   * kernel keeps every thread busy on its own element. The crossover is hardware-dependent;
   * re-measure it when moving to another GPU.
   */
  static constexpr int kMaxOrderForFlatElastic = 1;

  /// Elastic stiffness assembly per anisotropy type (Iso, Vti, Tti): default, flat and team variants.
  void computeElementContributions_Iso(const DataType& data);
  void computeElementContributions_Iso_Flat(const DataType& data);
  void computeElementContributions_Iso_Team(const DataType& data);
  void launchTtiTeamZ(const DataType& data);
  /// Runs the elastic stiffness on a z-deformed mesh; node_flux(gIndex, J_inv, grad_u_ref, flux)
  /// gives the stress flux at global node gIndex.
  template <typename NodeFlux>
  void launchElasticTeamZ(const DataType& data, char const* label, NodeFlux const& node_flux);
  void launchIsoTeamZ(const DataType& data);
  void computeElementContributions_Vti(const DataType& data);
  void computeElementContributions_Vti_Flat(const DataType& data);
  void computeElementContributions_Vti_Team(const DataType& data);
  void computeElementContributions_Tti(const DataType& data);
  void computeElementContributions_Tti_Flat(const DataType& data);
  void computeElementContributions_Tti_Team(const DataType& data);

  /**
   * @brief Variant of computeElementContributions_Tti_Team() for z-deformed meshes, model on nodes.
   *
   * Reads node indices, geometry and basis values from the tables built by
   * prepareZDeformedGeometry(), and the compact TTI description of computeTtiCompact().
   */
  void computeElementContributions_Tti_TeamZ(const DataType& data);

  /// Add the attenuation (SLS) contributions to the work vectors; no effect unless attenuation is enabled.
  void computeAttenuationContributions(const DataType& data);
  void computeAttenuationContributionsAcoustic(const DataType& data);
  void computeAttenuationContributionsElastic(const DataType& data);

  /**
   * @brief Compute the 6x6 elasticity matrix at a node. Elastic physics only.
   *
   * @param vp P-wave velocity.
   * @param vs S-wave velocity.
   * @param rho Density.
   * @param delta Thomsen parameter delta.
   * @param epsilon Thomsen parameter epsilon.
   * @param gamma Thomsen parameter gamma.
   * @param phi Azimuthal angle (degrees).
   * @param theta Tilt angle from z (degrees).
   * @param[out] C 6x6 elasticity matrix.
   * @todo VERIFY: Voigt component order of C.
   */
  template <physicType P = PHYSICS, typename = std::enable_if_t<P == utils::enums::physicType::kElastic>>
  static PROXY_HOST_DEVICE void computeCMatrix(float vp, float vs, float rho, float delta, float epsilon, float gamma,
                                               float phi, float theta, float (&C)[6][6]);

  /**
   * @brief Compact TTI description at a node, equivalent to computeCMatrix(). Elastic physics only.
   *
   * Parameters as in computeCMatrix(). The symmetry axis is the one computeCMatrix() rotates the
   * VTI axis to, (sin(theta)cos(phi), sin(theta)sin(phi), cos(theta)).
   *
   * @param[out] p Compact description read by flux::elasticFluxTtiCompact().
   */
  template <physicType P = PHYSICS, typename = std::enable_if_t<P == utils::enums::physicType::kElastic>>
  static PROXY_HOST_DEVICE void computeTtiCompact(float vp, float vs, float rho, float delta, float epsilon,
                                                  float gamma, float phi, float theta,
                                                  float (&p)[flux::kTtiCompactSize]);

  /**
   * @brief Build the per-node TTI elasticity tensors, once per model.
   *
   * The model is constant during the time loop, so the tensor of a node is the same at every
   * step. Each node stores the compact description of computeTtiCompact(). No-op unless the
   * physics is elastic and the model lives on nodes; cheap to call repeatedly.
   */
  void precomputeTtiTensorsOnNodes();

  /// Select the anisotropy type used by the elastic stiffness kernels.
  void setAnisotropyType(model::AnisotropyType type) { anisotropyType_ = type; }

  /**
   * @brief Enable or disable SLS attenuation.
   *
   * An empty @p reference_frequencies disables attenuation.
   *
   * The values are copied to the host side of the solver's DualViews (computeFEInit() may still
   * replace the default coefficients there), then to the device.
   *
   * @param reference_frequencies Reference angular frequencies of the SLS mechanisms (device view).
   * @param anelasticity_coefficients One coefficient per mechanism (device view); if empty, every
   *        coefficient is set to -1.
   * @throws std::runtime_error if the two arrays have different sizes.
   * @todo VERIFY: meaning of the default coefficient -1, and whether the frequencies are angular (rad/s) or in Hz.
   */
  void setSLSAttenuation(const vectorReal& reference_frequencies,
                         const vectorReal& anelasticity_coefficients = vectorReal()) override {
    attenuationEnabled_ = reference_frequencies.extent(0) > 0;
    nSls_ = static_cast<int>(reference_frequencies.extent(0));
    if (!attenuationEnabled_) {
      nSls_ = 0;
      slsReferenceAngularFrequencies_ = dualVectorReal();
      slsAnelasticityCoefficients_ = dualVectorReal();
      return;
    }
    if (anelasticity_coefficients.extent(0) != 0 && static_cast<int>(anelasticity_coefficients.extent(0)) != nSls_) {
      throw std::runtime_error(
          "SLS anelasticity coefficients must match reference frequencies "
          "size");
    }

    slsReferenceAngularFrequencies_ = allocateVector<dualVectorReal>(nSls_, "slsReferenceAngularFrequencies");
    Kokkos::deep_copy(slsReferenceAngularFrequencies_.view_host(), reference_frequencies);
    slsReferenceAngularFrequencies_.modify_host();
    slsReferenceAngularFrequencies_.sync_device();

    slsAnelasticityCoefficients_ = allocateVector<dualVectorReal>(nSls_, "slsAnelasticityCoefficients");
    if (anelasticity_coefficients.extent(0) == 0) {
      Kokkos::deep_copy(slsAnelasticityCoefficients_.view_host(), -1.0f);
    } else {
      Kokkos::deep_copy(slsAnelasticityCoefficients_.view_host(), anelasticity_coefficients);
    }
    slsAnelasticityCoefficients_.modify_host();
    slsAnelasticityCoefficients_.sync_device();
  }

 private:
  MESH_TYPE m_mesh;

  static constexpr int kPointsPerElement = (ORDER + 1) * (ORDER + 1) * (ORDER + 1);

  vectorReal gemmMetrics_;
  bool gemmMetricsReady_ = false;

  /// Entries per element of zDeformedGeom_: J00, J11, the 8 vertex z, and 1/rho of the element.
  static constexpr int kZGeomStride = 11;

  /// Per-element geometry for the z-deformed kernel, entry c of element e at c * nElements + e.
  vectorReal zDeformedGeom_;
  /// Table returned by zDeformedNodeTable().
  struct ZDeformedNodes {
    /// Global node index of node q of the i-th visited element, at i * kPointsPerElement + q for the
    /// team kernels (element major) and at q * nVisited + i for the one-thread-per-element kernel.
    vectorInt nodes;
    vectorInt list;  ///< Element list the table was built for; empty when built for all elements.
    bool element_major = false;
  };
  std::array<ZDeformedNodes, 2> zDeformedNodes_;  ///< Last table used first.
  /// Acoustic team kernel, model on nodes: 1/rho per global node.
  vectorReal zDeformedInvRhoNodes_;
  /// The kBasisTableSize entries of basisTableEntry().
  vectorReal zDeformedBasisTab_;
  bool zDeformedReady_ = false;
  bool zDeformedEnabled_ = false;

  /// Node-major, so that the entries a thread reads for one node are contiguous.
  using CttiView = Kokkos::View<float**, Kokkos::LayoutRight, DeviceSpace>;
  CttiView cttiNodes_;  ///< Compact TTI description per node, flux::kTtiCompactSize entries each.
  bool cttiNodesReady_ = false;

  float sponge_size_[3];
  sponge::Domain sponge_domain_;  ///< See setSpongeDomain().
  bool surface_sponge_;
  float taper_delta_;
  model::AnisotropyType anisotropyType_ = model::AnisotropyType::kIso;

  INTEGRAL_TYPE myQkIntegrals_;

  // Mask state used by computeElementContributionsMasked.
  bool m_mask_enabled_ = false;
  vectorInt m_element_mask_;
  int m_mask_active_value_ = 0;

  // List state used by computeElementContributionsFromList.
  bool m_list_mode_ = false;
  vectorInt m_elem_list_;
  int m_n_elem_list_ = 0;

  // Node list state used by updateFieldsFromList*.
  bool m_node_list_mode_ = false;
  vectorInt m_node_list_;
  int m_n_node_list_ = 0;
  /// Set by updateFieldsFromListForwardAndReset().
  bool m_reset_forces_in_update_ = false;

  dualVectorReal spongeTaperCoeff_;  ///< Size numNodes: exp(-spongeRate_ dt), dt = spongeTaperDt_.
  dualVectorReal spongeRate_;        ///< Size numNodes: sponge damping rate (1/s), by initSpongeValues().
  float spongeTaperDt_ = -1.0f;      ///< dt of the current taper; -1: to compute.
  vectorReal massMatrixGlobal_;      ///< Size numNodes.
  std::array<vectorReal, kNumFields> dampingMatrixGlobal_;  ///< One vector of size numNodes per component.
  std::array<vectorReal, kNumFields> workVectorsGlobal_;    ///< One vector of size numNodes per component.

  bool attenuationEnabled_ = false;
  int nSls_ = 0;
  dualVectorReal slsReferenceAngularFrequencies_;  ///< Size nSls_. Set on the host by setSLSAttenuation().
  dualVectorReal slsAnelasticityCoefficients_;     ///< Size nSls_. Defaults completed on the host by computeFEInit().
  std::array<vectorReal, kNumFields> attenuationWorkVectorsGlobal_;
  std::array<arrayReal, kNumFields> attenuationMemoryVariables_;
};

/// Acoustic specialization of SEMsolver.
template <int ORDER, typename INTEGRAL_TYPE, typename MESH_TYPE, bool IS_MODEL_ON_NODES>
using SEMsolverAcoustic =
    SEMsolver<ORDER, INTEGRAL_TYPE, MESH_TYPE, IS_MODEL_ON_NODES, utils::enums::physicType::kAcoustic>;

/// Elastic specialization of SEMsolver.
template <int ORDER, typename INTEGRAL_TYPE, typename MESH_TYPE, bool IS_MODEL_ON_NODES>
using SEMsolverElastic =
    SEMsolver<ORDER, INTEGRAL_TYPE, MESH_TYPE, IS_MODEL_ON_NODES, utils::enums::physicType::kElastic>;

}  // namespace solver
#endif  // FUNTIDES_SOLVER_IMPL_SEM_COMMON_INCLUDE_SEM_SOLVER_H_
