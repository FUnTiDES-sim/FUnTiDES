// Sponge layers on the parts of a partitioned mesh: setSpongeDomain() gives each part the damping
// of the whole mesh. It is read back from one update of a uniform field without forces.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "cartesian_unstruct_builder.h"
#include "mesh_partition.h"
#include "rhs_acoustic.h"
#include "sem_solver_data.h"
#include "solver_factory.h"
#include "wavefield_acoustic.h"

namespace solver {
namespace test {

using Data = model::ModelUnstructData<float, int>;
using Mesh = model::ModelUnstruct<float, int>;

constexpr int kOrder = 1;
constexpr float kH = 50.0f, kDt = 1e-3f, kX0 = 300.0f;

/// Order-1 grid of cubes (squares of the (x, z) plane if ny = 0), first corner at x = kX0, no boundary
/// flag; vp increases with x, so the largest velocity differs between the parts.
Data grid(int nx, int ny, int nz) {
  bool const flat = ny == 0;
  int const mx = nx + 1, my = flat ? 1 : ny + 1, mz = nz + 1, ney = flat ? 1 : ny;
  Data d;
  d.order_ = kOrder;
  d.dim_ = flat ? 2 : 3;
  d.n_element_ = nx * ney * nz;
  d.n_node_ = mx * my * mz;
  d.lx_ = nx * kH;
  d.ly_ = ny * kH;
  d.lz_ = nz * kH;
  d.isModelOnNodes_ = false;
  d.isElastic_ = false;
  d.global_node_index_ = allocateArray2D<dualArrayInt>(d.n_element_, flat ? 4 : 8, "nodes");
  d.nodes_coords_x_ = allocateVector<dualVectorReal>(d.n_node_, "x");
  d.nodes_coords_y_ = allocateVector<dualVectorReal>(d.n_node_, "y");
  d.nodes_coords_z_ = allocateVector<dualVectorReal>(d.n_node_, "z");
  d.boundaries_t_ = allocateVector<dualVectorInt>(d.n_node_, "flags");
  d.model_vp_element_ = allocateVector<dualVectorReal>(d.n_element_, "vp");
  d.model_rho_element_ = allocateVector<dualVectorReal>(d.n_element_, "rho");
  for (int n = 0; n < d.n_node_; ++n) {
    d.nodes_coords_x_.view_host()(n) = kX0 + kH * (n % mx);
    d.nodes_coords_y_.view_host()(n) = kH * (n / mx % my);
    d.nodes_coords_z_.view_host()(n) = kH * (n / (mx * my));
    d.boundaries_t_.view_host()(n) = model::BoundaryFlag::InteriorNode;
  }
  for (int e = 0; e < d.n_element_; ++e) {
    int const i = e % nx, j = e / nx % ney, k = e / (nx * ney);
    d.model_vp_element_.view_host()(e) = 1500.0f + 100.0f * i;
    d.model_rho_element_.view_host()(e) = 1.0f;
    int q = 0;
    for (int c = 0; c < 2; ++c)
      for (int b = 0; b < (flat ? 1 : 2); ++b)
        for (int a = 0; a < 2; ++a) d.global_node_index_.view_host()(e, q++) = i + a + mx * (j + b + my * (k + c));
  }
  for (auto* v :
       {&d.nodes_coords_x_, &d.nodes_coords_y_, &d.nodes_coords_z_, &d.model_vp_element_, &d.model_rho_element_})
    v->modify_host();
  d.global_node_index_.modify_host();
  d.boundaries_t_.modify_host();
  return d;
}

struct Domain {
  std::array<float, 3> lower, upper;
  float vmax;
};

/// Field after one update from a uniform unit field without forces: a function of the taper only.
std::vector<float> dampedField(const Data& d, bool surface_sponge, const Domain* domain) {
  Mesh mesh(d);
  if (d.dim_ == 3) mesh.buildFaceConnectivity();
  auto solver = solver_factory::createSolver(
      utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kUnstruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kAcoustic, kOrder, 0, d.dim_);
  if (domain != nullptr) solver->setSpongeDomain(domain->lower, domain->upper, domain->vmax);
  solver->computeFEInit(mesh, {120.0f, 120.0f, 120.0f}, surface_sponge, 1e-3f);

  auto prev = allocateVector<vectorReal>(d.n_node_, "prev");
  auto curr = allocateVector<vectorReal>(d.n_node_, "curr");
  Kokkos::deep_copy(prev, 1.0f);
  Kokkos::deep_copy(curr, 1.0f);
  auto term = allocateArray2D<arrayReal>(1, 1, "term");
  auto element = allocateVector<vectorInt>(1, "element");
  auto weights = allocateArray2D<arrayReal>(1, d.dim_ == 2 ? 4 : 8, "weights");
  SEMsolverDataAcoustic data(WavefieldAcoustic(prev, curr), RhsAcoustic(term, element, weights));
  solver->resetGlobalVectors(d.n_node_);
  solver->updateSolutionForward(kDt, data);
  data.swapWavefields();
  auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), data.getCurrentField(0));
  return std::vector<float>(host.data(), host.data() + host.extent(0));
}

class PartitionSponge : public ::testing::TestWithParam<std::tuple<int, bool>> {};

TEST_P(PartitionSponge, PartsGetTheDampingOfTheWholeMesh) {
  auto const [dim, surface_sponge] = GetParam();
#ifndef COMPILE_SEM_2D
  if (dim == 2) GTEST_SKIP() << "built without the 2-D solver";
#endif
  int const nx = 8, ny = dim == 2 ? 0 : 6, nz = 6, size = 3;
  auto const g = grid(nx, ny, nz);
  Domain const whole{{kX0, 0.0f, 0.0f}, {kX0 + nx * kH, ny * kH, nz * kH}, 1500.0f + 100.0f * (nx - 1)};
  auto const reference = dampedField(g, surface_sponge, &whole);

  // The layers damp the edges and leave the centre of the domain unchanged
  int const mx = nx + 1, my = ny + 1, centre = nx / 2 + mx * (ny / 2 + my * (nz / 2));
  EXPECT_FLOAT_EQ(reference[centre], 1.0f);
  EXPECT_LT(reference[centre - nx / 2], 0.99f);
  EXPECT_LT(reference[centre + nx / 2], 0.99f);
  int const top = centre + mx * my * (nz / 2), bottom = centre - mx * my * (nz / 2);
  EXPECT_LT(reference[bottom], 0.99f);
  if (surface_sponge)
    EXPECT_FLOAT_EQ(reference[top], 1.0f);
  else
    EXPECT_FLOAT_EQ(reference[top], reference[bottom]);

  std::vector<int> owner(g.n_element_);
  for (int e = 0; e < g.n_element_; ++e) owner[e] = std::min(size - 1, (e % nx + e / (nx * std::max(ny, 1))) / 4);
  float without = 0.0f;
  for (int r = 0; r < size; ++r) {
    auto const part = parallel::extractPartition(g, owner, r, size);
    auto const damped = dampedField(part.data, surface_sponge, &whole);
    auto const local = dampedField(part.data, surface_sponge, nullptr);
    for (size_t n = 0; n < damped.size(); ++n) {
      EXPECT_EQ(damped[n], reference[part.nodes[n]]) << "rank " << r << " node " << n;
      without = std::max(without, std::abs(local[n] - reference[part.nodes[n]]));
    }
  }
  EXPECT_GT(without, 1e-3f);  // the domain of the parts would give another sponge
}

INSTANTIATE_TEST_SUITE_P(Dimensions, PartitionSponge, ::testing::Combine(::testing::Values(2, 3), ::testing::Bool()));

TEST(SpongeDomain, RejectedByTheSolversWithoutSponge) {
  auto dg = solver_factory::createSolver(
      utils::enums::methodType::kDg, utils::enums::implemType::kMakutu, utils::enums::meshType::kUnstruct,
      utils::enums::modelLocationType::kOnElements, utils::enums::physicType::kAcoustic, kOrder);
  EXPECT_THROW(dg->setSpongeDomain({0, 0, 0}, {1, 1, 1}, 1500.0f), std::runtime_error);
}

}  // namespace test
}  // namespace solver
