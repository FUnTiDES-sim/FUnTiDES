#include <gtest/gtest.h>

#include "solver.h"
#include "solver_factory.h"
#include "solver_factory_test_matrix.h"
#include "solver_test_orders.h"

#ifdef COMPILE_SEM

namespace solver::solver_factory {

INSTANTIATE_TEST_SUITE_P(Acoustic, SolverFactoryMatrixTest,
                         ::testing::ValuesIn(PhysicsMatrix(utils::enums::physicType::kAcoustic,
                                                           test_utils::kMinCompiledOrder)));

/* Covers the no-op default bodies of the Solver base API, i.e. the hooks that
   only some physics/methods override (SEM acoustic overrides none of them) */
TEST(SolverFactoryAcoustic, BaseClassOptionalHooksAreNoOps) {
  auto s = createSolver(utils::enums::methodType::kSem, utils::enums::implemType::kMakutu,
                        utils::enums::meshType::kStruct, utils::enums::modelLocationType::kOnNodes,
                        utils::enums::physicType::kAcoustic, test_utils::kMinCompiledOrder);
  ASSERT_NE(s, nullptr);

  EXPECT_NO_THROW(s->setZBoundary(0.f));
  EXPECT_NO_THROW(s->setInterfacePropertyConvention(utils::enums::interfacePropertyConvention::kFluidOnInterfaceNodes));
  EXPECT_EQ(s->getInterfaceCouplingCoeff(0).size(), 0u);
}

}  // namespace solver::solver_factory

#endif  // COMPILE_SEM
