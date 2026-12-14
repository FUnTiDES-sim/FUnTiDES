#include <gtest/gtest.h>

#include <memory>
#include <stdexcept>
#include <vector>

#include "solver.h"
#include "solver_factory.h"
#include "solver_factory_test_matrix.h"
#include "solver_test_orders.h"

#ifdef COMPILE_SEM

namespace solver::solver_factory {

/* Validates all physics, mesh types, and model locations (OnNodes vs OnElements) */
TEST_P(SolverFactoryMatrixTest, ProducesNonNullSolver) {
  auto const& p = GetParam();

  std::unique_ptr<Solver> s;
  EXPECT_NO_THROW({
    s = createSolver(utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, p.mesh, p.location, p.physic,
                     p.order);
  });

  ASSERT_NE(s, nullptr);
}

GTEST_ALLOW_UNINSTANTIATED_PARAMETERIZED_TEST(SolverFactoryMatrixTest);

class SolverFactoryErrorTest : public ::testing::Test {};

/* Covers the 'throw std::runtime_error("Unknown physics type")' line */
TEST_F(SolverFactoryErrorTest, ThrowsOnUnknownPhysics) {
  auto unknownPhysic = static_cast<utils::enums::physicType>(99);
  EXPECT_THROW(
      createSolver(utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
                   utils::enums::modelLocationType::kOnNodes, unknownPhysic, test_utils::kMinCompiledOrder),
      std::runtime_error);
}

/* Covers orderDispatch failure paths */
TEST_F(SolverFactoryErrorTest, ThrowsOnInvalidPolynomialOrder) {
  EXPECT_THROW(
      createSolver(utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
                   utils::enums::modelLocationType::kOnNodes, utils::enums::physicType::kAcoustic, 999),
      std::runtime_error);
}

/* Covers unsupported implementation fallback */
TEST_F(SolverFactoryErrorTest, ThrowsOnUnsupportedMethodOrImpl) {
  auto unsupportedMethod = static_cast<utils::enums::methodType>(99);
  EXPECT_THROW(createSolver(unsupportedMethod, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
                            utils::enums::modelLocationType::kOnNodes, utils::enums::physicType::kAcoustic,
                            test_utils::kMinCompiledOrder),
               std::runtime_error);
}

/* Covers "Unknown implementation type" inside the kSem switch */
TEST_F(SolverFactoryErrorTest, ThrowsOnUnknownImplTypeForSem) {
  auto unknownImpl = static_cast<utils::enums::implemType>(99);
  EXPECT_THROW(createSolver(utils::enums::methodType::kSem, unknownImpl, utils::enums::meshType::kStruct,
                            utils::enums::modelLocationType::kOnNodes, utils::enums::physicType::kAcoustic,
                            test_utils::kMinCompiledOrder),
               std::runtime_error);
}

}  // namespace solver::solver_factory

#endif  // COMPILE_SEM
