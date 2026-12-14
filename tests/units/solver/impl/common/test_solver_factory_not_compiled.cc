#include <gtest/gtest.h>

#include <stdexcept>

#include "solver.h"
#include "solver_factory.h"
#include "solver_test_orders.h"

#ifdef COMPILE_SEM

namespace solver::solver_factory {

/* Physics left out of the build (FUNTIDES_TEST_MISSING_PHYSICS, set by CMake)
   are reported, not silently replaced */
TEST(SolverFactoryNotCompiled, ThrowsOnPhysicsNotCompiled) {
  for (auto missing : {FUNTIDES_TEST_MISSING_PHYSICS}) {
    EXPECT_THROW(
        createSolver(utils::enums::methodType::kSem, utils::enums::implemType::kMakutu, utils::enums::meshType::kStruct,
                     utils::enums::modelLocationType::kOnNodes, missing, test_utils::kMinCompiledOrder),
        std::runtime_error)
        << "physics " << static_cast<int>(missing);
  }
}

}  // namespace solver::solver_factory

#endif  // COMPILE_SEM
