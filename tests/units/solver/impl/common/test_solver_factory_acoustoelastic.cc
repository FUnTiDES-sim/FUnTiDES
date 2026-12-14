#include <gtest/gtest.h>

#include "solver.h"
#include "solver_factory.h"
#include "solver_factory_test_matrix.h"
#include "solver_test_orders.h"

#ifdef COMPILE_SEM

namespace solver::solver_factory {

INSTANTIATE_TEST_SUITE_P(AcoustoElastic, SolverFactoryMatrixTest,
                         ::testing::ValuesIn(PhysicsMatrix(utils::enums::physicType::kAcoustoElastic,
                                                           test_utils::kMinCompiledOrder)));

}  // namespace solver::solver_factory

#endif  // COMPILE_SEM
