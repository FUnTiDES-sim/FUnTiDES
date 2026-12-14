#ifndef FUNTIDES_TESTS_UNITS_SOLVER_IMPL_COMMON_SOLVER_FACTORY_TEST_MATRIX_H_
#define FUNTIDES_TESTS_UNITS_SOLVER_IMPL_COMMON_SOLVER_FACTORY_TEST_MATRIX_H_

#include <gtest/gtest.h>

#include <vector>

#include "solver_factory.h"

namespace solver::solver_factory {

/// One createSolver() configuration of the factory test matrix.
struct SolverTestParams {
  utils::enums::physicType physic;
  utils::enums::meshType mesh;
  utils::enums::modelLocationType location;
  int order;
};

/// Defined in test_solver_factory.cc, instantiated once per compiled physics.
class SolverFactoryMatrixTest : public ::testing::TestWithParam<SolverTestParams> {};

/// Both mesh types and both model locations, for one physics at one order.
inline std::vector<SolverTestParams> PhysicsMatrix(utils::enums::physicType physic, int order) {
  std::vector<SolverTestParams> params;
  for (auto mesh : {utils::enums::meshType::kStruct, utils::enums::meshType::kUnstruct})
    for (auto location : {utils::enums::modelLocationType::kOnNodes, utils::enums::modelLocationType::kOnElements})
      params.push_back(SolverTestParams{physic, mesh, location, order});
  return params;
}

}  // namespace solver::solver_factory

#endif  // FUNTIDES_TESTS_UNITS_SOLVER_IMPL_COMMON_SOLVER_FACTORY_TEST_MATRIX_H_

