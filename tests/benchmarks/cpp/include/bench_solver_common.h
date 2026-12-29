#ifndef TESTS_BENCHMARKS_CPP_INCLUDE_BENCH_SOLVER_COMMON_H_
#define TESTS_BENCHMARKS_CPP_INCLUDE_BENCH_SOLVER_COMMON_H_

#include <benchmark/benchmark.h>

#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

#include "data_type.h"

namespace model {
namespace bench {

/**
 * @brief Base fixture reporting a case that does not fit in memory as skipped.
 *
 * The highest orders need more memory than some GPUs have. Kokkos then throws, which would
 * terminate the program and lose the remaining cases. Any other exception is passed on.
 */
class SolverFixtureBase : public benchmark::Fixture {
 public:
  void Run(benchmark::State& state) override {
    try {
      benchmark::Fixture::Run(state);
    } catch (std::runtime_error const& e) {
      std::string const message = e.what();
      if (message.find("failed to allocate") == std::string::npos) throw;
      state.SkipWithMessage("not enough memory: " + message);
    }
  }
};

/// Copies @p elements to @p rhs_element, which may be in a memory space the host cannot access.
inline void setRhsElements(vectorInt const& rhs_element, std::initializer_list<int> elements) {
  auto host = Kokkos::create_mirror_view(rhs_element);
  int i = 0;
  for (int const element : elements) host(i++) = element;
  Kokkos::deep_copy(rhs_element, host);
}

/// Copies @p source_term to row 0 of @p rhs_term (the first source); the other rows are set to zero.
inline void setRhsTerm(arrayReal const& rhs_term, std::vector<float> const& source_term) {
  auto host = Kokkos::create_mirror_view(rhs_term);
  Kokkos::deep_copy(host, 0.0f);
  int const n_time_steps = static_cast<int>(rhs_term.extent(1));
  for (int j = 0; j < n_time_steps; ++j) host(0, j) = source_term[j];
  Kokkos::deep_copy(rhs_term, host);
}

}  // namespace bench
}  // namespace model

#endif  // TESTS_BENCHMARKS_CPP_INCLUDE_BENCH_SOLVER_COMMON_H_
