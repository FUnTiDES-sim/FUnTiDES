#ifndef FUNTIDES_TESTS_UNITS_COMMON_SOLVER_TEST_ORDERS_H_
#define FUNTIDES_TESTS_UNITS_COMMON_SOLVER_TEST_ORDERS_H_

#include <gtest/gtest.h>

#include <algorithm>

/**
 * @file
 * @brief Polynomial orders available to solver unit tests.
 *
 * Solvers are only instantiated for the orders in FUNTIDES_SOLVER_ORDERS (set from
 * SOLVER_ORDER_LIST at configure time). Tests must pick their orders from that list, or they
 * fail to link.
 */

namespace test_utils {

/// Exposes a compile-time polynomial order as a type, for gtest typed tests.
template <int ORDER>
struct OrderWrapper {
  static constexpr int kOrder = ORDER;
};

/// gtest type list holding one OrderWrapper per order.
template <int... ORDERS>
using OrderTypes = ::testing::Types<OrderWrapper<ORDERS>...>;

/// One OrderWrapper per compiled solver order.
using CompiledOrderTypes = OrderTypes<FUNTIDES_SOLVER_ORDERS>;

/// Compiled solver orders, sorted ascending (CMake sorts SOLVER_ORDER_LIST).
inline constexpr int kCompiledOrders[] = {FUNTIDES_SOLVER_ORDERS};
inline constexpr int kNumCompiledOrders = sizeof(kCompiledOrders) / sizeof(kCompiledOrders[0]);

/// Lowest compiled solver order, for tests that run at a single order.
inline constexpr int kMinCompiledOrder = std::min({FUNTIDES_SOLVER_ORDERS});

/// True when solvers are compiled for @p order.
constexpr bool isOrderCompiled(int order) {
  for (int compiled : kCompiledOrders)
    if (compiled == order) return true;
  return false;
}

/// Lowest compiled (ORDER_MIN, ORDER_MAX) pair, for p-adaptive tests; only meaningful with at least two orders.
inline constexpr int kPAdaptiveOrderMin = kCompiledOrders[0];
inline constexpr int kPAdaptiveOrderMax = (kNumCompiledOrders > 1) ? kCompiledOrders[1] : kCompiledOrders[0];

}  // namespace test_utils

/// Skips the current test (from a test body or a fixture SetUp) when solvers are not compiled for @p order.
#define SKIP_IF_ORDER_NOT_COMPILED(order)                                              \
  if (!test_utils::isOrderCompiled(order))                                             \
  GTEST_SKIP() << "order " << (order) << " not compiled in this build"

#endif  // FUNTIDES_TESTS_UNITS_COMMON_SOLVER_TEST_ORDERS_H_
