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

/// Lowest compiled (ORDER_MIN, ORDER_MAX) pair, for p-adaptive tests; only meaningful with at least two orders.
inline constexpr int kPAdaptiveOrderMin = kCompiledOrders[0];
inline constexpr int kPAdaptiveOrderMax = (kNumCompiledOrders > 1) ? kCompiledOrders[1] : kCompiledOrders[0];

/// Calls @p f with OrderWrapper<ORDER>{} for the order in ORDERS equal to @p order (no-op otherwise).
template <int... ORDERS, typename F>
void withOrderIn(int order, F& f) {
  ((order == ORDERS ? (f(OrderWrapper<ORDERS>{}), true) : false) || ...);
}

/// withOrderIn() over the compiled solver orders.
template <typename F>
void withCompiledOrder(int order, F&& f) {
  withOrderIn<FUNTIDES_SOLVER_ORDERS>(order, f);
}

}  // namespace test_utils

#endif  // FUNTIDES_TESTS_UNITS_COMMON_SOLVER_TEST_ORDERS_H_
