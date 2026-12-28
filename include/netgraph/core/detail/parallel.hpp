#pragma once

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <exception>
#include <thread>
#include <vector>

#include "netgraph/core/detail/concurrency.hpp"

namespace netgraph::core::detail {

// The number of threads run_tasks uses for n tasks.
inline std::size_t worker_threads(std::size_t n, std::int32_t workers) {
  return std::max<std::size_t>(1, static_cast<std::size_t>(std::min<std::int64_t>(workers, static_cast<std::int64_t>(n))));
}

// Increasing indices ensure every task below a failing index has already been taken.
// Taken tasks finish even after an abort. Each exception has its own slot, and every
// launched thread is joined before the lowest-index exception is rethrown.
// The caller allocates result slots before entering; error and thread storage is private here.
template <class Task>
void run_tasks(std::size_t n, std::int32_t workers, Task task) {
  if (n == 0) return;
  const auto threads = worker_threads(n, workers);
  std::vector<std::exception_ptr> errors(n);
  std::atomic<std::size_t> next {0};
  std::atomic<bool> abort {false};
#if NETGRAPH_CORE_PRIVATE_HOOKS
  const auto* caller_probe = detail::current_concurrent_probe();
#endif
  auto worker = [&](std::size_t t) noexcept {
#if NETGRAPH_CORE_PRIVATE_HOOKS
    const detail::ScopedConcurrentProbe inherited(caller_probe);
#endif
    while (!abort.load(std::memory_order_relaxed)) {
      const std::size_t i = next.fetch_add(1, std::memory_order_relaxed);
      if (i >= n) break;
      try {
        detail::concurrent_event(detail::ConcurrentStage::WorkerBegin, &i);
        task(i, t);
      } catch (...) {
        errors[i] = std::current_exception();
        abort.store(true, std::memory_order_relaxed);
      }
    }
  };
  if (threads == 1) {
    worker(0);
  } else {
    std::vector<std::thread> pool;
    pool.reserve(threads);
    try {
      for (std::size_t t = 0; t < threads; ++t) {
        detail::concurrent_event(detail::ConcurrentStage::ThreadLaunch, &t);
        pool.emplace_back(worker, t);
      }
    } catch (...) {
      abort.store(true);
      for (auto& th : pool) th.join();
      throw;
    }
    for (auto& th : pool) th.join();
  }
  for (const auto& e : errors) {
    if (e) std::rethrow_exception(e);
  }
}

} // namespace netgraph::core::detail
