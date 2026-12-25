/* A cache of shortest-path DAGs, which can be frozen and then shared by threads. */
#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include "netgraph/core/graph.hpp"
#include "netgraph/core/options.hpp"
#include "netgraph/core/route_structures.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

namespace detail {
struct DagCacheAccess;
class FrozenCacheHitTally;
class CacheGate;
} // namespace detail

// A lookup in a frozen ShortestPathCache found no entry. The message is shared, so copying the
// exception does not allocate, and what() is defined out of line to give the class a single
// type_info, which the binding needs to catch it.
class ShortestPathCacheMiss : public std::exception {
public:
  explicit ShortestPathCacheMiss(const std::string& what) : what_(std::make_shared<const std::string>(what)) {}
  [[nodiscard]] const char* what() const noexcept override;

private:
  std::shared_ptr<const std::string> what_;
};

// Keeps the shortest-path DAGs of one graph for reuse. The key is the sorted set of roots, the
// direction and the uid of the Eligibility. A DAG contains every allowed edge on a shortest path
// from the roots (Forward) or to them (Reverse), whatever its capacity, so demands with different
// choices of routes share an entry. The returned DAGs are immutable and stay valid after clear()
// and after the cache is destroyed.
//
// A new cache is building: a lookup that finds nothing searches and stores the result, and only
// one call at a time can use the cache. freeze() makes it read-only, so that many threads can
// share it; a missing entry then throws ShortestPathCacheMiss, and clear() throws
// std::invalid_argument. thaw() returns it to building. These three calls wait until active calls
// have finished, and calls that arrive later wait behind them. The cache must outlive every call
// that uses it.
//
// A lookup throws std::invalid_argument, without counting, for a graph or Eligibility that does
// not belong to the cache, no roots, a root out of range or an invalid direction.
//
// If a call that uses a building cache fails, the entries it completed and its counts stay; they
// do not change any later result. A frozen cache counts hits only for calls that succeed, and one
// miss for a call that throws ShortestPathCacheMiss. Each field of Stats is exact, but other
// threads can change the cache between reading two of them.
class ShortestPathCache {
public:
  struct Stats {
    // hits and misses are not reset by clear(). bytes is the size of the stored arrays, and
    // live_values counts the cached DAGs in use anywhere, including those in the cache.
    std::int64_t hits {0};
    std::int64_t misses {0};
    std::int64_t entries {0};
    std::int64_t bytes {0};
    std::int64_t live_values {0};
  };

  explicit ShortestPathCache(const Graph& graph);
  ShortestPathCache(const ShortestPathCache&) = delete;
  ShortestPathCache& operator=(const ShortestPathCache&) = delete;
  ~ShortestPathCache();

  [[nodiscard]] std::uint64_t graph_uid() const noexcept { return graph_uid_; }
  [[nodiscard]] std::shared_ptr<const PredecessorDAG> lookup(const Graph& graph, std::span<const NodeId> roots,
                                                      Direction direction, const Eligibility* eligibility);
  void freeze();
  void thaw();
  void clear();
  [[nodiscard]] Stats stats() const noexcept;

private:
  friend struct detail::DagCacheAccess;
  // Caller owns the lifecycle lease, or this cache is exclusive to one worker.
  void clear_contents() noexcept;
  // lookup() inside a public call: with a tally of this cache, a frozen hit is recorded in it and a
  // frozen miss counts nothing here (the call's boundary counts it).
  std::shared_ptr<const PredecessorDAG> lookup_in_call(const Graph& graph, std::span<const NodeId> roots, Direction direction,
                                                const Eligibility* eligibility, detail::FrozenCacheHitTally* tally);
  std::unique_ptr<detail::CacheGate> gate_;
  using Key = std::tuple<std::vector<NodeId>, Direction, std::uint64_t>;
  // A lookup's key over borrowed roots (a validated sorted, duplicate-free span): a hit needs no copy.
  using KeyView = std::tuple<std::span<const NodeId>, Direction, std::uint64_t>;
  // The order of Key (lexicographic roots, then direction, then Eligibility uid), also between a Key
  // and a KeyView.
  struct KeyLess {
    using is_transparent = void;
    static bool less(std::span<const NodeId> ra, Direction da, std::uint64_t ua, std::span<const NodeId> rb,
                     Direction db, std::uint64_t ub) noexcept {
      const std::size_t n = std::min(ra.size(), rb.size());
      for (std::size_t i = 0; i < n; ++i) {
        if (ra[i] != rb[i]) return ra[i] < rb[i];
      }
      if (ra.size() != rb.size()) return ra.size() < rb.size();
      return da != db ? da < db : ua < ub;
    }
    template <class A, class B>
    bool operator()(const A& a, const B& b) const noexcept {
      return less(std::get<0>(a), std::get<1>(a), std::get<2>(a), std::get<0>(b), std::get<1>(b), std::get<2>(b));
    }
  };
  std::uint64_t graph_uid_ {0};
  std::map<Key, std::shared_ptr<const PredecessorDAG>, KeyLess> entries_ {};
  std::atomic<std::int64_t> hits_ {0};
  std::atomic<std::int64_t> misses_ {0};
  std::atomic<std::int64_t> num_entries_ {0};
  std::atomic<std::int64_t> bytes_ {0};
  // Shared with every value's deleter, so it outlives the cache while values live.
  std::shared_ptr<std::atomic<std::int64_t>> live_ {std::make_shared<std::atomic<std::int64_t>>(0)};
};

} // namespace netgraph::core
