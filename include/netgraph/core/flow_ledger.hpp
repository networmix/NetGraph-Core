/* The traffic and the tunnel reservations on one graph. */
#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <vector>

#include "netgraph/core/flow_record.hpp"
#include "netgraph/core/graph.hpp"
#include "netgraph/core/types.hpp"

namespace netgraph::core {

namespace detail {
struct LedgerAccess;
struct LedgerEntry;
} // namespace detail

// The traffic and the tunnel reservations of all the policies on one graph.
//
// The two are accounted separately, each against its own baseline. Carried traffic reduces
// residual(), the capacity that forwarding uses: residual() = service baseline - carried(). The
// bandwidth held by T1 tunnels reduces unreserved(), which only the setup of tunnels uses:
// unreserved() = reservation baseline - reserved(). Traffic may use bandwidth that a tunnel holds,
// so the two must not be added. All four functions return copies with one entry per EdgeId. Only
// policies place, hold and remove.
//
// The ledger owns a reference to its graph and must outlive its policies. While a policy is bound,
// the ledger cannot be copied, moved or reset. A copy has the same baselines, records and holds
// under a new uid. After a move, the old ledger throws std::logic_error on every call. If a policy
// is destroyed without remove(), its records and holds stay, unchanged, until reset().
//
// Calls from several threads are safe: one lock serializes the calls of all the policies on a
// ledger and the reads of its state.
class FlowLedger {
public:
  // The baselines are the free capacity and the reservable bandwidth at the start, in units per
  // edge from 0 to the capacity of the edge. By default, both are the capacities. A wrong value
  // throws std::invalid_argument; service_baseline is checked first.
  explicit FlowLedger(std::shared_ptr<const Graph> graph);
  FlowLedger(std::shared_ptr<const Graph> graph, std::span<const Amount> service_baseline);
  FlowLedger(std::shared_ptr<const Graph> graph, std::span<const Amount> service_baseline, std::span<const Amount> reservation_baseline);
  FlowLedger(const FlowLedger& other);
  FlowLedger(FlowLedger&& other);
  FlowLedger& operator=(const FlowLedger&) = delete;
  FlowLedger& operator=(FlowLedger&&) = delete;
  ~FlowLedger();

  [[nodiscard]] std::uint64_t uid() const;
  [[nodiscard]] const std::shared_ptr<const Graph>& graph() const;
  [[nodiscard]] std::vector<Amount> residual() const;
  [[nodiscard]] std::vector<Amount> carried() const;
  [[nodiscard]] std::vector<Amount> reserved() const;
  [[nodiscard]] std::vector<Amount> unreserved() const;
  // All records in FlowId order, including those left by policies destroyed without remove().
  [[nodiscard]] std::vector<FlowRecord> records() const;
  // Throws std::invalid_argument for a FlowId of another ledger or of a record that does not
  // exist.
  [[nodiscard]] FlowRecord record(const FlowId& flow_id) const;
  // Reports where traffic from the sources meets full edges. The search follows allowed edges with
  // free capacity from the allowed sources and returns the full ones that lead out of the area it
  // reaches, in ascending EdgeId and without edges of capacity 0. The result is not a minimum cut:
  // destinations are ignored, and so is the possibility of rerouting existing traffic.
  [[nodiscard]] std::vector<EdgeId> saturated_boundary_edges(std::span<const NodeId> sources, const Eligibility* eligibility = nullptr) const;
  // Sets new baselines, by default the capacities, and clears the records and holds that destroyed
  // policies left behind. Throws std::invalid_argument while a policy is bound.
  void reset();
  void reset(std::span<const Amount> service_baseline);
  void reset(std::span<const Amount> service_baseline, std::span<const Amount> reservation_baseline);

private:
  friend struct detail::LedgerAccess;
  void check_usable() const;
  std::vector<Amount> checked_baseline(std::span<const Amount> amounts, const char* label) const;
  void check_resettable() const;
  void install(std::vector<Amount> baseline, std::vector<Amount> reservation);
  // The reservation projection costs nothing until something holds: an empty reserved_ is all
  // zero, an empty reservation_baseline_ is the static capacity.
  [[nodiscard]] Amount reservation_at(std::size_t e) const noexcept {
    return reservation_baseline_.empty() ? graph_->edge_capacity_units()[e] : reservation_baseline_[e];
  }
  [[nodiscard]] Amount reserved_at(std::size_t e) const noexcept { return reserved_.empty() ? 0 : reserved_[e]; }

  // Never changed after construction, including when moving this ledger. Internal argument
  // checks can safely pin graph metadata before acquiring the gate; public reads still gate
  // their usability check. The gate itself stays with its object across copy/move.
  std::shared_ptr<const Graph> graph_ {};
  mutable std::mutex gate_;
  std::uint64_t uid_ {0};
  bool usable_ {true};
  std::vector<Amount> service_baseline_ {};
  std::vector<Amount> carried_ {};
  std::vector<Amount> reservation_baseline_ {};
  std::vector<Amount> reserved_ {};
  std::map<std::int64_t, std::unique_ptr<detail::LedgerEntry>> entries_;
  std::int64_t next_record_counter_ {0};
  std::int64_t next_policy_id_ {0};
  // The bound owners (true) and the orphaned owners of live records (false), since the last
  // reset: release() flips the flag, or erases an owner without records, so it never allocates.
  struct OwnerState {
    bool bound {true};
    std::int64_t first_counter {-1};  // no live entry
  };
  std::map<std::int64_t, OwnerState> policy_bindings_ {};
  std::size_t num_bound_policies_ {0};
};

} // namespace netgraph::core
