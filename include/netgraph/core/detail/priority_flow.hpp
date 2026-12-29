/* Incremental path state of a freely routed priority claim. */
#pragma once

#include "netgraph/core/detail/int128.hpp"
#include "netgraph/core/detail/policy_engine.hpp"

namespace netgraph::core::detail {

struct PriorityArcs {
  explicit PriorityArcs(const Graph& graph);
  [[nodiscard]] std::span<const Cost> source_prices(const Graph& graph, NodeId source) const;
  std::vector<EdgeId> forward;
  std::vector<EdgeId> reverse;
  mutable std::vector<std::vector<Cost>> prices;
  bool narrow_prices {false};
};

class PriorityFlow {
public:
  PriorityFlow(const PolicyEngine& engine, Amount offer, std::span<const Amount> service, const PriorityArcs& topology);

  [[nodiscard]] Amount amount() const noexcept { return value_; }
  [[nodiscard]] bool returning() const noexcept { return returning_; }
  [[nodiscard]] std::span<const Amount> peaks() const noexcept { return peak_; }
  [[nodiscard]] std::span<const Amount> carried() const noexcept { return flow_; }
  [[nodiscard]] Termination empty_outcome() const noexcept;

  // Choose the next path if needed. A returning row only commits its
  // cold rebuild if it also installs the first new unit in this round.
  [[nodiscard]] bool prepare(std::span<const Amount> spare);
  [[nodiscard]] bool return_turn(std::span<Amount> spare);
  void release(std::span<Amount> spare);
  [[nodiscard]] Amount own_path_room() const;
  void shared_path(std::vector<EdgeId>& out) const;
  void push(Amount units, std::span<Amount> spare);
  [[nodiscard]] PlacementResult result(const OutputOptions& outputs,
                                         std::span<const Amount> entry_service,
                                         std::span<const Amount> service_after) const;

private:
  struct Arc { EdgeId edge; bool reverse; };
  template <class Price> struct Label {
    Price price {};
    std::int32_t hops {0};
    friend auto operator<=>(const Label&, const Label&) = default;
  };
  [[nodiscard]] std::optional<NodeId> next_source() const;
  [[nodiscard]] bool source_enabled(NodeId source) const noexcept;
  [[nodiscard]] Amount room(Arc arc, std::span<const Amount> spare) const noexcept;
  [[nodiscard]] bool augmentable(std::span<const Amount> spare) const;
  [[nodiscard]] bool find_path(std::span<const Amount> spare, std::optional<NodeId> source);
  template <class Price>
  [[nodiscard]] bool search_path(std::span<const Amount> spare, std::optional<NodeId> source);
  [[nodiscard]] bool tight_phase(std::span<const Amount> spare, std::optional<NodeId> source);
  [[nodiscard]] bool walk_phase(std::span<const Amount> spare, std::optional<NodeId> source);
  [[nodiscard]] bool path_fits(std::span<const Amount> spare, std::optional<NodeId> source) const;
  void reset_prices();

  const PolicyEngine* engine_;
  const PriorityArcs* topology_;
  Amount offer_;
  Amount value_ {0};
  bool returning_ {false};
  SourceAllocation source_rule_;
  bool narrow_ {false};
  std::shared_ptr<const std::vector<EdgeId>> support_;
  std::vector<std::uint8_t> allowed_;
  std::vector<std::uint8_t> source_nodes_, target_nodes_;
  std::vector<Amount> weights_, flow_, peak_, withdrawal_;
  std::vector<I128> price_, potential_;
  std::vector<std::int32_t> level_, next_arc_;
  std::optional<NodeId> phase_source_;
  I128 sink_price_ {};
  std::vector<Arc> path_;
  NodeId from_ {-1}, to_ {-1};
  Cost marginal_ {0};
  std::vector<std::pair<Cost, Amount>> curve_;
};

// All rows have freely routed controllers. The input order breaks ties.
[[nodiscard]] std::vector<Amount> fill_free(std::span<PriorityFlow* const> rows, std::span<const Amount> offers,
                                            std::span<const Amount> entry_service);

} // namespace netgraph::core::detail
