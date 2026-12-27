/* Immutable forwarding inputs of a completed priority. */
#pragma once

#include "netgraph/core/forwarding_replay.hpp"
#include "netgraph/core/priority_placement.hpp"

namespace netgraph::core::detail {

struct CapturedMember {
  std::size_t row;
  std::int32_t entry;
  Amount amount;
};

struct CapturedSlot {
  NodeId physical_source {-1};
  std::vector<CapturedMember> members {};
};

struct CapturedSet {
  LspSetId id {-1};
  std::shared_ptr<const ForwardingProgram> program {};
  std::vector<CapturedSlot> slots {};
};

struct PriorityCapture {
  struct Row {
    std::optional<ForwardingReplay> ordinary {};
    std::vector<NodeId> sources {};
  };
  std::vector<Row> rows {};
  std::vector<CapturedSet> sets {};
  std::vector<std::pair<LspSetId, TunnelPlan>> plans {};  // none for a set that was laid before
};

} // namespace netgraph::core::detail
