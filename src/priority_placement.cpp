#include "netgraph/core/priority_placement.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "netgraph/core/detail/edge_amounts.hpp"
#include "netgraph/core/detail/forwarding_replay.hpp"
#include "netgraph/core/detail/last_fitting.hpp"
#include "netgraph/core/detail/policy_engine.hpp"
#include "netgraph/core/detail/priority_capture.hpp"
#include "netgraph/core/detail/priority_flow.hpp"
#include "netgraph/core/detail/priority_lsp.hpp"
#include "netgraph/core/detail/program_data.hpp"
#include "netgraph/core/detail/priority_turns.hpp"

namespace netgraph::core {
namespace {

template <class T>
auto ranked(std::span<const std::pair<std::int64_t, T>> input, const char* message) {
  std::vector<const std::pair<std::int64_t, T>*> order;
  order.reserve(input.size());
  for (const auto& pair : input) order.push_back(&pair);
  std::sort(order.begin(), order.end(), [](const auto* a, const auto* b) { return a->first < b->first; });
  for (std::size_t i = 0; i < order.size(); ++i) {
    if (order[i]->first < 0 || (i != 0 && order[i]->first == order[i - 1]->first)) {
      throw std::invalid_argument(message);
    }
  }
  return order;
}

// All resource loads of a common fixed assignment are nondecreasing. Locate
// the first failing bucket and then actually take its turns in exact order.
// The probe never mutates the installed amounts. The grants go on from those given, up to `limits`.
template <class Probe, class Choose>
std::vector<Amount> fill_fixed(std::span<const Amount> offers, std::span<const Amount> limits, std::vector<Amount> grants,
                               std::span<const std::uint8_t> choices, Probe&& probe, Choose&& choose) {
  std::vector<Amount> trial(grants);
  std::vector<std::size_t> active;
  for (std::size_t i = 0; i < offers.size(); ++i) if (grants[i] != limits[i]) active.push_back(i);
  std::vector<std::size_t> turns;
  auto prefix = [&](std::uint64_t bucket) {
    trial = grants;
    for (auto i : active) {
      if (choices[i] == 0) trial[i] = std::max(grants[i], std::min(limits[i], detail::turns_before(bucket, offers[i])));
    }
  };
  while (!active.empty()) {
    auto next_choice = detail::kAfterAllTurns;
    for (auto i : active) {
      if (choices[i] != 0) next_choice = std::min(next_choice, detail::turn_bucket(grants[i], offers[i]));
    }
    prefix(next_choice);
    const bool prefix_fits = probe(trial);
    if (prefix_fits && next_choice == detail::kAfterAllTurns) return trial;
    std::uint64_t lo = next_choice;
    if (!prefix_fits) {
      lo = detail::last_fitting(std::uint64_t {0}, next_choice, [&](std::uint64_t before) {
        prefix(before);
        return probe(trial);
      });
    }
    prefix(lo);
    grants = trial;
    turns.clear();
    for (auto i : active) {
      if (grants[i] != limits[i] && detail::turn_bucket(grants[i], offers[i]) == lo) turns.push_back(i);
    }
    std::sort(turns.begin(), turns.end(), [&](std::size_t i, std::size_t j) {
      const int cmp = detail::compare_turns(grants[i], offers[i], grants[j], offers[j]);
      return cmp < 0 || (cmp == 0 && i < j);
    });
    bool blocked = false;
    for (auto i : turns) {
      ++trial[i];
      if (choices[i] == 0 ? probe(trial) : choose(i, trial)) ++grants[i];
      else {
        --trial[i];
        active.erase(std::find(active.begin(), active.end(), i));
        blocked = true;
      }
    }
    if (!blocked && !prefix_fits) throw std::logic_error("priority placement: failing prefix contained no blocked turn");
    std::erase_if(active, [&](std::size_t i) { return grants[i] == limits[i]; });
  }
  return grants;
}

struct Row {
  ClaimId id;
  std::unique_ptr<FlowPolicy> fixed;
  Termination empty_outcome {Termination::Exhausted};
  const Claim* claim {nullptr};
  std::vector<NodeId> sources {};
  SourceAllocation source_rule {SourceAllocation::Equal};
  std::vector<Amount> source_weights {};
  struct Leg {
    std::size_t set;
    std::size_t head;
    std::size_t source;
  };
  std::vector<Leg> legs {};
  std::vector<std::vector<std::size_t>> by_source {};
  std::vector<Amount> assigned {};
  std::unique_ptr<detail::PriorityFlow> controller {};
};

struct PhysicalSet {
  LspSetId id;
  std::shared_ptr<const Eligibility> eligibility;
  std::unique_ptr<FlowPolicy> owner;
  std::optional<detail::U128> design {detail::U128 {}};  // nullopt: unlimited
  std::vector<detail::TunnelSetupResult> slots {};
  std::vector<Amount> live {};
  std::vector<detail::T2Layout::Pair> heads {};  // T2: the tunnels of every reachable head
  std::vector<NodeId> roster {};  // the heads that can have tunnels, ascending
  std::vector<detail::U128> chosen {};  // T2: by head, what the choices send beside the design; may be empty

  [[nodiscard]] const detail::PolicyEngine& engine() const noexcept { return detail::PolicyAccess::engine(*owner); }
  [[nodiscard]] const DistributedTE* strict() const noexcept { return std::get_if<DistributedTE>(&engine().config.routing); }
  // The program of a set whose tunnels are laid already.
  [[nodiscard]] std::shared_ptr<const ForwardingProgram> laid() const noexcept {
    const auto* pinned = std::get_if<Pinned>(&engine().config.routing);
    return pinned != nullptr ? pinned->program : nullptr;
  }
  [[nodiscard]] const Eligibility* marks() const noexcept {
    if (laid()) return nullptr;
    if (const auto* t1 = strict()) return t1->last_resort.get();
    return std::get<CentralizedTE>(engine().config.routing).last_resort.get();
  }
};

// The tunnels of a laid set as slots. They all carry equal shares and must be usable.
std::vector<detail::TunnelSetupResult> laid_slots(const PhysicalSet& set) {
  std::vector<detail::TunnelSetupResult> slots;
  const auto program = set.laid();
  std::vector<Amount> weight(set.roster.size(), 0);
  for (const auto& t : program->tunnels()) {
    const auto at = std::ranges::lower_bound(set.roster, t.head);
    if (at == set.roster.end() || *at != t.head) throw std::invalid_argument("the tunnels of an LSP set must start at its heads");
    const auto h = static_cast<std::size_t>(at - set.roster.begin());
    if (t.status == TunnelStatus::Up) {
      if (t.weight == 0 || (weight[h] != 0 && weight[h] != t.weight)) {
        throw std::invalid_argument("the tunnels of a head in an LSP set must have equal weights");
      }
      weight[h] = t.weight;
      if (set.eligibility && std::ranges::any_of(*t.edges, [&](EdgeId e) { return !set.eligibility->allows_edge(e); })) {
        throw std::invalid_argument("a tunnel of a Pinned LSP set uses an edge that the set or its claims exclude");
      }
    }
    slots.push_back({.roster_index = static_cast<std::int32_t>(h), .local_index = t.local_index, .status = t.status,
                     .edges = t.edges.value_or(std::vector<EdgeId> {}), .path_cost = t.path_cost.value_or(0),
                     .planned = t.planned_bandwidth});
  }
  return slots;
}

// The LSP sets by rank, each with the policy that validates it. `mask_of` gives the eligibility.
template <class Mask>
std::vector<PhysicalSet> physical_sets(FlowLedger& entry, std::span<const std::pair<LspSetId, LspSet>* const> order,
                                       Mask mask_of) {
  std::vector<PhysicalSet> sets;
  sets.reserve(order.size());
  for (const auto* pair : order) {
    const auto& [id, set] = *pair;
    const auto* gl = std::get_if<CentralizedTE>(&set.routing);
    const auto* pinned = std::get_if<Pinned>(&set.routing);
    if (pinned != nullptr) {
      if (pinned->black_holes) throw std::invalid_argument("an LSP set takes no black holes");
      if (pinned->program && !detail::ProgramAccess::data(*pinned->program).split_contexts.empty()) {
        throw std::invalid_argument("a Pinned LSP set requires a program of tunnels");
      }
    } else if (!std::holds_alternative<DistributedTE>(set.routing) && (gl == nullptr || !gl->tunnel_count)) {
      throw std::invalid_argument("an LSP set requires a tunnel routing");
    }
    auto eligibility = mask_of(id, set);
    auto owner = std::make_unique<FlowPolicy>(entry, set.sources, set.destinations,
        FlowPolicyConfig {set.routing, Admission::Lossless}, eligibility.get());
    if (detail::PolicyAccess::engine(*owner).destinations.size() != 1) throw std::invalid_argument("an LSP set requires one tail");
    sets.push_back({id, std::move(eligibility), std::move(owner)});
    auto& placed = sets.back();
    const auto program = placed.laid();
    const auto heads = program ? detail::ProgramAccess::data(*program).reachable_sources : std::span<const NodeId>(placed.engine().reachable_sources);
    placed.roster.assign(heads.begin(), heads.end());
    if (program) placed.slots = laid_slots(placed);
  }
  return sets;
}

std::shared_ptr<const ForwardingProgram> set_program(const detail::PolicyEngine& pe,
    std::vector<detail::TunnelSetupResult> slots) {
  return detail::distributed_te_program(*pe.graph, pe.sources, pe.destinations, pe.reachable_sources,
      std::move(slots), pe.excluded_nodes, pe.excluded_edges);
}

Amount set_lossless_offer(const detail::PolicyEngine& pe, const std::shared_ptr<const ForwardingProgram>& program,
    std::span<const Amount> service) {
  const auto view = detail::make_forwarding_view(*pe.graph, program, nullptr, pe.allowed_destinations, nullptr);
  const auto free = [&](std::span<const EdgeId> edges, std::span<Amount> out) {
    for (std::size_t i = 0; i < edges.size(); ++i) out[i] = service[static_cast<std::size_t>(edges[i])];
  };
  return detail::lossless(view, free, 0, std::nullopt).admitted;
}

bool binds(const Claim& claim, NodeId source, LspSetId set) {
  return std::ranges::any_of(claim.lsp_sets, [&](const auto& relation) {
    return relation.first == source && std::ranges::find(relation.second, set) != relation.second.end();
  });
}

std::shared_ptr<const Eligibility> common_set_mask(const Graph& graph, LspSetId id, const LspSet& set,
    std::span<const std::pair<ClaimId, Claim>* const> claims) {
  auto mask = set.eligibility;
  auto intersect = [&](const std::shared_ptr<const Eligibility>& next) {
    if (!next) return;
    if (next->graph_uid() != graph.uid()) throw std::invalid_argument("eligibility belongs to another graph");
    if (mask && mask.get() != next.get()) mask = std::make_shared<const Eligibility>(Eligibility::intersect(*mask, *next));
    else mask = next;
  };
  if (mask && mask->graph_uid() != graph.uid()) throw std::invalid_argument("eligibility belongs to another graph");
  std::vector<EdgeId> forbidden;
  const auto offsets = graph.outgoing_offsets();
  const auto ends = graph.edge_destinations();
  for (const auto* pair : claims) {
    const auto& claim = pair->second;
    if (!std::ranges::any_of(claim.lsp_sets, [&](const auto& relation) {
          return std::ranges::find(relation.second, id) != relation.second.end();
        })) continue;
    intersect(claim.eligibility);
    for (NodeId head : set.sources) {
      if (head < 0 || head >= graph.num_nodes()) throw std::invalid_argument("LSP head is outside the graph");
      if (binds(claim, head, id)) continue;
      const auto h = static_cast<std::size_t>(head);
      for (EdgeId e = offsets[h]; e < offsets[h + 1]; ++e) {
        if (std::ranges::find(claim.synthetic_ingress, e) == claim.synthetic_ingress.end() ||
            !binds(claim, ends[static_cast<std::size_t>(e)], id)) forbidden.push_back(e);
      }
    }
  }
  if (!forbidden.empty()) intersect(std::make_shared<const Eligibility>(graph.eligibility({}, forbidden)));
  return mask;
}

std::vector<Amount> supplies(const Row& row, Amount total) {
  std::vector<Amount> out(row.sources.size(), 0);
  if (out.empty() || total == 0) return out;
  std::vector<std::size_t> live;
  for (std::size_t i = 0; i < row.sources.size(); ++i) if (!row.by_source[i].empty()) live.push_back(i);
  if (live.empty()) return out;
  if (row.source_rule == SourceAllocation::Weighted) {
    std::vector<Amount> weights, split(live.size());
    for (auto i : live) weights.push_back(row.source_weights[i]);
    detail::highest_averages(total, weights, split);
    for (std::size_t j = 0; j < live.size(); ++j) out[live[j]] = split[j];
  } else if (row.source_rule == SourceAllocation::Equal) {
    (void)detail::round_robin(total, live.size(), [&](std::size_t i, Amount x) {
      out[live[i]] = x;
      return true;
    });
  }
  return out;
}

bool has_choices(const Row& row) {
  if (row.source_rule == SourceAllocation::Optimized) return row.legs.size() > 1;
  return std::ranges::any_of(row.by_source, [](const auto& legs) { return legs.size() > 1; });
}

// One claim of a row on the room of the T2 sets: what a source, or the whole row under the
// Optimized rule, can send over several legs.
struct Choice {
  std::size_t row;
  std::size_t source;
  Amount offer;
  std::vector<std::size_t> legs;
  std::vector<Amount> shares {};
};

bool laid_together(const Row& row, std::span<const PhysicalSet> sets) {
  return !row.legs.empty() && std::ranges::all_of(row.legs, [&](const Row::Leg& leg) {
    return !sets[leg.set].strict() && !sets[leg.set].laid();
  });
}

// What a row asks of its sets. A choice among T2 sets is one claim on the room. For any other row,
// each claimant's eligible contribution counts once in each possible physical
// set's design. Actual traffic is assigned to only one leg.
void offer_mesh(const Row& row, std::size_t index, std::span<PhysicalSet> sets, std::vector<Choice>& choices) {
  const auto supply = supplies(row, row.claim->offer);
  if (has_choices(row) && laid_together(row, sets)) {
    if (row.source_rule == SourceAllocation::Optimized) {
      auto& all = choices.emplace_back(Choice {index, 0, row.claim->offer, {}});
      for (std::size_t j = 0; j < row.legs.size(); ++j) all.legs.push_back(j);
      return;
    }
    for (std::size_t s = 0; s < row.by_source.size(); ++s) {
      if (!row.by_source[s].empty()) choices.push_back({index, s, supply[s], row.by_source[s]});
    }
    return;
  }
  std::vector<std::size_t> seen;
  for (const auto& leg : row.legs) {
    if (row.source_rule == SourceAllocation::Optimized) {
      if (std::ranges::find(seen, leg.set) != seen.end()) continue;
      seen.push_back(leg.set);
    }
    const auto value = row.source_rule == SourceAllocation::Optimized ? row.claim->offer : supply[leg.source];
    auto& design = sets[leg.set].design;
    design = detail::add(*design, {0, static_cast<std::uint64_t>(value)});
  }
}

struct Contributor {
  std::size_t row;
  std::size_t source;
  Amount remaining;
};

struct Score {
  detail::U128 marks {};
  detail::U128 metric {};
  [[nodiscard]] bool before(const Score& other) const noexcept {
    return marks < other.marks || (marks == other.marks && metric < other.metric);
  }
};

// bind_mesh has checked the source and its binding, and the set was laid
// under the intersection of its members' masks. Each reachable claim sends
// its whole grant to one head. A cut-off claim can only receive zero.
bool can_group(std::span<const Row> rows, std::span<const PhysicalSet> sets) {
  return !sets.empty() && std::ranges::all_of(sets, [](const PhysicalSet& set) {
    return !set.strict() && set.live.size() <= 1;
  }) && std::ranges::all_of(rows, [](const Row& row) {
    return !row.fixed && !row.controller && row.sources.size() == 1 && row.legs.size() <= 1 &&
        row.source_rule != SourceAllocation::Weighted && row.claim->synthetic_ingress.empty();
  });
}

struct HeadTraffic {
  Amount total {0};
  Amount seen {0};
  std::vector<Contributor> members;
  // First contributor and units before each claim, followed by the end.
  std::vector<std::pair<std::size_t, Amount>> starts;
};

struct Scratch {
  std::vector<std::vector<HeadTraffic>> groups;
  bool group_probes {false};
  std::vector<Amount> service;
  std::vector<Amount> reservable;
  std::vector<Amount> planned_traffic {};  // what the tunnels of T2 sets carry
  Score score {};
};

// Keep all physical loads and signalling prefixes in one probe. The row
// attributions are projections of those loads, never a second reservation.
bool forward_mesh(const Graph& graph, std::span<const Row> rows, std::span<const PhysicalSet> sets,
                  std::span<const Amount> grants, Scratch& scratch, std::vector<PlacementResult>* projections,
                  detail::PriorityCapture* captured) {
  const bool grouped = scratch.group_probes && !projections;
  for (auto& heads : scratch.groups) {
    for (auto& head : heads) {
      head.total = head.seen = 0;
      head.members.clear();
      head.starts.clear();
    }
  }
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const auto& row = rows[i];
    if (grouped) {
      if (grants[i] == 0) continue;
      if (row.legs.empty()) return false;
      scratch.groups[row.legs.front().set].front().total += grants[i];
      continue;
    }
    if (row.fixed != nullptr || row.controller != nullptr) continue;
    const auto prescribed = supplies(row, grants[i]);
    Amount injected = 0;
    for (std::size_t j = 0; j < row.legs.size(); ++j) {
      const auto& leg = row.legs[j];
      const auto amount = has_choices(row) ? row.assigned[j] :
          row.source_rule == SourceAllocation::Optimized ? grants[i] : prescribed[leg.source];
      injected += amount;
      if (amount == 0) continue;
      auto& head = scratch.groups[leg.set][leg.head];
      if (head.members.empty() || head.members.back().row != i) head.starts.emplace_back(head.members.size(), head.total);
      head.members.push_back({i, leg.source, amount});
      head.total += amount;
    }
    if (injected != grants[i]) return false;
  }
  const auto ends = graph.edge_destinations();
  for (std::size_t i = 0; i < sets.size(); ++i) {
    const auto& set = sets[i];
    const auto& pe = set.engine();
    const auto* t1 = set.strict();
    const auto* marks = set.marks();
    auto& head_groups = scratch.groups[i];
    if (grouped && (head_groups.empty() || head_groups.front().total == 0)) continue;
    for (std::size_t h = 0; h < head_groups.size(); ++h) {
      auto& group = head_groups[h];
      if (group.total > 0 && set.live[h] == 0) return false;
      if (!grouped) group.starts.emplace_back(group.members.size(), group.total);
    }
    std::vector<std::size_t> projection_index(projections ? rows.size() : 0);
    std::vector<detail::TunnelSetupResult> actual;
    if (captured) {
      actual = set.slots;
      captured->sets[i].slots.resize(set.slots.size());
    }
    for (std::size_t qi = 0; qi < set.slots.size(); ++qi) {
      const auto& slot = set.slots[qi];
      auto* frozen = captured ? &captured->sets[i].slots[qi] : nullptr;
      const auto h = static_cast<std::size_t>(slot.roster_index);
      const bool live = slot.status == TunnelStatus::Up;
      const NodeId head = set.roster[h];
      // Unit x of the whole head takes live tunnel x mod n, in slot order.
      auto& group = head_groups[h];
      const Amount position = live ? group.seen++ : 0;
      const auto taken = [&](Amount units) { return detail::round_robin_share(units, set.live[h], position); };
      const Amount load = live ? taken(group.total) : 0;
      if (frozen) {
        frozen->physical_source = head;
        actual[qi].requested_bandwidth = t1 != nullptr ? load : 0;
      }
      if (projections) {
        for (std::size_t row = 0; row < rows.size(); ++row) {
          if (!std::ranges::any_of(rows[row].legs, [&](const Row::Leg& leg) { return leg.set == i && leg.head == h; })) continue;
          auto& tunnels = (*projections)[row].by_tunnel;
          projection_index[row] = tunnels.size();
          const auto entry = static_cast<std::int32_t>(tunnels.size());
          tunnels.push_back({entry, head, slot.status, {}, 0, {}});
          if (frozen) {
            frozen->members.push_back({row, entry, 0});
            const auto& ingress = rows[row].claim->synthetic_ingress;
            if (!slot.edges.empty() && std::ranges::find(ingress, slot.edges.front()) != ingress.end()) {
              frozen->physical_source = ends[static_cast<std::size_t>(slot.edges.front())];
            }
          }
          (*projections)[row].routes_changed |= live;
          (*projections)[row].weights_changed |= live;
        }
      }
      for (EdgeId e : slot.edges) {
        const auto edge = static_cast<std::size_t>(e);
        if (load > scratch.service[edge]) return false;
        scratch.service[edge] -= load;
        if (t1 == nullptr && projections != nullptr) scratch.planned_traffic[edge] += load;
        if (t1 != nullptr) {
          auto& left = scratch.reservable[edge];
          if (left < std::max(load, t1->min_unreserved_bandwidth)) return false;
          left -= load;
        }
        if (!grouped && marks != nullptr && !marks->allows_edge(e)) {
          scratch.score.marks = detail::add(scratch.score.marks, {0, static_cast<std::uint64_t>(load)});
        }
      }
      if (grouped) continue;
      scratch.score.metric = detail::add(scratch.score.metric,
          detail::mul_u64(static_cast<std::uint64_t>(load), static_cast<std::uint64_t>(slot.path_cost)));
      if (load == 0) continue;
      auto& members = group.members;
      const auto& starts = group.starts;
      for (std::size_t j = 0; j + 1 < starts.size(); ++j) {
        const auto [first, before] = starts[j];
        const auto [last, through] = starts[j + 1];
        const Amount n = taken(through) - taken(before);
        if (n == 0) continue;
        const auto index = members[first].row;
        const auto& row = rows[index];
        const auto& claim = *row.claim;
        const bool synthetic = !slot.edges.empty() &&
            std::ranges::find(claim.synthetic_ingress, slot.edges.front()) != claim.synthetic_ingress.end();
        const NodeId source = synthetic ? ends[static_cast<std::size_t>(slot.edges.front())] : head;
        const auto at = std::ranges::lower_bound(row.sources, source);
        if (at == row.sources.end() || *at != source ||
            (claim.eligibility && !claim.eligibility->allows_node(source))) return false;
        const auto source_pos = static_cast<std::size_t>(at - row.sources.begin());
        if (!binds(claim, source, set.id)) return false;
        if (claim.eligibility && std::ranges::any_of(slot.edges, [&](EdgeId e) { return !claim.eligibility->allows_edge(e); })) return false;
        Amount unassigned = n;
        for (auto k = first; k < last && unassigned != 0; ++k) {
          auto& member = members[k];
          if (row.source_rule != SourceAllocation::Optimized && member.source != source_pos) continue;
          const auto used = std::min(unassigned, member.remaining);
          member.remaining -= used;
          unassigned -= used;
        }
        if (unassigned != 0) return false;
        if (!projections) continue;
        auto& output = (*projections)[index];
        if (output.by_source) {
          auto& from = (*output.by_source)[source_pos];
          from.delivered += n;
          (void)from.admitted.add(n);
        }
        auto& tunnel = output.by_tunnel[projection_index[index]];
        tunnel.delivered += n;
        (void)tunnel.assigned.add(n);
        for (EdgeId e : slot.edges) {
          if (output.edge_flows) (*output.edge_flows)[static_cast<std::size_t>(e)] += n;
          if (t1 != nullptr && output.edge_reservations) (*output.edge_reservations)[static_cast<std::size_t>(e)] += n;
        }
        if (t1 != nullptr) output.reservations_changed = true;
        if (frozen) {
          const auto member = std::ranges::lower_bound(frozen->members, index, {}, &detail::CapturedMember::row);
          member->amount = n;
        }
      }
    }
    for (const auto& head : head_groups) {
      for (const auto& member : head.members) if (member.remaining != 0) throw std::logic_error("LSP set attribution did not conserve the offer");
    }
    if (captured) {
      const auto laid = set.laid();
      captured->sets[i].program = laid ? laid : set_program(pe, std::move(actual));
      captured->sets[i].id = set.id;
    }
  }
  return true;
}

void bind_mesh(const Graph& graph, Row& row, std::span<const PhysicalSet> sets) {
  const auto& claim = *row.claim;
  if (claim.eligibility && claim.eligibility->graph_uid() != graph.uid()) {
    throw std::invalid_argument("claim eligibility belongs to another graph");
  }
  for (NodeId source : claim.sources) if (source < 0 || source >= graph.num_nodes()) throw std::invalid_argument("claim source is outside the graph");
  for (NodeId sink : claim.destinations) if (sink < 0 || sink >= graph.num_nodes()) throw std::invalid_argument("claim destination is outside the graph");
  if (claim.sources.empty() || claim.destinations.empty()) throw std::invalid_argument("a claim requires sources and destinations");
  row.sources = claim.sources;
  std::sort(row.sources.begin(), row.sources.end());
  row.sources.erase(std::unique(row.sources.begin(), row.sources.end()), row.sources.end());
  row.source_rule = detail::source_allocation_of(detail::resolved_config({claim.routing, Admission::Lossless}).routing)
      .value_or(SourceAllocation::Equal);
  const auto* gl = std::get_if<CentralizedTE>(&claim.routing);
  if (row.source_rule == SourceAllocation::Weighted) {
    if (gl == nullptr || !gl->source_weights || gl->source_weights->size() != static_cast<std::size_t>(graph.num_nodes()) ||
        std::ranges::any_of(*gl->source_weights, [](Amount w) { return w < 0 || w >= kDomainLimit; })) {
      throw std::invalid_argument("weighted mesh sources require one weight per graph node");
    }
    for (NodeId source : row.sources) row.source_weights.push_back((*gl->source_weights)[static_cast<std::size_t>(source)]);
  }
  const auto starts = graph.edge_sources(), ends = graph.edge_destinations();
  for (EdgeId e : claim.synthetic_ingress) if (e < 0 || e >= graph.num_edges()) throw std::invalid_argument("synthetic ingress is outside the graph");
  row.by_source.resize(row.sources.size());
  for (const auto& [source, ids] : claim.lsp_sets) {
    const auto found = std::ranges::lower_bound(row.sources, source);
    if (found == row.sources.end() || *found != source) throw std::invalid_argument("an LSP ingress must be a claim source");
    const auto pos = static_cast<std::size_t>(found - row.sources.begin());
    if (std::ranges::find(claim.destinations, source) != claim.destinations.end()) throw std::invalid_argument("claim endpoints overlap");
    for (LspSetId id : ids) {
      const auto set = std::ranges::lower_bound(sets, id, {}, &PhysicalSet::id);
      if (set == sets.end() || set->id != id) throw std::invalid_argument("claim refers to an unknown LSP set");
      const auto& pe = set->engine();
      for (NodeId tail : pe.destinations) if (std::ranges::find(claim.destinations, tail) == claim.destinations.end()) {
        throw std::invalid_argument("the LSP set tail must be a claim destination");
      }
      const auto set_pos = static_cast<std::size_t>(set - sets.begin());
      bool member = false;
      for (NodeId head : pe.sources) {
        if (source != head && !std::ranges::any_of(claim.synthetic_ingress, [&](EdgeId e) {
              const auto at = static_cast<std::size_t>(e);
              return starts[at] == head && ends[at] == source;
            })) continue;
        member = true;
        const auto at = std::ranges::lower_bound(set->roster, head);
        if (at == set->roster.end() || *at != head ||
            (claim.eligibility && !claim.eligibility->allows_node(source))) continue;
        row.legs.push_back({set_pos, static_cast<std::size_t>(at - set->roster.begin()), pos});
      }
      if (!member) throw std::invalid_argument("claim ingress does not belong to its LSP set");
    }
  }
  auto key = [](const Row::Leg& leg) { return std::tuple(leg.set, leg.head, leg.source); };
  std::ranges::sort(row.legs, {}, key);
  row.legs.erase(std::unique(row.legs.begin(), row.legs.end(), [&](const auto& a, const auto& b) {
    return a.set == b.set && a.head == b.head &&
        (row.source_rule == SourceAllocation::Optimized || a.source == b.source);
  }), row.legs.end());
  for (std::size_t j = 0; j < row.legs.size(); ++j) row.by_source[row.legs[j].source].push_back(j);
  row.assigned.assign(row.legs.size(), 0);
  if (row.legs.empty()) row.empty_outcome = Termination::NoRoute;
  else if (row.source_rule == SourceAllocation::Weighted &&
           std::ranges::all_of(row.source_weights, [](Amount w) { return w == 0; })) row.empty_outcome = Termination::NoActiveWeight;
}

// T1 sets one after the other on the reservable bandwidth, then all T2 sets together on what plans
// may take after those of the laid sets. `choices` names a T2 set and head by its place among all
// of them, which `first_pair` gives by set.
struct SetLayout {
  std::vector<Amount> left {};
  std::optional<detail::RoomShares> shares {};
};

std::vector<std::size_t> first_pairs(std::span<const PhysicalSet> sets) {
  std::vector<std::size_t> first;
  std::size_t next = 0;
  for (const auto& set : sets) {
    first.push_back(next);
    if (!set.strict() && !set.laid()) next += set.roster.size();
  }
  first.push_back(next);
  return first;
}

SetLayout lay_out_sets(const Graph& graph, std::span<PhysicalSet> sets, std::span<const Amount> service,
                       std::span<const Amount> reservable, std::span<const Amount> plannable,
                       std::span<const detail::RoomClaim> choices) {
  std::vector<Amount> shadow(reservable.begin(), reservable.end()), nominal_service;
  if (std::ranges::any_of(sets, [](const PhysicalSet& s) { return s.strict() && s.marks() && s.marks()->uid() != 0; })) {
    nominal_service.assign(service.begin(), service.end());
  }
  std::vector<Amount> free(plannable.begin(), plannable.end());
  std::vector<detail::TunnelPair> pairs;
  for (auto& set : sets) {
    const auto& pe = set.engine();
    if (set.laid()) {
      for (const auto& slot : set.slots) {
        for (EdgeId e : slot.edges) {
          auto& left = free[static_cast<std::size_t>(e)];
          left = std::max(Amount {0}, left - slot.planned);
        }
      }
    } else if (!set.strict()) {
      const auto heads = detail::t2_pairs(pe, set.design);
      pairs.insert(pairs.end(), heads.begin(), heads.end());
    } else if (!(set.design == detail::U128 {}) && !pe.reachable_sources.empty()) {
      set.slots = detail::plan_priority_t1(pe, *set.design, reservable, shadow, nominal_service);
    }
  }
  auto layout = detail::t2_layout(graph, pairs, free, nullptr, {}, choices);
  auto next = layout.pairs.begin();
  for (auto& set : sets) {
    set.live.assign(set.roster.size(), 0);
    if (!set.strict() && !set.laid()) {
      const auto last = next + static_cast<std::ptrdiff_t>(set.live.size());
      set.heads.assign(std::make_move_iterator(next), std::make_move_iterator(last));
      set.slots = detail::t2_tunnels(set.heads);
      next = last;
    }
    for (const auto& slot : set.slots) {
      if (slot.status == TunnelStatus::Up) ++set.live[static_cast<std::size_t>(slot.roster_index)];
    }
  }
  return {std::move(layout.left), std::move(layout.shares)};
}

// Divide a whole offer over its sets: the shares, and the rest in proportion to them. Without any
// share it goes equally to the sets that had room, or else to all.
std::vector<Amount> divide_offer(Amount offer, std::span<const Amount> shares, std::span<const std::uint8_t> closed) {
  std::vector<Amount> out(shares.begin(), shares.end()), rest(shares.size());
  const auto missing = offer - std::accumulate(shares.begin(), shares.end(), Amount {0});
  if (missing == 0) return out;
  std::vector<Amount> weights(shares.begin(), shares.end());
  if (missing == offer) {
    const bool none = std::ranges::all_of(closed, [](auto c) { return c != 0; });
    for (std::size_t k = 0; k < out.size(); ++k) weights[k] = none || closed[k] == 0 ? 1 : 0;
  }
  detail::highest_averages(missing, weights, rest);
  for (std::size_t k = 0; k < out.size(); ++k) out[k] += rest[k];
  if (std::accumulate(out.begin(), out.end(), Amount {0}) != offer) throw std::logic_error("the parts of an offer do not add up to it");
  return out;
}

// The plan of a T2 set for its design and for what the choices send beside it.
TunnelPlan plan_of(const PhysicalSet& set, Amount lossless) {
  auto plan = detail::t2_plan(set.engine(), set.design, set.heads, lossless);
  const auto more = [](std::optional<Counter128>& to, detail::U128 units) {
    const auto sum = detail::add({to->hi, to->lo}, units);
    to = Counter128 {sum.hi, sum.lo};
  };
  for (std::size_t h = 0; h < set.chosen.size(); ++h) {
    more(plan.design_demand, set.chosen[h]);
    more(plan.by_head[h].design_demand, set.chosen[h]);
  }
  return plan;
}

// A choice is planned for its whole offer, however little of it fits.
std::vector<Amount> plan_choice(Amount offer, const detail::RoomClaim& claim, std::span<const Amount> shares,
                                const detail::RoomShares& room, std::span<PhysicalSet> sets, std::span<const std::size_t> first) {
  std::vector<std::uint8_t> closed;
  for (auto p : claim.pairs) closed.push_back(room.closed[p]);
  auto out = divide_offer(offer, shares, closed);
  for (std::size_t k = 0; k < out.size(); ++k) {
    const auto set = static_cast<std::size_t>(std::ranges::upper_bound(first, claim.pairs[k]) - first.begin()) - 1;
    auto& chosen = sets[set].chosen;
    chosen.resize(sets[set].roster.size());
    auto& head = chosen[claim.pairs[k] - first[set]];
    head = detail::add(head, detail::wide_units(out[k]));
  }
  return out;
}

// How far every row may go before others get more than their share. A row without T2 sets has no
// limit but its offer. `leg_limits` holds the shares of a row's legs if it can choose.
void limit_to_shares(std::span<const Row> rows, std::span<const Amount> offers, std::span<const PhysicalSet> sets,
                     std::span<const std::size_t> first, const detail::RoomShares& shares, std::span<const Choice> choices,
                     std::vector<Amount>& limits, std::vector<std::vector<Amount>>& leg_limits) {
  struct Member {
    std::size_t row, source;
    Amount ask;
  };
  std::vector<std::vector<Member>> members(first.back());
  std::vector<std::vector<Amount>> own(rows.size());
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const auto& row = rows[i];
    if (!laid_together(row, sets)) continue;
    own[i].assign(row.sources.size(), 0);
    if (has_choices(row)) continue;
    const auto supply = supplies(row, offers[i]);
    for (const auto& leg : row.legs) {
      const auto ask = row.source_rule == SourceAllocation::Optimized ? offers[i] : supply[leg.source];
      members[first[leg.set] + leg.head].push_back({i, leg.source, ask});
    }
  }
  for (std::size_t p = 0; p < members.size(); ++p) {
    std::vector<Amount> asks, zero(members[p].size(), 0);
    for (const auto& m : members[p]) asks.push_back(m.ask);
    const std::vector<std::uint8_t> fixed(asks.size(), 0);
    const auto fits = [&](std::span<const Amount> x) {
      Amount left = shares.units[p].front();
      return std::ranges::all_of(x, [&](Amount n) { return n <= left && ((left -= n), true); });
    };
    const auto split = fill_fixed(asks, asks, zero, fixed, fits, [](std::size_t, std::span<const Amount>) { return false; });
    for (std::size_t j = 0; j < split.size(); ++j) own[members[p][j].row][members[p][j].source] += split[j];
  }
  for (const auto& choice : choices) {
    auto& legs = leg_limits[choice.row];
    legs.resize(rows[choice.row].legs.size(), 0);
    for (std::size_t k = 0; k < choice.legs.size(); ++k) {
      legs[choice.legs[k]] = choice.shares[k];
      own[choice.row][choice.source] += choice.shares[k];
    }
  }
  for (std::size_t i = 0; i < rows.size(); ++i) {
    if (own[i].empty()) continue;
    if (rows[i].source_rule == SourceAllocation::Optimized) {
      limits[i] = std::accumulate(own[i].begin(), own[i].end(), Amount {0});
      continue;
    }
    const auto within = [&](Amount x) {
      const auto supply = supplies(rows[i], x);
      return std::ranges::equal(supply, own[i], std::ranges::less_equal {});
    };
    limits[i] = within(offers[i]) ? offers[i] : detail::last_fitting(Amount {0}, offers[i], within);
  }
}

// Read each row's tunnels in the same captured order as its by_tunnel counters.
std::vector<std::vector<const Tunnel*>> row_tunnels(const detail::PriorityCapture& capture) {
  std::vector<std::vector<const Tunnel*>> result(capture.rows.size());
  for (const auto& set : capture.sets) {
    const auto tunnels = set.program->tunnels();
    for (std::size_t t = 0; t < tunnels.size(); ++t) {
      for (const auto& member : set.slots[t].members) result[member.row].push_back(&tunnels[t]);
    }
  }
  return result;
}

void publish_mesh_row(const Row& row, const detail::PriorityCapture& capture, std::span<const Tunnel* const> tunnels,
                      std::uint64_t graph_uid, PlacementResult& result) {
  LspSetId set_id = -1;
  bool single_set = true;
  for (const auto& relation : row.claim->lsp_sets) {
    for (auto id : relation.second) {
      if (set_id == -1) set_id = id;
      else if (set_id != id) single_set = false;
    }
  }
  if (single_set && set_id != -1) {
    const auto at = std::ranges::lower_bound(capture.plans, set_id, {}, &std::pair<LspSetId, TunnelPlan>::first);
    if (at != capture.plans.end() && at->first == set_id) result.plan = at->second;
    const auto& program = std::ranges::lower_bound(capture.sets, set_id, {}, &detail::CapturedSet::id)->program;
    const auto physical = program->tunnels();
    const bool dense = physical.empty() || static_cast<std::size_t>(physical.back().entry_id) == physical.size() - 1;
    if (dense && std::ranges::equal(tunnels, physical, {}, std::identity {}, [](const Tunnel& t) { return &t; })) {
      result.program = program;
      return;
    }
  }

  detail::ProgramData data;
  data.graph_uid = graph_uid;
  std::vector<NodeId> heads, tails = row.claim->destinations;
  data.tunnels.reserve(tunnels.size());
  data.entries.reserve(tunnels.size());
  for (const auto* tunnel : tunnels) {
    auto& t = data.tunnels.emplace_back(*tunnel);
    t.entry_id = static_cast<std::int32_t>(data.entries.size());
    detail::ProgramEntry entry;
    entry.entry_id = entry.tunnel_position = t.entry_id;
    entry.head = t.head;
    entry.weight = t.weight;
    entry.min_route_cost = t.path_cost.value_or(kUnreachable);
    data.entries.push_back(entry);
    heads.push_back(t.head);
  }
  if (heads.empty()) heads = row.sources;
  std::ranges::sort(heads);
  heads.erase(std::unique(heads.begin(), heads.end()), heads.end());
  std::ranges::sort(tails);
  tails.erase(std::unique(tails.begin(), tails.end()), tails.end());
  data.initialize_storage(heads, tails, std::nullopt);
  result.program = detail::ProgramAccess::make(std::move(data));
}

// Do not hand a fixed turn any part of another controller's protected peak.
bool protect(std::span<const Row> rows, std::span<Amount> spare) {
  for (const auto& row : rows) {
    if (!row.controller) continue;
    const auto peak = row.controller->peaks();
    for (std::size_t e = 0; e < spare.size(); ++e) {
      if (peak[e] > spare[e]) return false;
      spare[e] -= peak[e];
    }
  }
  return true;
}

} // namespace

// On an entirely routed priority no fixed program needs to be evaluated
// at a tentative level. Keep each row's pending increments on its current
// path, and materialize them only at the row's next event. Each direction
// independently indexes the rows that need its unprotected capacity.
std::vector<Amount> detail::fill_free(std::span<PriorityFlow* const> rows, std::span<const Amount> offers,
                             std::span<const Amount> entry_service) {
  struct Turn {
    std::uint64_t bucket;
    std::size_t row;
    Amount before;
  };
  struct Event {
    Turn turn;
    EdgeId edge;  // -1: the claim's own limit or first returning turn
    std::uint64_t version;
  };
  const auto less = [&](const Turn& a, const Turn& b) {
    if (a.bucket != b.bucket) return a.bucket < b.bucket;
    const auto cmp = detail::compare_turns(a.before, offers[a.row], b.before, offers[b.row]);
    return cmp < 0 || (cmp == 0 && a.row < b.row);
  };
  const auto later = [&](const Event& a, const Event& b) { return less(b.turn, a.turn); };
  const auto turn = [&](std::size_t row, Amount before) {
    return Turn {detail::turn_bucket(before, offers[row]), row, before};
  };
  struct Cursor {
    Amount limit {0};
    std::uint64_t version {0};
    std::vector<EdgeId> shared {};
  };
  struct Resource {
    std::uint64_t version {0};
    std::vector<std::size_t> members {};
    bool stale {false};
  };
  std::priority_queue<Event, std::vector<Event>, decltype(later)> events(later);
  std::vector<Cursor> cursor(rows.size());
  std::vector<Resource> resources(entry_service.size());
  std::vector<Amount> spare(entry_service.begin(), entry_service.end()), current, old_peak, grants(rows.size());
  std::vector<EdgeId> dirty, debited;
  std::vector<Turn> tied;
  auto amount_before = [&](std::size_t row, std::uint64_t bucket) {
    const auto x = rows[row]->amount();
    return std::max(x, std::min(cursor[row].limit, detail::turns_before(bucket, offers[row])));
  };
  auto amount_at = [&](std::size_t row, const Turn& frontier) {
    const auto n = amount_before(row, frontier.bucket);
    if (n == cursor[row].limit || n == offers[row]) return n;
    if (detail::turns_before(frontier.bucket + 1, offers[row]) <= n) return n;
    const auto cmp = detail::compare_turns(n, offers[row], frontier.before, offers[frontier.row]);
    return cmp < 0 || (cmp == 0 && row < frontier.row) ? n + 1 : n;
  };
  auto overflow = [&](EdgeId e) {
    const auto edge = static_cast<std::size_t>(e);
    auto& resource = resources[edge];
    ++resource.version;
    resource.stale = false;
    if (resource.members.empty()) return;
    if (resource.members.size() == 1) {
      const auto i = resource.members.front();
      const auto x = rows[i]->amount();
      if (cursor[i].limit - x > spare[edge]) events.push({turn(i, x + spare[edge]), e, resource.version});
      return;
    }
    auto left_before = [&](std::uint64_t bucket) {
      Amount left = spare[edge];
      for (auto row : resource.members) {
        left -= amount_before(row, bucket) - rows[row]->amount();
        if (left < 0) return Amount {-1};
      }
      return left;
    };
    Amount wanted = spare[edge];
    long double served = 0, offered = 0;
    for (auto i : resource.members) {
      const auto x = rows[i]->amount();
      if (wanted >= 0) wanted -= cursor[i].limit - x;
      served += x;
      offered += offers[i];
    }
    if (wanted >= 0) return;
    // The continuous level is only a guess for a checked affordable prefix.
    // Finish a short remainder by exact turns, including the first failed
    // one. If the guess is poor, the full integer bisection still applies.
    const long double guess = std::max(0.0L,
        (served + spare[edge] - static_cast<long double>(resource.members.size())) / offered);
    if (guess < 1) {
      const auto prefix = static_cast<std::uint64_t>(std::ldexp(guess, 64));
      Amount left = left_before(prefix);
      if (left >= 0 && static_cast<std::uint64_t>(left) <= 2 * resource.members.size()) {
        tied.clear();
        const auto turn_later = [&](const Turn& a, const Turn& b) { return less(b, a); };
        for (auto i : resource.members) {
          const auto next = amount_before(i, prefix);
          if (next < cursor[i].limit) tied.push_back(turn(i, next));
        }
        std::make_heap(tied.begin(), tied.end(), turn_later);
        while (left-- > 0) {
          std::pop_heap(tied.begin(), tied.end(), turn_later);
          const auto next = tied.back();
          if (next.before + 1 == cursor[next.row].limit) tied.pop_back();
          else {
            tied.back() = turn(next.row, next.before + 1);
            std::push_heap(tied.begin(), tied.end(), turn_later);
          }
        }
        if (tied.empty()) throw std::logic_error("priority controller resource event exhausted its turns");
        events.push({tied.front(), e, resource.version});
        return;
      }
    }
    const auto lo = detail::last_fitting(std::uint64_t {0}, detail::kAfterAllTurns,
                                         [&](std::uint64_t before) { return left_before(before) >= 0; });
    tied.clear();
    for (auto row : resource.members) {
      const auto next = amount_before(row, lo);
      if (next < cursor[row].limit) {
        const auto key = turn(row, next);
        if (key.bucket == lo) tied.push_back(key);
      }
    }
    const auto accepted = static_cast<std::size_t>(left_before(lo));
    if (accepted >= tied.size()) throw std::logic_error("priority controller resource event has no failing turn");
    const auto first = tied.begin() + static_cast<std::ptrdiff_t>(accepted);
    std::nth_element(tied.begin(), first, tied.end(), less);
    events.push({*first, e, resource.version});
  };
  auto attach = [&](std::size_t row) {
    auto& q = cursor[row];
    auto& flow = *rows[row];
    q.limit = flow.amount() + flow.own_path_room();
    if (q.limit > flow.amount()) flow.shared_path(q.shared);
    for (EdgeId e : q.shared) {
      resources[static_cast<std::size_t>(e)].members.push_back(row);
      dirty.push_back(e);
    }
    if (q.limit < offers[row]) events.push({turn(row, q.limit), -1, q.version});
  };
  auto detach = [&](std::size_t row) {
    auto& q = cursor[row];
    for (EdgeId e : q.shared) {
      auto& resource = resources[static_cast<std::size_t>(e)];
      auto& list = resource.members;
      list.erase(std::find(list.begin(), list.end(), row));
      // Leaving only removes future uses. The old prediction can be early,
      // not late, so refine it when it reaches the top of the queue.
      resource.stale = true;
    }
    q.shared.clear();
    ++q.version;
    q.limit = rows[row]->amount();
  };
  auto settle = [&] {
    std::sort(dirty.begin(), dirty.end());
    dirty.erase(std::unique(dirty.begin(), dirty.end()), dirty.end());
    for (EdgeId e : dirty) overflow(e);
    dirty.clear();
  };
  auto resolve = [&](const Turn& frontier) {
    current = spare;
    for (std::size_t j = 0; j < rows.size(); ++j) {
      if (cursor[j].shared.empty()) continue;
      const auto extra = amount_at(j, frontier) - rows[j]->amount();
      for (EdgeId e : cursor[j].shared) current[static_cast<std::size_t>(e)] -= extra;
    }
  };
  for (;;) {
    for (std::size_t i = 0; i < rows.size(); ++i) {
      auto& flow = *rows[i];
      cursor[i].limit = grants[i] = flow.amount();
      if (flow.amount() == offers[i]) continue;
      if (flow.returning()) events.push({turn(i, flow.amount()), -1, cursor[i].version});
      else if (flow.prepare(spare)) attach(i);
    }
    settle();
    while (!events.empty()) {
      const auto event = events.top();
      events.pop();
      const auto row = event.turn.row;
      if (event.edge >= 0 ? resources[static_cast<std::size_t>(event.edge)].version != event.version
                          : cursor[row].version != event.version) continue;
      if (event.edge >= 0 && resources[static_cast<std::size_t>(event.edge)].stale) {
        overflow(event.edge);
        continue;
      }
      auto& flow = *rows[row];
      // This direction's prediction has been consumed. Even if the row
      // leaves it, the remaining members need a new event.
      if (event.edge >= 0) dirty.push_back(event.edge);
      flow.push(amount_at(row, event.turn) - flow.amount(), spare);
      detach(row);
      resolve(event.turn);
      if (flow.amount() != event.turn.before) throw std::logic_error("priority controller event is out of turn order");
      bool advanced = false;
      if (flow.returning()) {
        const auto peaks = flow.peaks();
        old_peak.assign(peaks.begin(), peaks.end());
        advanced = flow.return_turn(current);
        if (advanced) {
          for (std::size_t e = 0; e < spare.size(); ++e) {
            const auto debit = flow.peaks()[e] - old_peak[e];
            if (debit == 0) continue;
            spare[e] -= debit;
            dirty.push_back(static_cast<EdgeId>(e));
          }
        }
      } else if (flow.prepare(current)) {
        // Take the path before pushing: only forward arcs at their peak
        // debit shared spare for this unit. Even if this row completes,
        // the other rows on those arcs need new resource predictions.
        flow.shared_path(debited);
        flow.push(1, spare);
        dirty.insert(dirty.end(), debited.begin(), debited.end());
        advanced = true;
      }
      cursor[row].limit = flow.amount();
      if (advanced && flow.amount() < offers[row]) attach(row);
      settle();
    }
    bool gained = false, complete = true;
    for (std::size_t i = 0; i < rows.size(); ++i) {
      auto& flow = *rows[i];
      flow.push(cursor[i].limit - flow.amount(), spare);
      detach(i);
      gained |= flow.amount() > grants[i];
      grants[i] = flow.amount();
      complete &= grants[i] == offers[i];
    }
    dirty.clear();
    if (!gained || complete) return grants;
    for (const auto& row : rows) row->release(spare);
  }
}

namespace {

// Between path and resource events, the active controllers' paths are
// constant. Index their pending uses by resource and find the first
// overflowing bucket without playing the turns of that prefix.
template <class Probe, class Choose>
std::vector<Amount> fill_routed(std::span<const Row> rows, std::span<const Amount> offers, std::span<const Amount> limits,
    std::vector<Amount> grant, std::span<const std::uint8_t> choices, std::span<const Amount> entry_service,
    Probe&& probe, Choose&& choose, const Scratch& scratch) {
  std::vector<Amount> target(grant), spare(entry_service.begin(), entry_service.end());
  std::vector<Amount> fixed(rows.size(), 0);
  std::vector<std::size_t> active, turns;
  std::vector<std::vector<std::size_t>> members(spare.size());
  std::vector<EdgeId> used, path;
  std::vector<std::uint8_t> run(rows.size(), 0);
  auto make_prefix = [&](std::uint64_t before) {
    target = grant;
    for (auto i : active) {
      if (run[i] != 0) target[i] = std::max(grant[i], std::min(limits[i], detail::turns_before(before, offers[i])));
    }
  };
  auto current_spare = [&] {
    fixed = grant;
    for (std::size_t i = 0; i < rows.size(); ++i) if (rows[i].controller) fixed[i] = 0;
    if (!probe(fixed)) throw std::logic_error("priority placement: the committed fixed programs do not fit its peaks");
    spare = scratch.service;
  };
  current_spare();
  for (const auto& row : rows) if (row.controller && row.controller->amount() != 0) row.controller->release(spare);
  for (;;) {
    active.clear();
    for (std::size_t i = 0; i < rows.size(); ++i) if (grant[i] != limits[i]) active.push_back(i);
    if (active.empty()) return grant;
    bool gained = false;
    while (!active.empty()) {
      for (EdgeId e : used) members[static_cast<std::size_t>(e)].clear();
      used.clear();
      auto boundary = detail::kAfterAllTurns;
      for (auto i : active) {
        auto* flow = rows[i].controller.get();
        run[i] = 0;
        if (choices[i] != 0 || (flow && flow->returning())) {
          boundary = std::min(boundary, detail::turn_bucket(grant[i], offers[i]));
        } else if (flow && !flow->prepare(spare)) {
          // A first-round row that cannot augment now cannot augment later
          // in this round. Retire it when its own turn comes.
          boundary = std::min(boundary, detail::turn_bucket(grant[i], offers[i]));
        } else {
          run[i] = 1;
          if (flow == nullptr) continue;
          const auto limit = grant[i] + flow->own_path_room();
          if (limit < offers[i]) boundary = std::min(boundary, detail::turn_bucket(limit, offers[i]));
          flow->shared_path(path);
          for (EdgeId e : path) {
            auto& list = members[static_cast<std::size_t>(e)];
            if (list.empty()) used.push_back(e);
            list.push_back(i);
          }
        }
      }
      for (EdgeId e : used) {
        const auto edge = static_cast<std::size_t>(e);
        auto fits = [&](std::uint64_t before) {
          Amount left = spare[edge];
          for (auto i : members[edge]) {
            const auto extra = std::max(Amount {0}, std::min(limits[i], detail::turns_before(before, offers[i])) - grant[i]);
            if (extra > left) return false;
            left -= extra;
          }
          return true;
        };
        if (!fits(boundary)) boundary = detail::last_fitting(std::uint64_t {0}, boundary, fits);
      }
      {
        auto fits = [&](std::uint64_t before) {
          make_prefix(before);
          fixed = target;
          for (std::size_t i = 0; i < rows.size(); ++i) if (rows[i].controller) fixed[i] = 0;
          if (!probe(fixed)) return false;
          for (EdgeId e : used) {
            const auto edge = static_cast<std::size_t>(e);
            Amount left = scratch.service[edge];
            for (auto i : members[edge]) {
              const auto extra = target[i] - grant[i];
              if (extra > left) return false;
              left -= extra;
            }
          }
          return true;
        };
        if (!fits(boundary)) boundary = detail::last_fitting(std::uint64_t {0}, boundary, fits);
      }
      make_prefix(boundary);
      bool fixed_grew = false;
      for (auto i : active) {
        const auto extra = target[i] - grant[i];
        if (extra == 0) continue;
        gained = true;
        if (auto* flow = rows[i].controller.get()) flow->push(extra, spare);
        else fixed_grew = true;
      }
      grant = target;
      if (fixed_grew) current_spare();
      if (boundary == detail::kAfterAllTurns) break;
      turns.clear();
      for (auto i : active) {
        if (grant[i] < limits[i] && detail::turn_bucket(grant[i], offers[i]) == boundary) turns.push_back(i);
      }
      if (turns.empty()) throw std::logic_error("priority placement: event without a turn");
      std::sort(turns.begin(), turns.end(), [&](std::size_t a, std::size_t b) {
        const int cmp = detail::compare_turns(grant[a], offers[a], grant[b], offers[b]);
        return cmp < 0 || (cmp == 0 && a < b);
      });
      for (auto i : turns) {
        bool success = false;
        if (auto* flow = rows[i].controller.get()) {
          if (flow->returning()) success = flow->return_turn(spare);
          else if (flow->prepare(spare)) {
            flow->push(1, spare);
            success = true;
          }
          if (success) ++grant[i];
        } else {
          fixed = grant;
          for (std::size_t j = 0; j < rows.size(); ++j) if (rows[j].controller) fixed[j] = 0;
          ++fixed[i];
          success = choices[i] != 0 ? choose(i, fixed) : probe(fixed);
          if (success) {
            ++grant[i];
            current_spare();
          }
        }
        if (success) gained = true;
        else active.erase(std::find(active.begin(), active.end(), i));
      }
      std::erase_if(active, [&](std::size_t i) { return grant[i] == limits[i]; });
    }
    if (!gained) return grant;
    for (const auto& row : rows) if (row.controller) row.controller->release(spare);
  }
}

} // namespace

std::span<const std::pair<LspSetId, TunnelPlan>> PriorityPlacement::lsp_plans() const noexcept {
  if (!capture_) return {};
  return capture_->plans;
}

std::vector<std::pair<LspSetId, std::shared_ptr<const ForwardingProgram>>> PriorityPlacement::lsp_programs() const {
  std::vector<std::pair<LspSetId, std::shared_ptr<const ForwardingProgram>>> programs;
  if (capture_) for (const auto& set : capture_->sets) programs.emplace_back(set.id, set.program);
  return programs;
}

PriorityPlacement place_priority(std::shared_ptr<const Graph> graph,
    std::span<const std::pair<ClaimId, Claim>> claims,
    std::span<const std::pair<LspSetId, LspSet>> lsp_sets,
    std::optional<std::span<const Amount>> service, std::optional<std::span<const Amount>> reservable,
    std::optional<std::span<const Amount>> plannable, const OutputOptions& outputs) {
  if (!graph) throw std::invalid_argument("priority placement: graph is null");
  const auto physical = graph->edge_capacity_units();
  const auto C = service.value_or(physical), R = reservable.value_or(physical), P = plannable.value_or(C);
  detail::check_edge_amounts(*graph, C, "service");
  detail::check_edge_amounts(*graph, R, "reservable");
  detail::check_edge_amounts(*graph, P, "plannable");
  const auto claim_order = ranked(claims, "claim ranks must be distinct and nonnegative");
  const auto set_order = ranked(lsp_sets, "LSP set ranks must be distinct and nonnegative");

  FlowLedger entry(graph, C, R);
  auto sets = physical_sets(entry, set_order, [&](LspSetId id, const LspSet& set) {
    return common_set_mask(*graph, id, set, claim_order);
  });
  std::vector<Row> rows;
  std::vector<Choice> choices;
  std::vector<Amount> offers;
  rows.reserve(claim_order.size());
  offers.reserve(claim_order.size());
  // Validate the whole canonical roster before preparing any program.
  std::vector<std::unique_ptr<FlowPolicy>> owners;
  owners.reserve(claim_order.size());
  std::optional<detail::PriorityArcs> arcs;
  for (const auto* pair : claim_order) {
    const auto& [id, claim] = *pair;
    if (claim.offer < 0 || claim.offer >= kDomainLimit) {
      throw std::invalid_argument("claim offer must be an integer in [0, 2^62)");
    }
    offers.push_back(claim.offer);
    rows.push_back({id, nullptr, Termination::Exhausted, &claim});
    if (!claim.lsp_sets.empty()) {
      bind_mesh(*graph, rows.back(), sets);
      offer_mesh(rows.back(), rows.size() - 1, sets, choices);
      owners.push_back(nullptr);
      continue;
    }
    if (!claim.synthetic_ingress.empty() && !std::holds_alternative<Pinned>(claim.routing)) {
      throw std::invalid_argument("synthetic ingress requires an LSP set or a pinned tunnel program");
    }
    const auto* gl = std::get_if<CentralizedTE>(&claim.routing);
    if (std::holds_alternative<DistributedTE>(claim.routing) || (gl && gl->tunnel_count)) {
      throw std::invalid_argument("priority placement: reserving and counted tunnel claims require an LSP set");
    }
    owners.push_back(std::make_unique<FlowPolicy>(entry, claim.sources, claim.destinations,
        FlowPolicyConfig {claim.routing, Admission::Lossless}, claim.eligibility.get()));
  }
  for (std::size_t i = 0; i < claim_order.size(); ++i) {
    if (!owners[i]) continue;
    const auto& claim = claim_order[i]->second;
    auto& owner = *owners[i];
    const auto& engine = detail::PolicyAccess::engine(owner);
    const auto* sp = std::get_if<ShortestPaths>(&claim.routing);
    if (std::holds_alternative<CentralizedTE>(claim.routing) || (sp && sp->allocation == RouteAllocation::Optimized)) {
      if (!arcs) arcs.emplace(*graph);
      rows[i].controller = std::make_unique<detail::PriorityFlow>(engine, claim.offer, C, *arcs);
      continue;
    }
    const auto prepared = owner.evaluate(0, std::nullopt, OutputOptions {.program = true});
    const auto* original = std::get_if<Pinned>(&claim.routing);
    if (!claim.synthetic_ingress.empty()) {
      detail::ingress_sources(*graph, *prepared.program, claim.synthetic_ingress);
    }
    FlowPolicyConfig cfg {Pinned {prepared.program, original ? original->black_holes : nullptr}, Admission::Lossless};
    rows[i].fixed = std::make_unique<FlowPolicy>(entry, claim.sources, claim.destinations, std::move(cfg), claim.eligibility.get());
    rows[i].empty_outcome = engine.reachable_sources.empty() ? Termination::NoRoute : prepared.termination;
  }
  const auto first = first_pairs(sets);
  std::vector<detail::RoomClaim> asked;
  for (const auto& choice : choices) {
    auto& claim = asked.emplace_back(detail::RoomClaim {detail::wide_units(choice.offer), {}});
    for (auto j : choice.legs) claim.pairs.push_back(first[rows[choice.row].legs[j].set] + rows[choice.row].legs[j].head);
  }
  auto [left, shares] = lay_out_sets(*graph, sets, C, R, P, asked);
  auto limits = offers;
  std::vector<std::vector<Amount>> leg_limits(rows.size());
  if (shares) {
    for (std::size_t c = 0; c < choices.size(); ++c) {
      choices[c].shares = shares->units[first.back() + c];
      (void)plan_choice(choices[c].offer, asked[c], choices[c].shares, *shares, sets, first);
    }
    limit_to_shares(rows, offers, sets, first, *shares, choices, limits, leg_limits);
  }

  Scratch scratch;
  scratch.group_probes = can_group(rows, sets);
  scratch.groups.reserve(sets.size());
  for (const auto& set : sets) scratch.groups.emplace_back(set.live.size());
  const Amount service_total = std::accumulate(C.begin(), C.end(), Amount {0});
  const auto trial = [&](std::span<const Amount> grant, std::vector<PlacementResult>* projections,
                         detail::PriorityCapture* capture = nullptr) {
    scratch.service.assign(C.begin(), C.end());
    scratch.reservable.assign(R.begin(), R.end());
    scratch.score = {};
    // Check before adding any grants to a head. Offers together can exceed Amount.
    Amount left = service_total;
    for (Amount x : grant) {
      if (left < x) return false;
      left -= x;
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
      if (grant[i] == 0 || !rows[i].fixed) continue;
      const auto fixed = rows[i].fixed->evaluate(grant[i], std::nullopt, OutputOptions {.edge_flows = true});
      if (fixed.delivered != grant[i]) return false;
      for (std::size_t e = 0; e < scratch.service.size(); ++e) {
        if ((*fixed.edge_flows)[e] > scratch.service[e]) return false;
        scratch.service[e] -= (*fixed.edge_flows)[e];
      }
    }
    return forward_mesh(*graph, rows, sets, grant, scratch, projections, capture);
  };
  // Only for fixed groups is the grant vector the entire variable input
  // and a boolean the entire result. Choices read scores and controllers
  // read residual service. The final projection always runs in full.
  std::vector<Amount> accepted, refused;
  auto probe = [&](std::span<const Amount> grant) {
    if (!scratch.group_probes) return trial(grant, nullptr) && protect(rows, scratch.service);
    if (std::ranges::equal(grant, accepted)) return true;
    if (std::ranges::equal(grant, refused)) return false;
    const bool fits = trial(grant, nullptr);
    (fits ? accepted : refused).assign(grant.begin(), grant.end());
    return fits;
  };
  std::vector<std::uint8_t> chooses;
  for (const auto& row : rows) chooses.push_back(has_choices(row));
  auto choose = [&](std::size_t i, std::span<const Amount> grants) {
    auto& row = rows[i];
    std::size_t source = row.sources.size();
    if (row.source_rule != SourceAllocation::Optimized) {
      const auto before = supplies(row, grants[i] - 1);
      const auto after = supplies(row, grants[i]);
      for (std::size_t s = 0; s < before.size(); ++s) {
        if (after[s] > before[s]) source = s;
      }
      if (source == row.sources.size()) return false;
    }
    std::optional<std::size_t> best;
    Score score;
    for (std::size_t j = 0; j < row.legs.size(); ++j) {
      if (source != row.sources.size() && row.legs[j].source != source) continue;
      if (!leg_limits[i].empty() && row.assigned[j] >= leg_limits[i][j]) continue;
      ++row.assigned[j];
      if (probe(grants) && (!best || scratch.score.before(score))) {
        best = j;
        score = scratch.score;
      }
      --row.assigned[j];
    }
    if (!best) return false;
    ++row.assigned[*best];
    return true;
  };
  const bool routed = std::ranges::any_of(rows, [](const Row& row) { return row.controller != nullptr; });
  const bool all_routed = routed && std::ranges::all_of(rows, [](const Row& row) { return row.controller != nullptr; });
  std::vector<detail::PriorityFlow*> controllers;
  if (all_routed) {
    controllers.reserve(rows.size());
    for (const auto& row : rows) controllers.push_back(row.controller.get());
  }
  const auto fill = [&](std::span<const Amount> up_to, std::vector<Amount> from) {
    return routed ? fill_routed(rows, offers, up_to, std::move(from), chooses, C, probe, choose, scratch) :
        fill_fixed(offers, up_to, std::move(from), chooses, probe, choose);
  };
  std::vector<Amount> grants(rows.size(), 0);
  if (shares) {
    // Usually all shares fit, and then their turns need not be played.
    const auto whole = [&] {
      if (routed) return false;
      for (std::size_t i = 0; i < rows.size(); ++i) if (!leg_limits[i].empty()) rows[i].assigned = leg_limits[i];
      return probe(limits);
    };
    if (whole()) grants = limits;
    else {
      for (std::size_t i = 0; i < rows.size(); ++i) if (!leg_limits[i].empty()) std::ranges::fill(rows[i].assigned, 0);
      grants = fill(limits, std::move(grants));
    }
    for (auto& legs : leg_limits) legs.clear();
  }
  grants = all_routed ? detail::fill_free(controllers, offers, C) : fill(offers, std::move(grants));
  std::vector<PlacementResult> projections(rows.size());
  for (std::size_t i = 0; i < rows.size(); ++i) {
    if (rows[i].fixed || rows[i].controller) continue;
    auto& p = projections[i];
    if (outputs.edge_flows) p.edge_flows.emplace(C.size(), 0);
    if (outputs.edge_reservations) p.edge_reservations.emplace(R.size(), 0);
    if (outputs.by_source) {
      p.by_source.emplace();
      for (NodeId source : rows[i].sources) p.by_source->push_back({.source = source});
    }
  }
  auto capture = outputs.program ? std::make_shared<detail::PriorityCapture>() : nullptr;
  if (capture) {
    capture->rows.resize(rows.size());
    capture->sets.resize(sets.size());
  }
  scratch.planned_traffic.assign(C.size(), 0);
  if (!trial(grants, &projections, capture.get())) throw std::logic_error("priority placement: committed amounts do not fit");
  std::vector<std::vector<const Tunnel*>> mesh_tunnels;
  if (capture && !sets.empty()) {
    capture->plans.reserve(sets.size());
    for (std::size_t i = 0; i < sets.size(); ++i) {
      const auto& set = sets[i];
      if (set.laid()) continue;
      const auto& program = capture->sets[i].program;
      auto plan = set.strict() ? detail::distributed_te_plan(set.engine(), *set.design, program.get()) :
          plan_of(set, set_lossless_offer(set.engine(), program, C));
      capture->plans.emplace_back(set.id, std::move(plan));
    }
    mesh_tunnels = row_tunnels(*capture);
  }
  for (const auto& row : rows) {
    if (!row.controller) continue;
    const auto carried = row.controller->carried();
    for (std::size_t e = 0; e < carried.size(); ++e) {
      if (carried[e] > scratch.service[e]) throw std::logic_error("priority controller exceeds entry service");
      scratch.service[e] -= carried[e];
    }
  }

  // The plans of T2 and laid sets are out of `left` already; the rest of the traffic leaves it here.
  for (std::size_t e = 0; e < left.size(); ++e) {
    left[e] = std::max(Amount {0}, left[e] - (C[e] - scratch.service[e] - scratch.planned_traffic[e]));
  }

  PriorityPlacement result;
  result.graph_ = std::move(graph);
  result.plannable_ = std::move(left);
  result.service_ = std::move(scratch.service);
  result.reservable_ = std::move(scratch.reservable);
  result.rows_.reserve(rows.size());
  auto row_outputs = outputs;
  row_outputs.by_source |= outputs.program;
  row_outputs.residual = row_outputs.saturated_boundary_edges = false;
  std::optional<FlowLedger> after;
  if (outputs.saturated_boundary_edges) after.emplace(result.graph_, result.service_);
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const auto& claim = claim_order[i]->second;
    auto row = rows[i].controller ? rows[i].controller->result(row_outputs, C, result.service_) :
        rows[i].fixed ? rows[i].fixed->evaluate(grants[i], std::nullopt, row_outputs) : std::move(projections[i]);
    row.delivered = row.delivery_delta = row.call_delivered = grants[i];
    row.admitted = detail::counter_of(grants[i]);
    row.requested = detail::counter_of(offers[i]);
    row.unadmitted = detail::counter_of(offers[i] - grants[i]);
    row.call_undelivered = offers[i] - grants[i];
    if (rows[i].fixed && rows[i].empty_outcome != Termination::NoRoute) {
      const auto& view = detail::PolicyAccess::engine(*rows[i].fixed).view;
      row.call_path_refused = offers[i] - detail::lossless_path_limit(view, grants[i], offers[i]);
    }
    if (!rows[i].controller) {
      row.termination = offers[i] == grants[i] ? Termination::Complete :
          rows[i].empty_outcome == Termination::NoRoute || rows[i].empty_outcome == Termination::NoActiveWeight
          ? rows[i].empty_outcome : Termination::Exhausted;
    }
    if (outputs.residual) row.residual = result.service_;
    if (after) row.saturated_boundary_edges = after->saturated_boundary_edges(claim.sources, claim.eligibility.get());
    if (capture) {
      auto& saved = capture->rows[i];
      if (!rows[i].fixed && !rows[i].controller) {
        saved.sources = rows[i].sources;
        const auto tunnels = mesh_tunnels.empty() ? std::span<const Tunnel* const> {} :
            std::span<const Tunnel* const>(mesh_tunnels[i]);
        publish_mesh_row(rows[i], *capture, tunnels, result.graph_->uid(), row);
      } else {
        ForwardingReplay replay {row.program, {}, claim.synthetic_ingress};
        if (claim.synthetic_ingress.empty()) {
          for (const auto& pos : *row.by_source) replay.injections.emplace_back(pos.source, pos.delivered);
        } else {
          const auto& g = *result.graph_;
          const auto heads = g.edge_destinations();
          std::vector<Amount> offered(static_cast<std::size_t>(g.num_nodes()), 0);
          const auto tunnels = row.program->tunnels();
          for (std::size_t j = 0; j < tunnels.size(); ++j) {
            const auto& t = tunnels[j];
            if (!t.edges) continue;
            const auto e = t.edges->front();
            offered[static_cast<std::size_t>(heads[static_cast<std::size_t>(e)])] += row.by_tunnel[j].delivered;
          }
          for (std::size_t n = 0; n < offered.size(); ++n) {
            if (offered[n] != 0) replay.injections.emplace_back(static_cast<NodeId>(n), offered[n]);
          }
        }
        saved.ordinary = std::move(replay);
      }
    }
    if (!outputs.by_source) row.by_source.reset();
    result.rows_.emplace_back(rows[i].id, std::move(row));
  }
  result.capture_ = std::move(capture);
  return result;
}

LspSetPlacement place_lsp_sets(std::shared_ptr<const Graph> graph,
    std::span<const std::pair<LspSetId, LspSet>> lsp_sets,
    std::span<const std::pair<LspSetId, std::optional<Amount>>> designs,
    std::optional<std::span<const Amount>> service, std::optional<std::span<const Amount>> plannable,
    std::span<const LspChoice> choices) {
  if (!graph) throw std::invalid_argument("LSP set placement: graph is null");
  const auto C = service.value_or(graph->edge_capacity_units()), P = plannable.value_or(C);
  detail::check_edge_amounts(*graph, C, "service");
  detail::check_edge_amounts(*graph, P, "plannable");
  const auto set_order = ranked(lsp_sets, "LSP set ranks must be distinct and nonnegative");
  FlowLedger entry(graph, C);
  auto sets = physical_sets(entry, set_order, [](LspSetId, const LspSet& set) { return set.eligibility; });
  for (const auto* pair : ranked(designs, "design ranks must be distinct and nonnegative")) {
    const auto& [id, design] = *pair;
    const auto set = std::ranges::lower_bound(sets, id, {}, &PhysicalSet::id);
    if (set == sets.end() || set->id != id) throw std::invalid_argument("a design must name an LSP set");
    if (set->strict() != nullptr || set->laid()) throw std::invalid_argument("only a set of CentralizedTE takes a design");
    if (design && (*design < 0 || *design >= kDomainLimit)) {
      throw std::invalid_argument("a design must be an integer in [0, 2^62) or infinite");
    }
    if (!design && !choices.empty()) throw std::invalid_argument("an infinite design cannot stand beside choices");
    set->design = design ? std::optional(detail::wide_units(*design)) : std::nullopt;
  }
  if (designs.size() != sets.size()) throw std::invalid_argument("every LSP set needs a design");
  const auto first = first_pairs(sets);
  std::vector<detail::RoomClaim> asked;
  std::vector<std::vector<std::size_t>> reached;
  for (const auto& choice : choices) {
    if (choice.offer < 0 || choice.offer >= kDomainLimit) throw std::invalid_argument("the offer of a choice must be an integer in [0, 2^62)");
    if (choice.sets.empty()) throw std::invalid_argument("a choice needs an LSP set");
    auto& claim = asked.emplace_back(detail::RoomClaim {detail::wide_units(choice.offer), {}});
    auto& live = reached.emplace_back();
    for (std::size_t k = 0; k < choice.sets.size(); ++k) {
      const auto id = choice.sets[k];
      const auto set = std::ranges::lower_bound(sets, id, {}, &PhysicalSet::id);
      if (set == sets.end() || set->id != id) throw std::invalid_argument("a choice must name an LSP set");
      if (set->engine().sources.size() != 1) throw std::invalid_argument("the sets of a choice need one head each");
      if (std::ranges::count(choice.sets, id) != 1) throw std::invalid_argument("a choice must name each LSP set once");
      if (set->roster.empty()) continue;
      claim.pairs.push_back(first[static_cast<std::size_t>(set - sets.begin())]);
      live.push_back(k);
    }
  }
  LspSetPlacement result;
  auto [left, shares] = lay_out_sets(*graph, sets, C, C, P, asked);
  result.plannable = std::move(left);
  for (std::size_t c = 0; c < choices.size(); ++c) {
    auto& row = result.divisions.emplace_back(choices[c].sets.size(), 0);
    if (reached[c].empty()) {
      // No tail can be reached, and all is lost on the way to them.
      for (std::size_t k = 0; k < row.size(); ++k) row[k] = detail::round_robin_share(choices[c].offer, std::ssize(row), static_cast<Amount>(k));
      continue;
    }
    const auto out = plan_choice(choices[c].offer, asked[c], shares->units[first.back() + c], *shares, sets, first);
    for (std::size_t k = 0; k < out.size(); ++k) row[reached[c][k]] = out[k];
  }
  result.sets.reserve(sets.size());
  for (auto& set : sets) {
    const auto& pe = set.engine();
    auto program = set_program(pe, std::move(set.slots));
    auto plan = plan_of(set, set_lossless_offer(pe, program, C));
    result.sets.emplace_back(set.id, PlacedLspSet {std::move(program), std::move(plan)});
  }
  return result;
}

} // namespace netgraph::core
