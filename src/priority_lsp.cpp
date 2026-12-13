#include "netgraph/core/detail/priority_lsp.hpp"

#include <algorithm>
#include <numeric>

namespace netgraph::core::detail {
namespace {

constexpr U128 units(Amount value) noexcept { return {0, static_cast<std::uint64_t>(value)}; }

U128 share(U128 total, std::uint64_t members, std::uint64_t rank) noexcept {
  const auto [q, r] = divmod_wide(total, members);
  return rank < r ? add(q, {0, 1}) : q;
}

Amount narrow_through(U128 value, Amount upper) noexcept {
  return value < units(upper) ? static_cast<Amount>(value.lo) : upper;
}

struct Plan {
  std::vector<TunnelSetupResult> slots;
  std::vector<Amount> shadow;
  bool all_at_offer {true};
};

Plan plan(const PolicyEngine& pe, const DistributedTE& routing, U128 design,
          std::span<const Amount> reservable, std::span<const Amount> shadow,
          const Eligibility* marks, bool clip) {
  Plan out {{}, {shadow.begin(), shadow.end()}, true};
  const auto heads = pe.reachable_sources.size();
  const auto slots = static_cast<std::uint64_t>(routing.tunnel_count.per_head);
  const auto& g = *pe.graph;
  const Amount upper = reservable.empty() ? 0 : *std::max_element(reservable.begin(), reservable.end());
  std::vector<Amount> local;
  if (clip) local.assign(reservable.begin(), reservable.end());
  out.slots.reserve(heads * slots);
  for (std::uint64_t j = 0; j < slots; ++j) {
    for (std::size_t h = 0; h < heads; ++h) {
      const auto nominal = share(share(design, heads, h), slots, j);
      auto search = [&](Amount width, std::span<const Amount> view) {
        return setup_t1_slot(g, pe.eligibility, pe.reachable_sources[h], pe.allowed_destinations,
                             routing, pe.c0, width, view, marks);
      };
      TunnelSetupResult slot;
      if (units(upper) < nominal) slot.status = TunnelStatus::InsufficientBandwidth;
      else slot = search(static_cast<Amount>(nominal.lo), out.shadow);
      if (slot.status != TunnelStatus::Up) {
        out.all_at_offer = false;
        if (clip) {
          const Amount bound = narrow_through(nominal, upper);
          if (nominal == U128 {}) slot = search(0, local);
          else if (bound > 0) {
            slot = search(bound, local);
            if (slot.status != TunnelStatus::Up && bound != 1) {
              auto first = search(1, local);
              slot = std::move(first);
              if (slot.status == TunnelStatus::Up) {
                Amount lo = 1, hi = bound;
                while (hi - lo > 1) {
                  const Amount mid = std::midpoint(lo, hi);
                  auto candidate = search(mid, local);
                  if (candidate.status == TunnelStatus::Up) {
                    lo = mid;
                    slot = std::move(candidate);
                  } else {
                    hi = mid;
                  }
                }
              }
            }
          }
        }
      }
      slot.roster_index = static_cast<std::int32_t>(h);
      slot.local_index = static_cast<std::int32_t>(j);
      for (EdgeId e : slot.edges) {
        const auto i = static_cast<std::size_t>(e);
        const Amount width = slot.requested_bandwidth;
        if (clip) local[i] -= width;
        out.shadow[i] = std::max(Amount {0}, out.shadow[i] - width);
      }
      out.slots.push_back(std::move(slot));
    }
  }
  return out;
}

// Compare complete layouts by forwarding on the nominal service view.
ProgramFlow nominal_flow(const PolicyEngine& pe, const Plan& selected, U128 design, std::span<const Amount> service) {
  const auto& g = *pe.graph;
  const auto program = distributed_te_program(g, pe.sources, pe.destinations, pe.reachable_sources,
      selected.slots, pe.excluded_nodes, pe.excluded_edges);
  auto view = make_forwarding_view(g, program, nullptr, pe.allowed_destinations, nullptr);
  const auto free = [&](std::span<const EdgeId> edges, std::span<Amount> out) {
    for (std::size_t i = 0; i < edges.size(); ++i) out[i] = service[static_cast<std::size_t>(edges[i])];
  };
  std::vector<Amount> injections(view.num_sources());
  if (!(units(kDomainLimit - 1) < design)) {
    source_shares(view, static_cast<Amount>(design.lo), injections);
  } else {
    view.nominal_entry_supply_.resize(view.data->entries.size());
    for (std::size_t h = 0; h < view.num_sources(); ++h) {
      const auto entries = view.entries_for_source(h);
      auto live = [&](std::int32_t e) { return view.data->entries[static_cast<std::size_t>(e)].weight != 0; };
      const auto count = static_cast<std::uint64_t>(std::ranges::count_if(entries, live));
      const auto offered = share(design, view.num_sources(), h);
      std::uint64_t rank = 0;
      for (auto e : entries) if (live(e)) view.nominal_entry_supply_[static_cast<std::size_t>(e)] = share(offered, count, rank++);
    }
  }
  return lossy(view, free, injections);
}

} // namespace

std::vector<TunnelSetupResult> plan_priority_t1(
    const PolicyEngine& pe, U128 design, std::span<const Amount> reservable,
    std::vector<Amount>& shadow, std::vector<Amount>& nominal_service) {
  if (design == U128 {} || pe.reachable_sources.empty()) return {};
  const auto& routing = std::get<DistributedTE>(pe.config.routing);
  const auto* marks = routing.last_resort.get();
  if (marks != nullptr && marks->uid() == 0) marks = nullptr;
  auto selected = plan(pe, routing, design, reservable, shadow, marks, marks == nullptr);
  if (marks != nullptr) {
    auto choose = [&](Plan candidate, bool clipped) {
      auto delivered = nominal_flow(pe, candidate, design, nominal_service);
      if (units(delivered.delivered) < design) {
        auto ordinary = plan(pe, routing, design, reservable, shadow, nullptr, clipped);
        auto flow = nominal_flow(pe, ordinary, design, nominal_service);
        if (flow.delivered > delivered.delivered) return ordinary;
      }
      return candidate;
    };
    selected = choose(std::move(selected), false);
    if (!selected.all_at_offer) selected = choose(plan(pe, routing, design, reservable, shadow, marks, true), true);
  }
  shadow = std::move(selected.shadow);
  // The comparison view only matters if a later set has a mark preference.
  if (!nominal_service.empty()) {
    const auto flow = nominal_flow(pe, selected, design, nominal_service);
    for (const auto& entry : flow.entries) {
      for (const auto& [e, x] : entry.edge_flows) nominal_service[static_cast<std::size_t>(e)] -= x;
    }
  }
  return selected.slots;
}

} // namespace netgraph::core::detail
