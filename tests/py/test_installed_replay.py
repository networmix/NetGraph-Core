"""Loss attribution with complete installed forwarding tables."""

import pytest

from netgraph_core import replay_installed


def test_local_drop_keeps_prefix_load_and_explicit_priority():
    # The first branch uses edge 0 and reaches a node with no route.
    no_route = ([10, 11, 12], [0, 2, 3, 3], [0, 1, -1], [1, 2, -1], [0, 0, 7])
    refused = ([20], [0, 1], [2], [-1], [8])
    remaining, rows = replay_installed(
        [3, 4, 9], [no_route, refused], [(0, 0, 5, 3), (0, 0, 0, 5), (1, 0, 5, 4)]
    )

    assert remaining == (0, 1, 9)
    assert rows == (
        (1, ((0, 0, 10, 0, 2, 0), (1, 1, 10, 0, 1, 1))),
        (2, ((0, 0, 10, 0, 3, 3), (1, 1, 10, 0, 2, 2), (2, -1, 11, 7, 3, 0))),
        (0, ((0, 2, 20, 8, 4, 0),)),
    )


def test_whole_remainder_on_a_full_edge_follows_input_order():
    table = ([3, 4], [0, 1, 1], [0], [1], [0])
    assert replay_installed([1], [table], [(0, 0, 2, 1), (0, 0, 2, 1)]) == (
        (0,),
        ((1, ((0, 0, 3, 0, 1, 1),)), (0, ((0, 0, 3, 0, 1, 0),))),
    )


def test_rejects_non_topological_forwarding():
    table = ([3], [0, 1], [0], [0], [0])
    with pytest.raises(ValueError, match="invalid installed forwarding branch"):
        replay_installed([1], [table], [(0, 0, 0, 1)])


def test_opposite_edge_orders_settle_the_shared_loss_rule():
    a = ([0, 1, 2], [0, 1, 2, 2], [0, 1], [1, 2], [0, 0])
    b = ([3, 1, 4], [0, 1, 2, 2], [1, 0], [1, 2], [0, 0])
    assert replay_installed([5, 5], [a, b], [(0, 0, 0, 8), (1, 0, 0, 8)]) == (
        (0, 0),
        (
            (2, ((0, 0, 0, 0, 8, 4), (1, 1, 1, 0, 4, 2))),
            (1, ((0, 1, 3, 0, 8, 3), (1, 0, 1, 0, 3, 1))),
        ),
    )
