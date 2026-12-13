import copy
import importlib.machinery
import os
import sys
from fractions import Fraction
from pathlib import Path
from types import ModuleType

import numpy as np
import pytest

import netgraph_core as ngc


def graph():
    return ngc.Graph(2, [0, 0], [1, 1], [6, 4], [5, 6], 1)


@pytest.mark.parametrize("index", [0, 1])
def test_missing_values_have_a_location(index):
    for hidden in (0, 6):
        capacities = np.ma.array([hidden, 4], mask=[i == index for i in range(2)])
        with pytest.raises(
            TypeError, match=rf"^edge_capacity_units\[{index}\].*missing"
        ):
            ngc.Graph(2, [0, 0], [1, 1], capacities, [5, 6], 1)
        with pytest.raises(TypeError, match=rf"^x\[{index}\].*missing"):
            ngc.to_units(capacities, 1)
        with pytest.raises(
            TypeError, match=rf"^residual \(units\)\[{index}\].*missing"
        ):
            ngc.spf(
                graph(), [0], ngc.SpfOptions(ngc.Direction.FORWARD, residual=capacities)
            )
        with pytest.raises(TypeError, match=rf"^edge_weights\[{index}\].*missing"):
            ngc.ShortestPaths(edge_weights=capacities)
    present = np.ma.array([6, 4], mask=[False, False])
    assert ngc.to_units(present, 1).tolist() == [6, 4]
    assert ngc.Graph(
        2, [0, 0], [1, 1], present, [5, 6], 1
    ).edge_capacity_units().tolist() == [6, 4]


def test_rate_floor_and_subunit_refusal():
    assert ngc.to_units(9, 2) == 4
    assert ngc.to_units([0, 2, 9], 2).tolist() == [0, 1, 4]
    with pytest.raises(ValueError, match="below one unit"):
        ngc.to_units(1, 2)


def test_masked_integer_scalar_refuses_the_hidden_value():
    masked = np.ma.array(3, mask=True)
    with pytest.raises(TypeError, match="^offer is missing"):
        ngc.Claim(0, 1, masked, ngc.ShortestPaths())
    with pytest.raises(TypeError, match="^offer is missing"):
        ngc.EvaluationOptions(
            ngc.FlowPolicyConfig(routing=ngc.ShortestPaths()), offer=masked
        )
    with pytest.raises(TypeError, match="^x is missing"):
        ngc.to_units(masked, 1)


@pytest.mark.parametrize("index", [0, 1])
def test_vector_errors_name_the_first_bad_entry(index):
    for bad, kind in [(True, TypeError), (-2, ValueError), (None, TypeError)]:
        values = [5, 7]
        values[index] = bad
        with pytest.raises(kind, match=rf"\bx\[{index}\]"):
            ngc.to_units(values, 1)
    values = [0, 0]
    values[index] = 1 << 35
    with pytest.raises(ValueError, match=rf"^synthetic_ingress\[{index}\]"):
        ngc.Claim(0, 1, 1, ngc.ShortestPaths(), synthetic_ingress=values)


def test_only_exact_factors_and_inclusive_cost_boundary():
    for x in (1.2, np.float32(1.2), "1.2", True):
        with pytest.raises(TypeError, match="CostStretch factor"):
            ngc.CostStretch(x)
    for x, expected in [(Fraction(6, 5), [5, 6]), (Fraction(119, 100), [5])]:
        options = ngc.KspOptions(2, cost_ceiling=ngc.CostStretch(x))
        assert [cost for cost, _ in ngc.ksp(graph(), 0, 1, options)] == expected


@pytest.mark.parametrize(
    "variable, other_variable, call",
    [
        (
            "NGRAPH_CORE_BATCH_THREADS",
            "NGRAPH_CORE_SENSITIVITY_THREADS",
            lambda g, o, **kw: ngc.evaluate_pairs(g, [(0, 1)], o, **kw)[0],
        ),
        (
            "NGRAPH_CORE_SENSITIVITY_THREADS",
            "NGRAPH_CORE_BATCH_THREADS",
            lambda g, o, **kw: ngc.evaluate_edge_failures(g, 0, 1, o, **kw).baseline,
        ),
    ],
)
@pytest.mark.parametrize(
    "value, rejected_value",
    [
        pytest.param(None, None, id="unset"),
        # On Windows, assigning an empty string removes the variable.
        pytest.param("", None if sys.platform == "win32" else "", id="empty"),
        ("2", None),
        ("oops", "oops"),
        ("0", "0"),
        ("4097", "4097"),
        ("2 ", "2 "),
        *(
            [pytest.param(b"2\xa0", r"2\xa0", id="non-ASCII-byte")]
            if os.supports_bytes_environ
            else []
        ),
    ],
)
def test_worker_environment_is_validated_when_used(
    monkeypatch, variable, other_variable, call, value, rejected_value
):
    g = graph()
    options = ngc.EvaluationOptions(ngc.FlowPolicyConfig(routing=ngc.ShortestPaths()))
    monkeypatch.setenv(other_variable, "oops")
    if value is None:
        monkeypatch.delenv(variable, raising=False)
    elif isinstance(value, bytes):
        monkeypatch.setitem(os.environb, variable.encode("ascii"), value)
    else:
        monkeypatch.setenv(variable, value)
    if rejected_value is None:
        assert call(g, options).delivered == 6
    else:
        with pytest.raises(ValueError) as error:
            call(g, options)
        assert error.type is ValueError
        assert str(error.value) == (
            f"{variable} must be an integer in [1, 4096] (got '{rejected_value}')"
        )
        assert call(g, options, workers=1).delivered == 6


def test_unknown_admission_is_reported_as_it_is():
    cfg = ngc.FlowPolicyConfig(
        routing=ngc.ShortestPaths(), admission=ngc.Admission(123)
    )
    assert "admission=Admission(123)" in repr(cfg)
    with pytest.raises(ValueError, match="admission"):
        ngc.evaluate_demand(graph(), 0, 1, ngc.EvaluationOptions(cfg))


def test_import_files_describe_the_live_package(monkeypatch, tmp_path):
    package, native = ngc.import_files()
    assert package == Path(ngc.__file__).absolute()
    assert native.samefile(sys.modules[ngc.Graph.__module__].__file__)
    assert native.is_absolute() and native.is_file()
    assert any(native.name.endswith(s) for s in importlib.machinery.EXTENSION_SUFFIXES)
    replacement = ModuleType(ngc.Graph.__module__)
    replacement.__file__ = str(tmp_path / native.name)
    monkeypatch.setitem(sys.modules, replacement.__name__, replacement)
    assert ngc.import_files() == (package, native)


def test_ledger_uses_the_graph_view_and_standard_shallow_copy():
    g = graph()
    ledger = ngc.FlowLedger(g, [3, 4])
    assert not hasattr(ledger, "edge_capacity_units")
    assert not hasattr(ledger, "copy")
    assert "__deepcopy__" not in type(ledger).__dict__
    retained_graph = ledger.graph()
    view = retained_graph.edge_capacity_units()
    assert np.shares_memory(view, g.edge_capacity_units())
    assert not view.flags.writeable
    policy = ngc.FlowPolicy(
        ledger, 0, 1, ngc.FlowPolicyConfig(routing=ngc.ShortestPaths())
    )
    assert policy.place(1).delivered == 1
    with pytest.raises(ValueError, match="bound"):
        copy.copy(ledger)
    del policy
    cloned = copy.copy(ledger)
    assert cloned.records()[0].flow_id[0] != ledger.records()[0].flow_id[0]
    assert cloned.residual().tolist() == [2, 4]
    del cloned, ledger, g, retained_graph
    assert view.tolist() == [6, 4]


def test_only_documented_graph_identity_accessors_are_bound():
    g = graph()
    mask = g.eligibility()
    path = ngc.Path(g, [[0]])
    assert not hasattr(mask, "graph_uid")
    assert not hasattr(path, "graph_uid")
    assert not hasattr(ngc.FlowLedger(g), "uid")
    assert path.to_dag().graph_uid() == g.uid()
