import numpy as np
import pytest

from stochforge.classification import classify_graph_atlas, find_strong_mpemba_for_network
from stochforge.search import find_strong_mpemba_example


def test_fixed_network_routine_reproduces_known_example():
    ex = find_strong_mpemba_example(seed=3)
    assert ex is not None
    found = find_strong_mpemba_for_network(
        ex["edges"], ex["energies"], kind=ex["kind"], T_bath=ex["T_bath"]
    )
    assert found is not None
    assert found["result"].strong_mpemba
    assert found["result"].crossing_time is not None
    assert found["result"].crossing_time > 0.0
    # Degenerate energies cannot produce a quench protocol.
    assert find_strong_mpemba_for_network(ex["edges"], np.zeros(ex["n"])) is None


def test_classify_graph_atlas_small():
    summary = classify_graph_atlas(n=4, n_energy_samples=1, seed=0, max_graphs=3)
    assert summary["n"] == 4
    assert summary["n_graphs"] == 3
    assert summary["per_graph_hits"].shape == (3,)
    assert summary["n_checked"] == 3
    assert summary["n_found"] == len(summary["examples"]) == int(summary["per_graph_hits"].sum())
    for ex in summary["examples"]:
        assert ex["result"].strong_mpemba
    with pytest.raises(ValueError):
        classify_graph_atlas(n=2)
