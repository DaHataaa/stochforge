import numpy as np
import pytest

from stochforge import (
    current_increments,
    entropy_production_rate,
    long_time_cumulants,
    reversible_generator,
    stationary_distribution,
)
from stochforge.wtd import (
    best_observed_link,
    counterexample_2601_04039,
    entropy_bounds,
    link_tur_bound,
    search_wtd_tur_counterexample,
    wtd_bound,
)


@pytest.fixture(scope="module")
def counterexample():
    ex = counterexample_2601_04039()
    return ex["W"], ex["link"]


def test_explicit_counterexample_matches_paper(counterexample):
    W, link = counterexample
    pi = stationary_distribution(W)
    assert np.allclose(pi, [0.25355774, 0.29519462, 0.23006321, 0.22118443], atol=1e-7)
    b = wtd_bound(W, link)
    assert b["sigma_L"] == pytest.approx(12.2040771091307, rel=1e-6)
    assert b["sigma_l"] == pytest.approx(11.9477707076164, rel=1e-6)
    assert b["sigma_t"] == pytest.approx(0.2563064015, rel=1e-5)
    assert b["traffic"] == pytest.approx(15.9578515161254, rel=1e-9)
    assert b["P_plus"] == pytest.approx(0.332652952177398, rel=1e-9)
    assert b["P_minus"] == pytest.approx(0.667347047822602, rel=1e-9)
    assert b["P_same_plus"] == pytest.approx(0.0565635811515161, rel=1e-8)
    assert b["P_same_minus"] == pytest.approx(0.529724584913357, rel=1e-8)
    assert b["sigma_t"] > 0.0 and b["sigma_l"] > 0.0
    # Orientation of the observed link must not matter.
    assert wtd_bound(W, link[::-1])["sigma_L"] == pytest.approx(b["sigma_L"], rel=1e-12)


def test_tur_and_exact_entropy_bounds_for_counterexample(counterexample):
    W, link = counterexample
    tur = link_tur_bound(W, link)
    lt = long_time_cumulants(W, current_increments(4, *link))
    assert tur["mean_rate"] == pytest.approx(abs(lt["mean_rate"]), rel=1e-12)
    assert tur["sigma_TUR"] == pytest.approx(2.0 * lt["mean_rate"] ** 2 / lt["variance_rate"], rel=1e-12)
    assert tur["sigma_TUR"] == pytest.approx(12.3527084, rel=1e-5)
    sigma = entropy_production_rate(W)
    assert sigma == pytest.approx(40.99083759, rel=1e-7)
    eb = entropy_bounds(W, link)
    assert eb["both_valid"]
    assert not eb["wtd_tighter_than_tur"]
    assert eb["sigma_WTD"] < eb["sigma_TUR"] < eb["sigma_exact"]


def test_reversible_chain_has_zero_bounds():
    edges = [(0, 1), (1, 2), (2, 0)]
    energies = np.array([0.0, 1.0, -0.5])
    W = reversible_generator(edges, energies, beta=1.0, kind="metropolis")
    assert entropy_production_rate(W) == pytest.approx(0.0, abs=1e-12)
    link = best_observed_link(W)
    tur = link_tur_bound(W, link)
    assert tur["sigma_TUR"] == pytest.approx(0.0, abs=1e-10)
    b = wtd_bound(W, link)
    assert b["sigma_L"] == pytest.approx(0.0, abs=1e-5)


def test_search_finds_counterexample():
    res = search_wtd_tur_counterexample(
        seed=3, max_trials=1500, n_grid=1500, tail_factor=28.0
    )
    assert res is not None
    assert res["sigma_WTD"] < res["sigma_TUR"] < res["sigma_exact"]
    assert np.allclose(res["W"].sum(axis=1), 0.0, atol=1e-9)
    assert res["sigma_WTD"] > 0.0
    # The found network reproduces the bounds at full resolution.
    W = res["W"]
    link = res["link"]
    assert link_tur_bound(W, link)["sigma_TUR"] == pytest.approx(res["sigma_TUR"], rel=1e-9)
    assert wtd_bound(W, link)["sigma_L"] == pytest.approx(res["sigma_WTD"], rel=1e-9)
