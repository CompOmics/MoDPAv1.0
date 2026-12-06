"""Tests for `bh_adjust` in `4-pathway-ORA/reactome_local_ora.py`.

Every FDR of the offline Reactome ORA (`LocalReactome.run_ora` and `run_ora_background`)
comes out of this function. It is checked against `scipy.stats.false_discovery_control`,
which implements the same Benjamini-Hochberg procedure, and against hand-computed values.

The function takes finite p-values only and returns a NumPy array in the input order; the
callers pass only the tested pathways, so there is no NaN handling to test.
"""
import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control

from reactome_local_ora import bh_adjust


class TestAgainstScipy:
    @pytest.mark.parametrize("seed", [0, 1, 2, 3])
    def test_matches_scipy_on_random_p_values(self, seed):
        rng = np.random.default_rng(seed)
        pvals = rng.uniform(0, 1, 200)
        assert np.allclose(bh_adjust(pvals), false_discovery_control(pvals, method="bh"))

    def test_matches_scipy_with_ties(self, seed=0):
        rng = np.random.default_rng(seed)
        pvals = np.round(rng.uniform(0, 1, 200), 2)
        assert np.allclose(bh_adjust(pvals), false_discovery_control(pvals, method="bh"))

    def test_matches_scipy_on_already_sorted_input(self):
        pvals = np.linspace(0.001, 0.9, 50)
        assert np.allclose(bh_adjust(pvals), false_discovery_control(pvals, method="bh"))


class TestHandComputed:
    def test_five_p_values(self):
        # ranked p * m / rank, then the running minimum from the largest rank down:
        # 0.01*5/1=0.050, 0.02*5/2=0.050, 0.03*5/3=0.050, 0.04*5/4=0.050, 0.05*5/5=0.050
        assert np.allclose(bh_adjust([0.01, 0.02, 0.03, 0.04, 0.05]), [0.05] * 5)

    def test_step_up_enforces_monotonicity(self):
        # Raw values are 0.004*3/1=0.012, 0.5*3/2=0.75, 0.6*3/3=0.6; the running minimum
        # from the top pulls the middle value down to 0.6.
        assert np.allclose(bh_adjust([0.004, 0.5, 0.6]), [0.012, 0.6, 0.6])

    def test_single_p_value_is_unchanged(self):
        assert bh_adjust([0.5])[0] == pytest.approx(0.5)

    def test_large_p_values_are_pulled_down_by_the_step_up(self):
        # Raw values are 0.9*3/1=2.7, 0.95*3/2=1.425, 0.99*3/3=0.99. The running minimum
        # from the largest rank down sets all three to 0.99, so nothing reaches the clip.
        assert np.allclose(bh_adjust([0.9, 0.95, 0.99]), [0.99, 0.99, 0.99])

    def test_result_never_exceeds_one(self):
        result = bh_adjust([0.9, 0.95, 1.0])
        assert (result <= 1.0).all()
        assert np.allclose(result, [1.0, 1.0, 1.0])


class TestStructure:
    def test_empty_input_returns_empty(self):
        assert len(bh_adjust([])) == 0

    def test_accepts_a_series_and_keeps_input_order(self):
        pvals = pd.Series([0.3, 0.01, 0.2], index=["R-HSA-1", "R-HSA-2", "R-HSA-3"])
        expected = false_discovery_control(pvals.to_numpy(), method="bh")
        assert np.allclose(bh_adjust(pvals), expected)

    def test_input_is_not_mutated(self):
        pvals = np.array([0.5, 0.01, 0.2])
        before = pvals.copy()
        bh_adjust(pvals)
        assert np.array_equal(pvals, before)

    def test_adjusted_values_are_never_below_the_raw_value(self):
        rng = np.random.default_rng(7)
        pvals = rng.uniform(0, 1, 100)
        assert (bh_adjust(pvals) >= pvals - 1e-12).all()

    def test_ordering_is_preserved(self):
        # The adjustment is monotone, so the rank order of the p-values survives it.
        rng = np.random.default_rng(3)
        pvals = rng.uniform(0, 1, 100)
        adjusted = bh_adjust(pvals)
        assert np.all(np.diff(adjusted[np.argsort(pvals)]) >= -1e-12)
