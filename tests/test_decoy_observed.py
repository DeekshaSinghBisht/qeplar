"""Decoy-state estimators fed with observed (experimental) statistics."""

import math

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from qeplar import (
    decoy_bb84_parameters,
    decoy_bounds_from_observed,
    decoy_key_rate_from_observed,
)


def _model_observables(eta, y0, mu, nu, ed):
    q = {k: y0 + 1 - math.exp(-eta * k) for k in (mu, nu)}
    e = {k: (0.5 * y0 + ed * (1 - math.exp(-eta * k))) / q[k] for k in (mu, nu)}
    return q[mu], q[nu], e[mu], e[nu]


class TestBounds:
    def test_matches_model_based_function(self):
        eta, y0, ed = 1e-3, 1e-6, 0.01
        qm, qn, em, en = _model_observables(eta, y0, 0.6, 0.1, ed)
        obs = decoy_bounds_from_observed(qm, qn, em, en, y0, 0.6, 0.1)
        ref = decoy_bb84_parameters(eta, y0, 0.6, 0.1, ed)
        assert obs["Y1_L"] == pytest.approx(ref["Y1_L"], rel=1e-9)
        assert obs["e1_U"] == pytest.approx(ref["e1_U"], rel=1e-9)

    @settings(max_examples=60, deadline=None)
    @given(st.floats(1e-5, 1e-1), st.floats(0.0, 1e-5), st.floats(0.0, 0.05))
    def test_lower_bound_is_sound(self, eta, y0, ed):
        # The true single-photon yield is Y1 = y0 + eta - y0*eta (approximately y0 + eta).
        mu, nu = 0.6, 0.1
        qm, qn, em, en = _model_observables(eta, y0, mu, nu, ed)
        b = decoy_bounds_from_observed(qm, qn, em, en, y0, mu, nu)
        assert b["Y1_L"] <= y0 + eta + 1e-12
        assert 0.0 <= b["e1_U"] <= 0.5

    def test_micius_extended_data_table4(self):
        # Liao et al. 2017, ED Table 4: S_mu=1.22e-4, S_nu=1.52e-5, E=1.1%/1.8%, Y0=5.89e-7
        b = decoy_bounds_from_observed(1.22e-4, 1.52e-5, 0.011, 0.018, 5.89e-7)
        assert b["Y1_L"] == pytest.approx(1.369e-4, rel=0.01)
        assert b["e1_U"] < 0.01
        assert b["Q1_L"] == pytest.approx(b["Y1_L"] * 0.8 * math.exp(-0.8))

    def test_invalid_intensities(self):
        with pytest.raises(ValueError):
            decoy_bounds_from_observed(1e-3, 1e-4, 0.01, 0.01, 1e-6, mu=0.1, nu=0.5)

    def test_background_only(self):
        # Without signal the true single-photon yield equals Y0, and its error rate is 50 %.
        b = decoy_bounds_from_observed(1e-6, 1e-6, 0.5, 0.5, 1e-6)
        assert b["Y1_L"] <= 1e-6
        assert b["e1_U"] == pytest.approx(0.5, abs=0.05)
        assert decoy_key_rate_from_observed(1e-6, 1e-6, 0.5, 0.5, 1e-6) == 0.0

    def test_negative_bound_clipped(self):
        b = decoy_bounds_from_observed(1e-3, 1e-8, 0.01, 0.01, 1e-6)
        assert b["Y1_L"] == 0.0 and b["e1_U"] == 0.5


class TestKeyRate:
    def test_micius_rate(self):
        r = decoy_key_rate_from_observed(1.22e-4, 1.52e-5, 0.011, 0.018, 5.89e-7)
        assert r == pytest.approx(3.65e-5, rel=0.01)

    def test_sifting_scales(self):
        args = (1.22e-4, 1.52e-5, 0.011, 0.018, 5.89e-7)
        assert decoy_key_rate_from_observed(*args, sifting=0.5) == pytest.approx(
            0.5 * decoy_key_rate_from_observed(*args))

    def test_ec_inefficiency_monotone(self):
        args = (1.22e-4, 1.52e-5, 0.011, 0.018, 5.89e-7)
        rates = [decoy_key_rate_from_observed(*args, f_ec=f) for f in (1.0, 1.1, 1.2, 1.5)]
        assert rates == sorted(rates, reverse=True)

    def test_high_qber_gives_zero(self):
        assert decoy_key_rate_from_observed(1e-4, 1.5e-5, 0.15, 0.2, 1e-6) == 0.0
