"""Receiver-side turbulence: encircled energy, fibre coupling, tilt, beam wander, site r0."""

from __future__ import annotations

import itertools
import math
from datetime import datetime, timezone

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from qeplar.atmosphere import fried_parameter
from qeplar.models import SimulationConfig, get_builtin_station
from qeplar.propagation import simulate_pass
from qeplar.turbulence import (
    _bessel_j1,
    beam_wander_downlink_m2,
    beam_wander_uplink_m2,
    encircled_energy,
    field_stop_coupling,
    fried_parameter_site,
    smf_coupling_efficiency,
    tilt_variance_rad2,
)

LAM = 810.0


class TestBessel:
    @pytest.mark.parametrize("x,ref", [(1.0, 0.4400505857), (5.0, -0.3275791376),
                                       (10.0, 0.0434727462), (100.0, -0.0771453451)])
    def test_reference_values(self, x, ref):
        assert float(_bessel_j1(np.array([x]))[0]) == pytest.approx(ref, abs=2e-6)

    def test_odd(self):
        x = np.linspace(0.1, 30, 50)
        np.testing.assert_allclose(_bessel_j1(-x), -_bessel_j1(x), atol=1e-12)


class TestEncircledEnergy:
    def test_airy_first_dark_ring(self):
        # 83.8 % of an Airy pattern lies inside the first dark ring
        theta = 1.22 * LAM * 1e-9 / 1.0
        assert encircled_energy(theta, 1.0, None, LAM) == pytest.approx(0.838, abs=0.003)

    def test_obscuration_moves_energy_out(self):
        theta = 1.22 * LAM * 1e-9 / 1.0
        assert encircled_energy(theta, 1.0, None, LAM, obscuration=0.3) < encircled_energy(
            theta, 1.0, None, LAM)

    def test_large_stop_collects_everything(self):
        assert encircled_energy(1e-3, 1.0, 0.1, LAM) > 0.98

    def test_short_exposure_beats_long_exposure(self):
        se = encircled_energy(10e-6, 1.0, 0.1, LAM, tilt_corrected=True)
        le = encircled_energy(10e-6, 1.0, 0.1, LAM, tilt_corrected=False)
        assert se > le

    def test_jitter_reduces_coupling(self):
        assert encircled_energy(10e-6, 1.0, 0.1, LAM, residual_jitter_rad=3e-6) < encircled_energy(
            10e-6, 1.0, 0.1, LAM)

    @settings(max_examples=25, deadline=None)
    @given(st.floats(1e-6, 2e-4), st.floats(0.03, 0.5))
    def test_bounded_and_monotone_in_radius(self, r, r0):
        a = encircled_energy(r, 1.0, r0, LAM)
        b = encircled_energy(1.5 * r, 1.0, r0, LAM)
        assert 0.0 <= a <= b + 1e-9 <= 1.0 + 1e-9


class TestFieldStopCoupling:
    def test_docstring_numbers(self):
        z = field_stop_coupling(20.0, 1.0, fried_parameter_site(90.0, LAM, 0.0), LAM)
        lo = field_stop_coupling(20.0, 1.0, fried_parameter_site(20.0, LAM, 0.0), LAM)
        assert z == pytest.approx(0.92, abs=0.01)
        assert lo == pytest.approx(0.75, abs=0.01)

    def test_worse_at_low_elevation(self):
        vals = [field_stop_coupling(20.0, 1.0, fried_parameter_site(e, LAM, 0.0), LAM)
                for e in (90, 60, 40, 20, 10)]
        assert all(a > b for a, b in itertools.pairwise(vals))

    def test_wide_field_stop_is_lossless(self):
        assert field_stop_coupling(200.0, 1.0, fried_parameter_site(20.0, LAM, 0.0), LAM) > 0.97


class TestSMF:
    def test_no_turbulence_optimum(self):
        assert smf_coupling_efficiency(1.0, None) == pytest.approx(0.8145, abs=5e-4)

    @pytest.mark.parametrize("d_over_r0,ref", [(1.0, 0.42), (2.0, 0.166), (5.0, 0.0317)])
    def test_dikmelik_davidson_curve(self, d_over_r0, ref):
        assert smf_coupling_efficiency(d_over_r0 * 0.1, 0.1) == pytest.approx(ref, rel=0.03)

    def test_scale_invariant(self):
        assert smf_coupling_efficiency(1.0, 0.2) == pytest.approx(smf_coupling_efficiency(0.5, 0.1))

    def test_zero_r0(self):
        assert smf_coupling_efficiency(1.0, 0.0) == 0.0


class TestSiteFriedParameter:
    @pytest.mark.parametrize("el", [90.0, 45.0, 20.0])
    def test_sea_level_equals_atmosphere_module(self, el):
        assert fried_parameter_site(el, LAM, 0.0) == pytest.approx(fried_parameter(el, LAM), rel=1e-3)

    def test_high_site_has_larger_r0(self):
        assert fried_parameter_site(45.0, LAM, 3153.0) > 1.1 * fried_parameter_site(45.0, LAM, 0.0)

    def test_scaling_with_elevation_and_wavelength(self):
        r_z = fried_parameter_site(90.0, LAM, 0.0)
        r30 = fried_parameter_site(30.0, LAM, 0.0)
        assert r30 / r_z == pytest.approx(math.sin(math.radians(30)) ** 0.6, rel=1e-6)
        assert fried_parameter_site(90.0, 1550.0, 0.0) / r_z == pytest.approx((1550 / LAM) ** 1.2,
                                                                             rel=1e-6)

    def test_stronger_ground_layer_reduces_r0(self):
        assert fried_parameter_site(60, LAM, 0.0, cn2_ground=1e-13) < fried_parameter_site(60, LAM, 0.0)


class TestTiltAndWander:
    def test_tilt_value(self):
        sigma = math.sqrt(tilt_variance_rad2(1.0, 0.1, LAM))
        assert sigma == pytest.approx(2.28e-6, rel=0.02)

    def test_tilt_scaling(self):
        # σ² ∝ D^{-1/3} r0^{-5/3}
        assert tilt_variance_rad2(1.0, 0.05, LAM) / tilt_variance_rad2(1.0, 0.1, LAM) == pytest.approx(
            2 ** (5 / 3), rel=1e-6)

    def test_downlink_wander_negligible_vs_uplink(self):
        up = math.sqrt(beam_wander_uplink_m2(45.0, 500.0, 0.15, LAM))
        down = math.sqrt(beam_wander_downlink_m2(45.0, 5.0))
        assert up > 1.0
        assert down < 0.05
        assert down < 0.01 * up

    def test_uplink_wander_grows_towards_horizon(self):
        assert beam_wander_uplink_m2(20.0, 500.0, 0.15) > beam_wander_uplink_m2(80.0, 500.0, 0.15)


class TestSimulatePassCoupling:
    """Real Micius pass over Xinglong (19 Dec 2016), always above the horizon."""

    START = datetime(2016, 12, 19, 16, 48, tzinfo=timezone.utc)

    def _run(self, **kw):
        from qeplar.presets import micius_2016_tle

        return simulate_pass(micius_2016_tle(), get_builtin_station("xinglong"),
                             start_time_utc=self.START, duration_s=480, step_s=30,
                             min_elevation_deg=10.0, **kw)

    def test_default_is_unchanged(self):
        base = self._run()
        assert base
        assert all(r.coupling_efficiency == 1.0 for r in base)

    def test_field_stop_reduces_eta_by_coupling(self):
        base = self._run()
        fs = self._run(receiver_coupling="field_stop", field_of_view_urad=20.0)
        assert len(base) == len(fs) > 5
        for b, f in zip(base, fs):
            assert 0.5 < f.coupling_efficiency < 1.0
            assert f.transmittance_eta == pytest.approx(b.transmittance_eta * f.coupling_efficiency,
                                                        rel=1e-9)

    def test_coupling_tracks_elevation(self):
        fs = self._run(receiver_coupling="field_stop", field_of_view_urad=20.0)
        hi = max(fs, key=lambda r: r.elevation_deg)
        lo = min(fs, key=lambda r: r.elevation_deg)
        assert hi.coupling_efficiency > lo.coupling_efficiency

    def test_tracking_jitter_lowers_coupling(self):
        a = self._run(receiver_coupling="field_stop", field_of_view_urad=20.0)
        b = self._run(receiver_coupling="field_stop", field_of_view_urad=20.0,
                      rx_tracking_jitter_urad=3.0)
        assert all(y.coupling_efficiency < x.coupling_efficiency for x, y in zip(a, b))

    def test_smf_much_lower_than_field_stop(self):
        fs = self._run(receiver_coupling="field_stop", field_of_view_urad=20.0)
        smf = self._run(receiver_coupling="smf")
        assert max(r.coupling_efficiency for r in smf) < 0.1 < min(r.coupling_efficiency for r in fs)

    def test_bad_mode(self):
        with pytest.raises(ValueError, match="receiver_coupling"):
            self._run(receiver_coupling="pinhole")

    def test_config_fields(self, iss_tle, matera_station):
        cfg = SimulationConfig(station=matera_station, tle_line1=iss_tle[0], tle_line2=iss_tle[1],
                               receiver_coupling="field_stop", rx_tracking_jitter_urad=2.0)
        assert cfg.receiver_coupling == "field_stop"
        assert cfg.rx_tracking_jitter_urad == 2.0
        with pytest.raises(ValueError):
            SimulationConfig(station=matera_station, tle_line1=iss_tle[0], tle_line2=iss_tle[1],
                             receiver_coupling="bogus")
