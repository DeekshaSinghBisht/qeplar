"""Reproduce every figure and number in the OrbitQ software paper.

    pip install -e ".[all]"
    python paper/make_figures.py

Writes PDF figures and ``numbers.json`` next to this script.
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from orbitq import (
    WeatherProfile,
    get_builtin_station,
    pass_average_skr,
    simulate_pass,
)
from orbitq.atmosphere import (
    beer_lambert_transmittance,
    fried_parameter,
    geometric_transmittance,
    scintillation_index,
)
from orbitq.channel import bb84_secret_key_rate, bb84_secret_key_rate_fading
from orbitq.exporters import (
    build_qiskit_noise_model,
    qiskit_noise_model_dict,
    stim_schedule_text,
)

OUT = Path(__file__).parent
L1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
L2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"
START = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
STATION = get_builtin_station("matera")

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 6.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.2,
    "figure.dpi": 150, "savefig.bbox": "tight", "font.family": "serif",
})
numbers: dict[str, object] = {}


def run(weather: WeatherProfile, **kw):
    return simulate_pass((L1, L2), STATION, duration_s=600, step_s=5, start_time_utc=START,
                         min_elevation_deg=10.0, weather=weather, **kw)


# ---------------------------------------------------------------- Figure 1
night = run(WeatherProfile.CLEAR_NIGHT)
auto = run(WeatherProfile.AUTO)
hazy = run(WeatherProfile.HAZY)
t = np.array([(r.time_utc - night[0].time_utc).total_seconds() for r in night])

fig, ax = plt.subplots(3, 1, figsize=(3.4, 4.6), sharex=True)
ax[0].plot(t, [r.elevation_deg for r in night], "k", label="satellite elevation")
ax[0].plot(t, [r.sun_elevation_deg for r in night], "C1--", label="sun elevation")
ax[0].set_ylabel("elevation (°)")
ax[0].legend(loc="upper right", frameon=False)

loss_tot = [-10 * math.log10(r.transmittance_eta) for r in night]
loss_geo = [-10 * math.log10(r.geometric_transmittance) for r in night]
loss_atm = [-10 * math.log10(r.atmospheric_transmittance) for r in night]
ax[1].plot(t, loss_tot, "k", label="total (incl. 3 dB system)")
ax[1].plot(t, loss_geo, "C0", label="geometric")
ax[1].plot(t, loss_atm, "C2", label="atmospheric")
ax[1].set_ylabel("link loss (dB)")
ax[1].legend(loc="center", bbox_to_anchor=(0.5, 0.42), frameon=False, ncol=3, fontsize=5.5,
             handlelength=1.2, columnspacing=0.8)

for res, lab, sty in [(night, "clear night (what-if)", "k"), (hazy, "hazy night", "C2")]:
    skr = [bb84_secret_key_rate(r.transmittance_eta, background_rate_hz=r.background_rate_hz) for r in res]
    ax[2].semilogy(t, np.maximum(skr, 1e-1), sty, label=lab)
ax[2].set_ylim(1, 2e6)
ax[2].text(0.5, 0.06, "true sun (auto, sun at +3°): SKR = 0 throughout", transform=ax[2].transAxes,
           ha="center", fontsize=6, color="C3")
ax[2].set_ylabel("BB84 SKR (bit/s)")
ax[2].set_xlabel("time since 10° rise (s)")
ax[2].legend(loc="center", bbox_to_anchor=(0.5, 0.4), frameon=False, fontsize=6)
fig.align_ylabels()
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_pass.{ext}")
plt.close(fig)

peak = max(night, key=lambda r: r.elevation_deg)
low = night[0]
numbers["pass"] = {
    "peak_elev": peak.elevation_deg, "peak_range_km": peak.slant_range_km,
    "peak_loss_db": -10 * math.log10(peak.transmittance_eta),
    "low_elev": low.elevation_deg, "low_range_km": low.slant_range_km,
    "low_loss_db": -10 * math.log10(low.transmittance_eta),
    "sun_min": min(r.sun_elevation_deg for r in night), "sun_max": max(r.sun_elevation_deg for r in night),
    "bits_night": pass_average_skr(night)["total_key_bits"],
    "bits_night_fading": pass_average_skr(night, fading=True)["total_key_bits"],
    "bits_hazy": pass_average_skr(hazy)["total_key_bits"],
    "bits_auto": pass_average_skr(auto)["total_key_bits"],
    "bg_night": night[0].background_rate_hz, "bg_auto_peak": max(r.background_rate_hz for r in auto),
}

# ---------------------------------------------------------------- Figure 2
el = np.linspace(5, 90, 200)
re, h = 6371.0, 500.0  # 500 km circular orbit
rng = -re * np.sin(np.radians(el)) + np.sqrt((re * np.sin(np.radians(el))) ** 2 + h**2 + 2 * re * h)
fig, ax = plt.subplots(1, 2, figsize=(3.4, 1.7))
ax[0].plot(el, [scintillation_index(r_, e) for r_, e in zip(rng, el)], "k", label=r"$\sigma_I^2$ 810 nm")
ax[0].plot(el, [scintillation_index(r_, e, 1550.0) for r_, e in zip(rng, el)], "k:", label=r"$\sigma_I^2$ 1550 nm")
ax[0].set_xlabel("elevation (°)")
ax[0].set_ylabel(r"scintillation index $\sigma_I^2$")
ax0b = ax[0].twinx()
ax0b.plot(el, 100 * np.array([fried_parameter(e) for e in el]), "C0--", label=r"$r_0$ 810 nm")
ax0b.set_ylabel(r"$r_0$ (cm)", color="C0")
ax0b.tick_params(axis="y", colors="C0")
ax[0].legend(loc="upper right", frameon=False, fontsize=5.5)

etas = np.logspace(-6, -1, 120)
for s2, sty in [(0.0, "k"), (0.4, "C0--"), (1.1, "C3:")]:
    ax[1].loglog(etas, [max(bb84_secret_key_rate_fading(e, s2), 1e-2) for e in etas], sty,
                 label=rf"$\sigma_I^2={s2}$")
ax[1].set_ylim(1, 3e6)
ax[1].set_xlabel(r"mean transmittance $\bar\eta$")
ax[1].set_ylabel("SKR (bit/s)")
ax[1].legend(loc="upper left", frameon=False, fontsize=5.5)
fig.tight_layout(w_pad=0.6)
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_turbulence.{ext}")
plt.close(fig)

# threshold transmittance with/without fading (for text)
def eta_threshold(s2: float, min_rate: float = 1.0) -> float:
    """Smallest mean transmittance giving at least ``min_rate`` bit/s."""
    for e in np.logspace(-7, -2, 4000):
        if bb84_secret_key_rate_fading(e, s2) >= min_rate:
            return float(e)
    return float("nan")


numbers["turbulence"] = {
    "sigma_zenith_810": scintillation_index(500.0, 90.0),
    "sigma_30_810": scintillation_index(1000.0, 30.0),
    "sigma_10_810": scintillation_index(1500.0, 10.0),
    "r0_zenith_810_cm": 100 * fried_parameter(90.0),
    "r0_zenith_500_cm": 100 * fried_parameter(90.0, 500.0),
    "eta_thr_0": eta_threshold(0.0), "eta_thr_0.4": eta_threshold(0.4),
    "eta_thr_1.1": eta_threshold(1.1),
    "atm_zenith_clear": beer_lambert_transmittance(500.0, 90.0),
    "geo_500km": geometric_transmittance(500.0),
}

# ---------------------------------------------------------------- Figure 3 (live Stim + Aer)
import stim
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

shots = 4000
sub = night[::6]
ts = np.array([(r.time_utc - night[0].time_utc).total_seconds() for r in sub])
p = np.array([r.depolarizing_prob for r in sub])

# Stim: per-step single-qubit memory under the exported schedule
stim_err = []
for r in sub:
    circ = stim.Circuit("R 0\nTICK\n") + stim.Circuit(stim_schedule_text([r])) + stim.Circuit("M 0")
    stim_err.append(circ.compile_sampler(seed=11).sample(shots * 25).mean())
stim_err = np.array(stim_err)

# Aer: Bell pair under the exported NoiseModel
qc = QuantumCircuit(2)
qc.h(0)
qc.cx(0, 1)
qc.measure_all()
aer_err = []
for r in sub:
    sim = AerSimulator(noise_model=build_qiskit_noise_model(qiskit_noise_model_dict([r])))
    counts = sim.run(transpile(qc, sim), shots=shots * 25, seed_simulator=5).result().get_counts()
    aer_err.append(1 - (counts.get("00", 0) + counts.get("11", 0)) / (shots * 25))
aer_err = np.array(aer_err)
aer_expected = 1 - ((1 - p / 2) ** 2 + (p / 2) ** 2)

# Whole-pass Stim replay: stored qubit flip probability
full = stim.Circuit("R 0\nTICK\n") + stim.Circuit(stim_schedule_text(night)) + stim.Circuit("M 0")
full_flip = float(full.compile_sampler(seed=3).sample(200000).mean())
full_expected = float((1 - np.prod([1 - r.depolarizing_prob for r in night])) / 2)

fig, ax = plt.subplots(figsize=(3.4, 1.8))
ax.semilogy(ts, p / 2, "k", label=r"analytic $p_{err}/2$")
ax.semilogy(ts, stim_err, "o", ms=3, mfc="none", color="C0", label="Stim DEPOLARIZE1 (sampled)")
ax.semilogy(ts, aer_expected, "C3--", lw=0.9, label=r"analytic Bell error $p-p^2/2$")
ax.semilogy(ts, aer_err, "s", ms=2.5, color="C3", label="Qiskit Aer NoiseModel (sampled)")
ax.set_xlabel("time since 10° rise (s)")
ax.set_ylabel("error probability")
ax.legend(frameon=False, fontsize=5.5, loc="upper center", ncol=2)
ax.set_ylim(1e-4, 0.1)
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_validation.{ext}")
plt.close(fig)

def max_z(obs: np.ndarray, exp: np.ndarray, n: int) -> float:
    """Largest deviation in units of the binomial standard error."""
    return float(np.max(np.abs(obs - exp) / np.sqrt(exp * (1 - exp) / n)))


numbers["validation"] = {
    "stim_max_z": max_z(stim_err, p / 2, shots * 25),
    "aer_max_z": max_z(aer_err, aer_expected, shots * 25),
    "n_points": len(sub),
    "full_flip_sampled": full_flip, "full_flip_expected": full_expected, "shots_per_point": shots * 25,
}

# ---------------------------------------------------------------- Skyfield / DE421 cross-validation
try:
    from sgp4.api import Satrec
    from skyfield.api import EarthSatellite, load, wgs84

    from orbitq.propagation import compute_pass_geometry
    from orbitq.solar import sun_elevation_deg

    tsc = load.timescale(builtin=True)
    sk = EarthSatellite(L1, L2, "ISS", tsc)
    sat = Satrec.twoline2rv(L1, L2)
    topo = wgs84.latlon(STATION.latitude_deg, STATION.longitude_deg, elevation_m=STATION.altitude_m)
    d = {"elev": 0.0, "az": 0.0, "range_m": 0.0, "rr_mm_s": 0.0}
    for k in range(0, 720, 5):
        tt = START + timedelta(seconds=k)
        g = compute_pass_geometry(sat, STATION, tt)
        diff = (sk - topo).at(tsc.from_datetime(tt))
        alt, az, dist = diff.altaz()
        rr = diff.frame_latlon_and_rates(topo)[-1]
        d["elev"] = max(d["elev"], abs(g["elevation_deg"] - alt.degrees))
        daz = abs(g["azimuth_deg"] - az.degrees)
        d["az"] = max(d["az"], min(daz, 360 - daz))
        d["range_m"] = max(d["range_m"], 1000 * abs(g["slant_range_km"] - dist.km))
        d["rr_mm_s"] = max(d["rr_mm_s"], 1e6 * abs(g["range_rate_km_s"] - rr.km_per_s))
    try:
        eph = load(str(OUT / "de421.bsp"))
        obs = eph["earth"] + topo
        ds = 0.0
        for k in range(24 * 12):
            tt = datetime(2024, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * k)
            a = obs.at(tsc.from_datetime(tt)).observe(eph["sun"]).apparent().altaz()[0].degrees
            if a > 0:  # refraction-free comparison only meaningful above horizon
                ds = max(ds, abs(a - sun_elevation_deg(tt, STATION.latitude_deg, STATION.longitude_deg)))
        d["sun_deg"] = ds
    except Exception as exc:  # noqa: BLE001  (needs network)
        d["sun_deg"] = f"unavailable: {exc}"
    numbers["skyfield"] = d
except ImportError:
    numbers["skyfield"] = "skyfield not installed"

# ---------------------------------------------------------------- station table (true sun vs dark)
day0 = datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc)
rows = []
for name in ["canberra", "bhubaneswar", "matera", "graz", "tsinghua"]:
    sta = get_builtin_station(name)
    kw = {"duration_s": 86400, "step_s": 20, "start_time_utc": day0, "min_elevation_deg": 10.0}
    real = simulate_pass((L1, L2), sta, weather=WeatherProfile.AUTO, **kw)
    dark = simulate_pass((L1, L2), sta, weather=WeatherProfile.CLEAR_NIGHT, **kw)
    rows.append({
        "station": sta.name, "visible_min": len(real) * 20 / 60,
        "dark_min": sum(1 for r in real if r.sun_elevation_deg < -12) * 20 / 60,
        "bits_real": pass_average_skr(real)["total_key_bits"],
        "bits_dark": pass_average_skr(dark)["total_key_bits"],
    })
numbers["stations"] = rows


# ----------------------------------------------------------------- v0.2: protocols, passes, QEC
from orbitq import (
    bbm92_key_rate,
    bbm92_parameters,
    decoy_bb84_key_rate,
    find_passes,
    inject_stim_schedule,
    pass_protocol_stats,
)


def _gys_rate(L_km: float) -> float:
    eta = 0.045 * 10 ** (-0.21 * L_km / 10)
    return decoy_bb84_key_rate(eta, 1.0, 1.7e-6, mu=0.48, nu=0.05, intrinsic_error=0.033,
                               reconciliation_efficiency=1.22, gate_window_s=1.0)


lo, hi = 100.0, 200.0
for _ in range(60):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if _gys_rate(mid) > 0 else (lo, mid)

_kw = {"duration_s": 600, "step_s": 10, "start_time_utc": START, "min_elevation_deg": 10.0,
       "weather": WeatherProfile.CLEAR_NIGHT}
_a = simulate_pass(tle_lines=(L1, L2), station=STATION, **_kw)
_b = simulate_pass(tle_lines=(L1, L2), station=get_builtin_station("graz"), **_kw)
_eta67 = 10 ** (-3.35)
_bbm = pass_protocol_stats(_a, "bbm92", 5.9e6, results_b=_b, intrinsic_error=0.01)
protocols = {
    "gys_max_distance_km": lo,
    "bb84_key_bits": pass_protocol_stats(_a, "bb84")["total_key_bits"],
    "decoy_key_bits": pass_protocol_stats(_a, "decoy", intrinsic_error=0.01)["total_key_bits"],
    "bbm92_matera_graz_key_bits": _bbm["total_key_bits"],
    "bbm92_common_steps": _bbm["n_steps"],
    "micius67_coincidence_hz": bbm92_parameters(_eta67, _eta67, 5.9e6, 500, 500, intrinsic_error=0.03)["coincidence_hz"],
    "micius67_qber": bbm92_parameters(_eta67, _eta67, 5.9e6, 500, 500, intrinsic_error=0.03)["qber"],
    "micius67_key_bps": bbm92_key_rate(_eta67, _eta67, 5.9e6, 500, 500, intrinsic_error=0.03),
}
try:
    import pymatching
    import stim

    qec = {}
    for d in (3, 5, 7):
        mem = stim.Circuit.generated("repetition_code:memory", distance=d, rounds=len(_a))
        noisy = inject_stim_schedule(mem, _a, qubits=list(range(0, 2 * d - 1, 2)),
                                     ticks_per_step=3, once_per_step=True)
        m = pymatching.Matching.from_detector_error_model(noisy.detector_error_model(decompose_errors=True))
        dets, obs = noisy.compile_detector_sampler(seed=7).sample(100_000, separate_observables=True)
        qec[f"d{d}"] = float((m.decode_batch(dets)[:, 0] != obs[:, 0]).mean())
    protocols["repetition_logical_error"] = qec
except ImportError:
    protocols["repetition_logical_error"] = "stim/pymatching not installed"
_can = find_passes((L1, L2), get_builtin_station("canberra"), datetime(2024, 1, 1, tzinfo=timezone.utc),
                   duration_s=3 * 86400)
protocols["canberra_3day_passes"] = len(_can)
protocols["canberra_3day_dark_passes"] = sum(p.is_dark for p in _can)
numbers["protocols"] = protocols


# ---------------------------------------------------------------- v0.3: Micius, finite key, aperture averaging
from orbitq import aperture_averaging_factor, pass_finite_key
from orbitq.presets import (
    MICIUS_2016_FITTED_EXTINCTION,
    MICIUS_2016_MEASURED,
    micius_2016_comparison,
)

numbers["micius"] = {
    "measured": MICIUS_2016_MEASURED,
    "nofit": micius_2016_comparison(None),
    "fit": micius_2016_comparison(MICIUS_2016_FITTED_EXTINCTION),
    "alpha_fit": MICIUS_2016_FITTED_EXTINCTION,
}
numbers["aperture"] = {
    f"A_{d}m_{el}deg": aperture_averaging_factor(d, el) for d in (0.1, 1.0) for el in (90, 45, 20, 10)
}
fk_night = pass_finite_key(night, pulse_rate_hz=1e8, mu=(0.5, 0.1, 0.0), intrinsic_error=0.01,
                           gate_window_s=1e-9)
numbers["finite_key_matera_night"] = {"bits": fk_night.key_length_bits, "qber": fk_night.qber_x,
                                      "phase_error": fk_night.phase_error_x}

# ---------------------------------------------------------------- v0.4: real orbits, SOTA, campaign
from sgp4.api import Satrec

from orbitq import clock_doppler, get_builtin_station
from orbitq.presets import (
    campaign_summary,
    historical_tle,
    micius_campaign_comparison,
    micius_measured_key_check,
    sota_2016_comparison,
)

numbers["micius_measured_key_check"] = micius_measured_key_check()
numbers["sota"] = sota_2016_comparison()
campaign = micius_campaign_comparison()
numbers["micius_campaign"] = {"summary": campaign_summary(campaign), "rows": campaign}

# ---------------------------------------------------------------- v0.5: Micius entanglement, turbulence coupling
from orbitq.presets import (
    YIN_2020_SINGLE_LINK,
    micius_campaign_turbulence_sensitivity,
    yin2017_coincidence_check,
    yin2020_single_link_comparison,
    yin2020_two_link_check,
)

yin_single = yin2020_single_link_comparison()
numbers["yin2020_single_link"] = yin_single
numbers["yin2020_single_link_xinglong_alpha"] = yin2020_single_link_comparison(
    extinction_per_km=0.1385)["current"]
numbers["yin2020_two_link"] = yin2020_two_link_check()
numbers["yin2017_coincidence"] = yin2017_coincidence_check()
numbers["campaign_turbulence_sensitivity"] = micius_campaign_turbulence_sensitivity()

fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.3))
_sat = Satrec.twoline2rv(*historical_tle("socrates_2016-08-05"))
_st = get_builtin_station("koganei")
_t0 = datetime(2016, 8, 5, 13, 55, tzinfo=timezone.utc)
_ts = [_t0 + timedelta(seconds=k) for k in range(0, 540, 5)]
_mins = [(t - datetime(2016, 8, 5, 13, 59, 41, 200000, tzinfo=timezone.utc)).total_seconds() / 60 for t in _ts]
a.plot(_mins, [clock_doppler(_sat, _st, t, 10e6)[0] for t in _ts], label="OrbitQ (Space-Track TLE)")
a.plot([-41.2 / 60], [96.5], "o", color="C3", label="measured [Takenaka 2017]")
a.axhline(0, color="k", lw=0.4)
a.set_xlabel("time from published TCA (min)")
a.set_ylabel("10 MHz clock shift (Hz)")
a.legend(fontsize=6.5, loc="lower left")
a.set_title("(a) SOTA, 5 Aug 2016", fontsize=8)
_m = [r for r in campaign if r["matched"]]
_x = [r["peak_sifted_kbps"] for r in _m]
_y = [r["model_peak_sifted_kbps"] for r in _m]
b.loglog(_x, _y, "o", ms=3.5)
for r in _m:
    if r["date"].startswith("19/12"):
        b.loglog(r["peak_sifted_kbps"], r["model_peak_sifted_kbps"], "s", mfc="none", color="C3", ms=7,
                 label="calibration night")
_l = np.array([1.0, 40.0])
b.plot(_l, _l, "k-", lw=0.6)
b.plot(_l, 2 * _l, "k:", lw=0.6)
b.plot(_l, _l / 2, "k:", lw=0.6)
b.set_xlabel("measured peak sifted rate (kb/s)")
b.set_ylabel("OrbitQ (kb/s)")
b.legend(fontsize=6.5, loc="upper left")
b.set_title(f"(b) Micius QKD, {len(_m)}/23 orbits", fontsize=8)
_xs = np.array(YIN_2020_SINGLE_LINK["range_km"])
for ep, col, lab in (("previous", "C0", "2016"), ("current", "C2", "2018")):
    c.errorbar(_xs, YIN_2020_SINGLE_LINK[f"{ep}_db"], fmt="o", ms=3.5, color=col,
               label=f"measured {lab}")
    c.plot(_xs, yin_single[ep]["model_db"], "-", color=col, lw=1.0,
           label=f"OrbitQ +{yin_single[ep]['offset_db']:.1f} dB")
c.set_xlabel("Micius–Delingha range (km)")
c.set_ylabel("single-link attenuation (dB)")
c.legend(fontsize=6.0, loc="upper left")
c.set_title("(c) Micius entanglement", fontsize=8)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_realorbit.{ext}")
plt.close(fig)

# ---------------------------------------------------------------- v0.8 checks
import orbitq as _oq
from orbitq.links import micius_uplink_check
from orbitq.presets import aeronet_sky_comparison, yin_chsh_check

_bell = yin_chsh_check()
numbers["v08_chsh"] = {ep: {"measured": v["measured_chsh"], "predicted": v["predicted_chsh"],
                            "sigma": v["deviation_sigma"]} for ep, v in _bell["consistency"].items()}
numbers["v08_chsh_forward_2017"] = [v["chsh_forward"] for v in _bell["forward_2017"].values()]
_up = micius_uplink_check()
numbers["v08_uplink_db"] = {f"{r['range_km']:.0f}km": {"measured": r["measured_db"], "model": r["model_db"],
                                                       "no_turbulence": r["model_no_turbulence_db"]}
                            for r in _up["rows"]}
numbers["v08_uplink_rms_db"] = _up["rms_db"]
numbers["v08_aeronet_vegetation"] = {
    f"{wl:.0f}": {"median_ratio": v["median_ratio"], "rms_dex": v["rms_dex"], "within_x2": v["within_factor_2"]}
    for wl, v in aeronet_sky_comparison("vegetation")["by_wavelength"].items()}
_tle_iss = (L1, L2)
_t0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
_cv = _oq.simulate_pass_arrays(_tle_iss, _oq.get_builtin_station("matera"), duration_s=600, step_s=5,
                               start_time_utc=_t0, min_elevation_deg=10, weather="auto", wavelength_nm=1550,
                               spectral_extinction=True, receiver_coupling="smf")
numbers["v08_cv_1550_daylight_bits"] = _oq.cv_pass_key(_cv)["total_key_bits"]
_ep = datetime(2025, 7, 1, 12, tzinfo=timezone.utc)
_sats = _oq.walker_from_spec("6/3/1@500", _ep)
_sts = [_oq.get_builtin_station(n) for n in ("matera", "graz", "xinglong", "bhubaneswar")]
_plans = {cm: _oq.plan_campaign(_sats, _sts, _ep, days=3, cloud_model=cm) for cm in ("none", "expected")}
numbers["v08_campaign_july"] = {cm: {"total_bits": p.total_key_bits, "by_station": p.key_by_station}
                                for cm, p in _plans.items()}
numbers["v08_relay_graz_xinglong_bits"] = _plans["expected"].relay_key("Graz", "Xinglong")["total_bits"]
_u = _oq.monte_carlo_key(_tle_iss, _oq.get_builtin_station("matera"), n_samples=200, rng=1, duration_s=600,
                         step_s=5, start_time_utc=_t0, min_elevation_deg=10)
numbers["v08_mc_matera"] = {"nominal": _u.nominal_bits, "median": _u.median_bits,
                            "p05": _u.interval_bits[0], "p95": _u.interval_bits[1]}

(OUT / "numbers.json").write_text(json.dumps(numbers, indent=2, default=float))
print(json.dumps(numbers, indent=2, default=float))
