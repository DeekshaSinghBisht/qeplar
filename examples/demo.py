"""Qeplar end-to-end demo.

TLE -> pass prediction -> pass CSV -> Qiskit JSON + Stim schedule -> key rates
(ideal BB84, decoy-state BB84, BBM92 dual downlink) -> Stim QEC memory with
the pass noise injected.

Usage (from the ``examples/`` directory):
    python demo.py
"""

from datetime import datetime, timezone

from qeplar import (
    WeatherProfile,
    export_qiskit_noise_model,
    export_stim_schedule,
    find_passes,
    get_builtin_station,
    inject_stim_schedule,
    pass_finite_key,
    pass_protocol_stats,
    simulate_pass,
    write_pass_csv,
)

ISS = (
    "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
    "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10",
)
matera = get_builtin_station("matera")
graz = get_builtin_station("graz")

# 1. Pass prediction: when is the ISS above 10° over Matera, and is it dark?
day = find_passes(ISS, matera, datetime(2024, 1, 1, tzinfo=timezone.utc), duration_s=86400)
print(f"Matera, 2024-01-01: {len(day)} passes, {sum(p.is_dark for p in day)} dark")
best = max(day, key=lambda p: p.max_elevation_deg)
print(f"Highest pass: TCA {best.tca_utc:%H:%M:%S} UTC, {best.max_elevation_deg:.1f}°, "
      f"sun {best.sun_elevation_max_deg:+.1f}° ({best.illumination})")

# 2. Simulate the overhead pass. Clear_night is a what-if: the real sky is
#    still twilit (use WeatherProfile.AUTO for the real sun).
start = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
kw = {"duration_s": 600, "step_s": 10, "start_time_utc": start, "min_elevation_deg": 10.0,
      "weather": WeatherProfile.CLEAR_NIGHT}
results = simulate_pass(tle_lines=ISS, station=matera, **kw)
results_graz = simulate_pass(tle_lines=ISS, station=graz, **kw)

write_pass_csv(results, "pass_data.csv")
export_qiskit_noise_model(results, path="noise_model.json")
export_stim_schedule(results, path="schedule.stim")
print(f"Simulated {len(results)} steps -> pass_data.csv, noise_model.json, schedule.stim")

# 3. Key rates for three protocols over the same pass
for name, stats in [
    ("BB84, ideal single photons", pass_protocol_stats(results, "bb84")),
    ("Decoy BB84 (mu=0.5, nu=0.1)", pass_protocol_stats(results, "decoy", intrinsic_error=0.01)),
    ("BBM92 Matera+Graz", pass_protocol_stats(results, "bbm92", 5.9e6, results_b=results_graz,
                                              intrinsic_error=0.01)),
]:
    print(f"{name:30s} {stats['total_key_bits']:10.4g} key bits over {stats['n_steps']} steps")

# Finite-key decoy BB84: the whole pass as one block (Lim et al. 2014, eps_sec = 1e-9)
fk = pass_finite_key(results, mu=(0.5, 0.1, 0.0), intrinsic_error=0.01, gate_window_s=1e-9)
print(f"{'Decoy BB84, finite key':30s} {fk.key_length_bits:10.4g} key bits (QBER {fk.qber_x:.2%}, "
      f"phase-error bound {fk.phase_error_x:.2%})")

# 4. Replay the pass inside a repetition-code memory: one QEC round per 10 s step,
#    data qubits depolarized each round with the link's p_err (0.09 % ... 1.9 %).
try:
    import pymatching
    import stim
except ImportError:
    print("Install qeplar[stim] and pymatching for the QEC demo")
else:
    rounds = len(results)
    for d in (3, 5, 7):
        memory = stim.Circuit.generated("repetition_code:memory", distance=d, rounds=rounds)
        noisy = inject_stim_schedule(memory, results, qubits=list(range(0, 2 * d - 1, 2)),
                                     ticks_per_step=3, once_per_step=True)
        matcher = pymatching.Matching.from_detector_error_model(noisy.detector_error_model(decompose_errors=True))
        dets, obs = noisy.compile_detector_sampler(seed=7).sample(100_000, separate_observables=True)
        p_logical = (matcher.decode_batch(dets)[:, 0] != obs[:, 0]).mean()
        print(f"Repetition code d={d}, {rounds} rounds over the pass: logical error {p_logical:.2e}")
