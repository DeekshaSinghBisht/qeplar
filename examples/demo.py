"""OrbitQ end-to-end demo: TLE -> pass CSV -> Qiskit JSON + Stim + SKR.

Usage:
    python examples/demo.py
"""

from datetime import datetime, timezone

from orbitq import (
    GroundStation,
    export_qiskit_noise_model,
    export_stim_schedule,
    pass_average_skr,
    simulate_pass,
    write_pass_csv,
)

ISS_LINE1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
ISS_LINE2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"

station = GroundStation(name="Matera", latitude_deg=40.65, longitude_deg=16.70, altitude_m=530.0)

results = simulate_pass(
    tle_lines=(ISS_LINE1, ISS_LINE2),
    station=station,
    duration_s=600,
    step_s=10,
    # Overhead ISS pass over Matera (peak elevation ~89°)
    start_time_utc=datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc),
    min_elevation_deg=10.0,  # typical operational elevation mask
)

write_pass_csv(results, "pass_data.csv")
export_qiskit_noise_model(results, path="noise_model.json")
export_stim_schedule(results, path="schedule.stim")
stats = pass_average_skr(results)

print(f"Simulated {len(results)} steps")
print(f"Mean SKR: {stats['mean_skr_hz']:.4g} Hz | Max: {stats['max_skr_hz']:.4g} Hz")
print(f"Total key bits: {stats['total_key_bits']:.4g}")
print("Wrote pass_data.csv, noise_model.json, schedule.stim")
