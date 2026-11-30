"""OrbitQ — Space-quantum channel simulation library.

Bridges astrodynamics (TLE/SGP4 orbital propagation) and quantum
information theory (transmittance, background noise, depolarizing
error models) for satellite QKD and entanglement-distribution
network design.

Quickstart
----------
>>> from orbitq import GroundStation, simulate_pass
>>> station = GroundStation(name="Matera", latitude_deg=40.65, longitude_deg=16.70)
>>> results = simulate_pass(tle_lines=ISS_TLE, station=station, duration_s=600)
>>> results[0].transmittance_eta  # quantum channel transmittance
0.0012
"""

from orbitq.atmosphere import (
    airmass,
    beer_lambert_transmittance,
    fried_parameter,
    geometric_transmittance,
    hufnagel_valley_cn2,
    link_budget_db,
    rytov_variance_downlink,
    scintillation_index,
    total_transmittance,
)
from orbitq.channel import (
    background_photon_rate,
    background_yield_per_pulse,
    bb84_secret_key_rate,
    bb84_secret_key_rate_fading,
    bbm92_key_rate,
    bbm92_parameters,
    decoy_bb84_key_rate,
    decoy_bb84_parameters,
    depolarizing_probability,
    join_dual_downlink,
    lognormal_fading_samples,
    optimal_decoy_mu,
    pass_average_skr,
    pass_protocol_stats,
    qber_estimate,
)
from orbitq.exporters import (
    build_qiskit_noise_model,
    export_qiskit_noise_model,
    export_stim_schedule,
    inject_stim_schedule,
    load_pass_csv,
    qiskit_noise_model_dict,
    stim_schedule_text,
    write_pass_csv,
)
from orbitq.models import (
    GroundStation,
    PassResult,
    SimulationConfig,
    WeatherProfile,
    get_builtin_station,
    list_builtin_stations,
)
from orbitq.passes import PassWindow, find_passes
from orbitq.propagation import (
    compute_pass_geometry,
    load_tle_file,
    parse_tle,
    simulate_pass,
)
from orbitq.solar import (
    illumination_class,
    sky_background_scale,
    sun_elevation_deg,
)

__version__ = "0.2.0"
__all__ = [
    "GroundStation",
    "PassResult",
    "PassWindow",
    "SimulationConfig",
    "WeatherProfile",
    "__version__",
    "airmass",
    "background_photon_rate",
    "background_yield_per_pulse",
    "bb84_secret_key_rate",
    "bb84_secret_key_rate_fading",
    "bbm92_key_rate",
    "bbm92_parameters",
    "beer_lambert_transmittance",
    "build_qiskit_noise_model",
    "compute_pass_geometry",
    "decoy_bb84_key_rate",
    "decoy_bb84_parameters",
    "depolarizing_probability",
    "export_qiskit_noise_model",
    "export_stim_schedule",
    "find_passes",
    "fried_parameter",
    "geometric_transmittance",
    "get_builtin_station",
    "hufnagel_valley_cn2",
    "illumination_class",
    "inject_stim_schedule",
    "join_dual_downlink",
    "link_budget_db",
    "list_builtin_stations",
    "load_pass_csv",
    "load_tle_file",
    "lognormal_fading_samples",
    "optimal_decoy_mu",
    "parse_tle",
    "pass_average_skr",
    "pass_protocol_stats",
    "qber_estimate",
    "qiskit_noise_model_dict",
    "rytov_variance_downlink",
    "scintillation_index",
    "simulate_pass",
    "sky_background_scale",
    "stim_schedule_text",
    "sun_elevation_deg",
    "total_transmittance",
    "write_pass_csv",
]
