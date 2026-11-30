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
    aperture_averaging_factor,
    beer_lambert_transmittance,
    fried_parameter,
    geometric_transmittance,
    hufnagel_valley_cn2,
    link_budget_db,
    pointing_loss_factor,
    rytov_variance_downlink,
    scintillation_index,
    total_transmittance,
    turbulence_scale_height,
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
    decoy_bounds_from_observed,
    decoy_key_rate_from_observed,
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
from orbitq.finite_key import (
    FiniteKeyResult,
    decoy_expected_counts,
    decoy_finite_key,
    lim2014_key_length,
    pass_finite_key,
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
from orbitq.presets import (
    MICIUS_2016,
    MICIUS_2016_FITTED_EXTINCTION,
    MICIUS_2016_MEASURED,
    MICIUS_CAMPAIGN,
    SOTA_2016,
    SOTA_2016_MEASURED,
    campaign_summary,
    historical_tle,
    micius_2016_comparison,
    micius_2016_station,
    micius_2016_tle,
    micius_campaign_comparison,
    micius_measured_key_check,
    sota_2016_comparison,
)
from orbitq.propagation import (
    clock_doppler,
    compute_pass_geometry,
    load_tle_file,
    parse_tle,
    simulate_pass,
)
from orbitq.solar import (
    illumination_class,
    moon_position,
    moonlight_sky_ratio,
    night_sky_background_scale,
    sky_background_scale,
    sun_elevation_deg,
)

__version__ = "0.4.0"
__all__ = [
    "MICIUS_2016",
    "MICIUS_2016_FITTED_EXTINCTION",
    "MICIUS_2016_MEASURED",
    "MICIUS_CAMPAIGN",
    "SOTA_2016",
    "SOTA_2016_MEASURED",
    "FiniteKeyResult",
    "GroundStation",
    "PassResult",
    "PassWindow",
    "SimulationConfig",
    "WeatherProfile",
    "airmass",
    "aperture_averaging_factor",
    "background_photon_rate",
    "background_yield_per_pulse",
    "bb84_secret_key_rate",
    "bb84_secret_key_rate_fading",
    "bbm92_key_rate",
    "bbm92_parameters",
    "beer_lambert_transmittance",
    "build_qiskit_noise_model",
    "campaign_summary",
    "clock_doppler",
    "compute_pass_geometry",
    "decoy_bb84_key_rate",
    "decoy_bb84_parameters",
    "decoy_bounds_from_observed",
    "decoy_expected_counts",
    "decoy_finite_key",
    "decoy_key_rate_from_observed",
    "depolarizing_probability",
    "export_qiskit_noise_model",
    "export_stim_schedule",
    "find_passes",
    "fried_parameter",
    "geometric_transmittance",
    "get_builtin_station",
    "historical_tle",
    "hufnagel_valley_cn2",
    "illumination_class",
    "inject_stim_schedule",
    "join_dual_downlink",
    "lim2014_key_length",
    "link_budget_db",
    "list_builtin_stations",
    "load_pass_csv",
    "load_tle_file",
    "lognormal_fading_samples",
    "micius_2016_comparison",
    "micius_2016_station",
    "micius_2016_tle",
    "micius_campaign_comparison",
    "micius_measured_key_check",
    "moon_position",
    "moonlight_sky_ratio",
    "night_sky_background_scale",
    "optimal_decoy_mu",
    "parse_tle",
    "pass_average_skr",
    "pass_finite_key",
    "pass_protocol_stats",
    "pointing_loss_factor",
    "qber_estimate",
    "qiskit_noise_model_dict",
    "rytov_variance_downlink",
    "scintillation_index",
    "simulate_pass",
    "sky_background_scale",
    "sota_2016_comparison",
    "stim_schedule_text",
    "sun_elevation_deg",
    "total_transmittance",
    "turbulence_scale_height",
    "write_pass_csv",
]
