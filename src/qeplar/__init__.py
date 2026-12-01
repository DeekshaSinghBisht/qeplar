"""Qeplar: a satellite quantum-channel simulator.

Qeplar connects astrodynamics (TLE/SGP4 orbital propagation) with quantum
information theory. It turns transmittance, background noise and depolarizing
error models into inputs for satellite QKD and entanglement-distribution
network design.

Quickstart
----------
```python
from datetime import datetime, timezone
from qeplar import find_passes, get_builtin_station, simulate_pass, pass_protocol_stats

tle = ("1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
       "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10")
station = get_builtin_station("matera")
window = find_passes(tle, station, datetime(2024, 1, 1, tzinfo=timezone.utc))[0]
results = simulate_pass(tle, station, duration_s=window.duration_s, start_time_utc=window.aos_utc)
print(pass_protocol_stats(results, "decoy")["total_key_bits"])
```

Module map
----------
| Module | Contents |
|---|---|
| `qeplar.propagation` | SGP4 propagation, pass geometry, `simulate_pass` |
| `qeplar.passes` | visibility windows (`find_passes`) |
| `qeplar.constellation` | multi-satellite × multi-station campaign planning, scheduling, Walker constellations |
| `qeplar.atmosphere` | Beer–Lambert, Hufnagel–Valley C_n², Fried parameter, scintillation, link budget |
| `qeplar.turbulence` | receiver-side coupling (field stop, single-mode fibre), beam wander |
| `qeplar.solar` | sun and moon positions, sky background |
| `qeplar.skyradiance` | sun-angle-dependent sky radiance: CIE standard skies, single-scattering radiative transfer |
| `qeplar.channel` | η → QBER/depolarization; BB84, decoy BB84 and BBM92 key rates |
| `qeplar.finite_key` | composable finite-key bounds: decoy BB84 (Lim 2014), BBM92 (Tomamichel 2012) |
| `qeplar.exporters` | CSV, Qiskit Aer `NoiseModel`, Stim schedules and circuit injection |
| `qeplar.presets` | published experiments (Micius 2017, SOTA, Yin 2017/2020) driven by real TLEs |
| `qeplar.models` | Pydantic input/output models |
| `qeplar.cli` | the `qeplar` command-line tool |

The physics, its approximations and the references are in `docs/physics.md`.
Everything listed in `__all__` is importable directly from `qeplar`.
"""

from qeplar.atmosphere import (
    airmass,
    aperture_averaging_factor,
    beer_lambert_transmittance,
    extinction_at_wavelength,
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
from qeplar.channel import (
    DETECTOR_PRESETS,
    background_photon_rate,
    background_yield_per_pulse,
    bb84_secret_key_rate,
    bb84_secret_key_rate_fading,
    bbm92_key_rate,
    bbm92_parameters,
    chsh_from_qber,
    chsh_pass,
    chsh_statistical_error,
    decoy_bb84_key_rate,
    decoy_bb84_parameters,
    decoy_bounds_from_observed,
    decoy_key_rate_from_observed,
    depolarizing_probability,
    detector_live_fraction,
    detector_preset,
    join_dual_downlink,
    lognormal_fading_samples,
    optimal_decoy_mu,
    pass_average_skr,
    pass_protocol_stats,
    qber_estimate,
    qber_from_chsh,
)
from qeplar.clouds import (
    CloudClimatology,
    available_cloud_stations,
    cloud_climatology,
    fetch_cloud_climatology,
)
from qeplar.constellation import (
    CampaignPlan,
    Contact,
    Satellite,
    apply_cloud_model,
    daily_key_table,
    load_tle_catalog,
    make_tle,
    parse_tle_catalog,
    plan_campaign,
    predict_contacts,
    schedule_contacts,
    sun_synchronous_inclination_deg,
    trusted_relay_key,
    walker_constellation,
    walker_from_spec,
    write_contacts_csv,
)
from qeplar.cvqkd import (
    cv_key_rate,
    cv_pass_key,
    fading_excess_noise,
    holevo_bound,
    mutual_information,
    optimal_modulation,
    plob_bound,
)
from qeplar.exporters import (
    build_qiskit_noise_model,
    export_qiskit_noise_model,
    export_stim_schedule,
    inject_stim_schedule,
    load_pass_csv,
    qiskit_noise_model_dict,
    stim_schedule_text,
    write_pass_csv,
)
from qeplar.finite_key import (
    BBM92FiniteKeyResult,
    FiniteKeyResult,
    bbm92_finite_key_length,
    bbm92_pass_finite_key,
    bbm92_symmetric_finite_key,
    decoy_expected_counts,
    decoy_finite_key,
    lim2014_key_length,
    pass_finite_key,
)
from qeplar.links import (
    MICIUS_UPLINK,
    diffraction_limited_divergence_urad,
    isl_geometry,
    isl_transmittance,
    micius_uplink_check,
    simulate_isl,
    simulate_uplink_arrays,
    uplink_transmittance,
)
from qeplar.models import (
    GroundStation,
    PassResult,
    SimulationConfig,
    WeatherProfile,
    get_builtin_station,
    list_builtin_stations,
)
from qeplar.passes import PassWindow, find_passes
from qeplar.presets import (
    MICIUS_2016,
    MICIUS_2016_FITTED_EXTINCTION,
    MICIUS_2016_MEASURED,
    MICIUS_CAMPAIGN,
    SOTA_2016,
    SOTA_2016_MEASURED,
    YIN_CHSH,
    aeronet_sky_comparison,
    campaign_summary,
    historical_tle,
    micius_2016_comparison,
    micius_2016_station,
    micius_2016_tle,
    micius_campaign_comparison,
    micius_measured_key_check,
    sota_2016_comparison,
    yin_chsh_check,
)
from qeplar.propagation import (
    PassArrays,
    clock_doppler,
    compute_pass_geometry,
    load_tle_file,
    parse_tle,
    pass_geometry_array,
    simulate_pass,
    simulate_pass_arrays,
)
from qeplar.scenario import load_scenario, run_scenario
from qeplar.skyradiance import (
    SkyAtmosphere,
    cie_relative_radiance,
    cie_sky_background_scale,
    rt_sky_background_scale,
    sky_radiance_rt,
    solar_spectral_irradiance,
    vegetation_albedo,
)
from qeplar.solar import (
    illumination_class,
    moon_position,
    moon_position_jd,
    moonlight_sky_ratio,
    night_sky_background_scale,
    sky_background_scale,
    sun_elevation_deg,
    sun_position_jd,
)
from qeplar.uncertainty import (
    KeyUncertainty,
    UncertaintySpec,
    monte_carlo_key,
    pass_key_from_arrays,
)

__version__ = "0.8.1"
__all__ = [
    "DETECTOR_PRESETS",
    "MICIUS_2016",
    "MICIUS_2016_FITTED_EXTINCTION",
    "MICIUS_2016_MEASURED",
    "MICIUS_CAMPAIGN",
    "MICIUS_UPLINK",
    "SOTA_2016",
    "SOTA_2016_MEASURED",
    "YIN_CHSH",
    "BBM92FiniteKeyResult",
    "CampaignPlan",
    "CloudClimatology",
    "Contact",
    "FiniteKeyResult",
    "GroundStation",
    "KeyUncertainty",
    "PassArrays",
    "PassResult",
    "PassWindow",
    "Satellite",
    "SimulationConfig",
    "SkyAtmosphere",
    "UncertaintySpec",
    "WeatherProfile",
    "__version__",
    "aeronet_sky_comparison",
    "airmass",
    "aperture_averaging_factor",
    "apply_cloud_model",
    "available_cloud_stations",
    "background_photon_rate",
    "background_yield_per_pulse",
    "bb84_secret_key_rate",
    "bb84_secret_key_rate_fading",
    "bbm92_finite_key_length",
    "bbm92_key_rate",
    "bbm92_parameters",
    "bbm92_pass_finite_key",
    "bbm92_symmetric_finite_key",
    "beer_lambert_transmittance",
    "build_qiskit_noise_model",
    "campaign_summary",
    "chsh_from_qber",
    "chsh_pass",
    "chsh_statistical_error",
    "cie_relative_radiance",
    "cie_sky_background_scale",
    "clock_doppler",
    "cloud_climatology",
    "compute_pass_geometry",
    "cv_key_rate",
    "cv_pass_key",
    "daily_key_table",
    "decoy_bb84_key_rate",
    "decoy_bb84_parameters",
    "decoy_bounds_from_observed",
    "decoy_expected_counts",
    "decoy_finite_key",
    "decoy_key_rate_from_observed",
    "depolarizing_probability",
    "detector_live_fraction",
    "detector_preset",
    "diffraction_limited_divergence_urad",
    "export_qiskit_noise_model",
    "export_stim_schedule",
    "extinction_at_wavelength",
    "fading_excess_noise",
    "fetch_cloud_climatology",
    "find_passes",
    "fried_parameter",
    "geometric_transmittance",
    "get_builtin_station",
    "historical_tle",
    "holevo_bound",
    "hufnagel_valley_cn2",
    "illumination_class",
    "inject_stim_schedule",
    "isl_geometry",
    "isl_transmittance",
    "join_dual_downlink",
    "lim2014_key_length",
    "link_budget_db",
    "list_builtin_stations",
    "load_pass_csv",
    "load_scenario",
    "load_tle_catalog",
    "load_tle_file",
    "lognormal_fading_samples",
    "make_tle",
    "micius_2016_comparison",
    "micius_2016_station",
    "micius_2016_tle",
    "micius_campaign_comparison",
    "micius_measured_key_check",
    "micius_uplink_check",
    "monte_carlo_key",
    "moon_position",
    "moon_position_jd",
    "moonlight_sky_ratio",
    "mutual_information",
    "night_sky_background_scale",
    "optimal_decoy_mu",
    "optimal_modulation",
    "parse_tle",
    "parse_tle_catalog",
    "pass_average_skr",
    "pass_finite_key",
    "pass_geometry_array",
    "pass_key_from_arrays",
    "pass_protocol_stats",
    "plan_campaign",
    "plob_bound",
    "pointing_loss_factor",
    "predict_contacts",
    "qber_estimate",
    "qber_from_chsh",
    "qiskit_noise_model_dict",
    "rt_sky_background_scale",
    "run_scenario",
    "rytov_variance_downlink",
    "schedule_contacts",
    "scintillation_index",
    "simulate_isl",
    "simulate_pass",
    "simulate_pass_arrays",
    "simulate_uplink_arrays",
    "sky_background_scale",
    "sky_radiance_rt",
    "solar_spectral_irradiance",
    "sota_2016_comparison",
    "stim_schedule_text",
    "sun_elevation_deg",
    "sun_position_jd",
    "sun_synchronous_inclination_deg",
    "total_transmittance",
    "trusted_relay_key",
    "turbulence_scale_height",
    "uplink_transmittance",
    "vegetation_albedo",
    "walker_constellation",
    "walker_from_spec",
    "write_contacts_csv",
    "write_pass_csv",
    "yin_chsh_check",
]
