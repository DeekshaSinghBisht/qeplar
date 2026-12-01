"""OrbitQ: a satellite quantum-channel simulator.

OrbitQ connects astrodynamics (TLE/SGP4 orbital propagation) with quantum
information theory. It turns transmittance, background noise and depolarizing
error models into inputs for satellite QKD and entanglement-distribution
network design.

Quickstart
----------
```python
from datetime import datetime, timezone
from orbitq import find_passes, get_builtin_station, simulate_pass, pass_protocol_stats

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
| `orbitq.propagation` | SGP4 propagation, pass geometry, `simulate_pass` |
| `orbitq.passes` | visibility windows (`find_passes`) |
| `orbitq.constellation` | multi-satellite × multi-station campaign planning, scheduling, Walker constellations |
| `orbitq.atmosphere` | Beer–Lambert, Hufnagel–Valley C_n², Fried parameter, scintillation, link budget |
| `orbitq.turbulence` | receiver-side coupling (field stop, single-mode fibre), beam wander |
| `orbitq.solar` | sun and moon positions, sky background |
| `orbitq.skyradiance` | sun-angle-dependent sky radiance: CIE standard skies, single-scattering radiative transfer |
| `orbitq.channel` | η → QBER/depolarization; BB84, decoy BB84 and BBM92 key rates |
| `orbitq.finite_key` | composable finite-key bounds: decoy BB84 (Lim 2014), BBM92 (Tomamichel 2012) |
| `orbitq.exporters` | CSV, Qiskit Aer `NoiseModel`, Stim schedules and circuit injection |
| `orbitq.presets` | published experiments (Micius 2017, SOTA, Yin 2017/2020) driven by real TLEs |
| `orbitq.models` | Pydantic input/output models |
| `orbitq.cli` | the `orbitq` command-line tool |

The physics, its approximations and the references are in `docs/physics.md`.
Everything listed in `__all__` is importable directly from `orbitq`.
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
    detector_live_fraction,
    join_dual_downlink,
    lognormal_fading_samples,
    optimal_decoy_mu,
    pass_average_skr,
    pass_protocol_stats,
    qber_estimate,
)
from orbitq.constellation import (
    CampaignPlan,
    Contact,
    Satellite,
    daily_key_table,
    load_tle_catalog,
    make_tle,
    parse_tle_catalog,
    plan_campaign,
    predict_contacts,
    schedule_contacts,
    sun_synchronous_inclination_deg,
    walker_constellation,
    write_contacts_csv,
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
    pass_geometry_array,
    simulate_pass,
)
from orbitq.skyradiance import (
    SkyAtmosphere,
    cie_relative_radiance,
    cie_sky_background_scale,
    rt_sky_background_scale,
    sky_radiance_rt,
    solar_spectral_irradiance,
)
from orbitq.solar import (
    illumination_class,
    moon_position,
    moon_position_jd,
    moonlight_sky_ratio,
    night_sky_background_scale,
    sky_background_scale,
    sun_elevation_deg,
    sun_position_jd,
)

__version__ = "0.7.0"
__all__ = [
    "MICIUS_2016",
    "MICIUS_2016_FITTED_EXTINCTION",
    "MICIUS_2016_MEASURED",
    "MICIUS_CAMPAIGN",
    "SOTA_2016",
    "SOTA_2016_MEASURED",
    "BBM92FiniteKeyResult",
    "CampaignPlan",
    "Contact",
    "FiniteKeyResult",
    "GroundStation",
    "PassResult",
    "PassWindow",
    "Satellite",
    "SimulationConfig",
    "SkyAtmosphere",
    "WeatherProfile",
    "airmass",
    "aperture_averaging_factor",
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
    "cie_relative_radiance",
    "cie_sky_background_scale",
    "clock_doppler",
    "compute_pass_geometry",
    "daily_key_table",
    "decoy_bb84_key_rate",
    "decoy_bb84_parameters",
    "decoy_bounds_from_observed",
    "decoy_expected_counts",
    "decoy_finite_key",
    "decoy_key_rate_from_observed",
    "depolarizing_probability",
    "detector_live_fraction",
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
    "load_tle_catalog",
    "load_tle_file",
    "lognormal_fading_samples",
    "make_tle",
    "micius_2016_comparison",
    "micius_2016_station",
    "micius_2016_tle",
    "micius_campaign_comparison",
    "micius_measured_key_check",
    "moon_position",
    "moon_position_jd",
    "moonlight_sky_ratio",
    "night_sky_background_scale",
    "optimal_decoy_mu",
    "parse_tle",
    "parse_tle_catalog",
    "pass_average_skr",
    "pass_finite_key",
    "pass_geometry_array",
    "pass_protocol_stats",
    "plan_campaign",
    "pointing_loss_factor",
    "predict_contacts",
    "qber_estimate",
    "qiskit_noise_model_dict",
    "rt_sky_background_scale",
    "rytov_variance_downlink",
    "schedule_contacts",
    "scintillation_index",
    "simulate_pass",
    "sky_background_scale",
    "sky_radiance_rt",
    "solar_spectral_irradiance",
    "sota_2016_comparison",
    "stim_schedule_text",
    "sun_elevation_deg",
    "sun_position_jd",
    "sun_synchronous_inclination_deg",
    "total_transmittance",
    "turbulence_scale_height",
    "walker_constellation",
    "write_contacts_csv",
    "write_pass_csv",
]
