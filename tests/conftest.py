"""Shared fixtures for OrbitQ tests."""

import pytest

# A valid ISS TLE (epoch 2024-01-01). SGP4-propagable.
ISS_LINE1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
ISS_LINE2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"
ISS_TLE_TEXT = f"ISS (ZARYA)\n{ISS_LINE1}\n{ISS_LINE2}\n"


@pytest.fixture
def iss_tle():
    return (ISS_LINE1, ISS_LINE2)


@pytest.fixture
def iss_tle_text():
    return ISS_TLE_TEXT


@pytest.fixture
def matera_station():
    from orbitq.models import GroundStation

    return GroundStation(name="Matera", latitude_deg=40.65, longitude_deg=16.70, altitude_m=530.0)
