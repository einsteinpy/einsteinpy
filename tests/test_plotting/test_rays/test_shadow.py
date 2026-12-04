from unittest import mock

import numpy as np
import pytest
from astropy import units as u
from matplotlib import pyplot as plt
from numpy.testing import assert_allclose

from einsteinpy.plotting import ShadowPlotter
from einsteinpy.rays import Shadow


@pytest.fixture()
def dummy_data():
    mass = 1 * u.kg
    fov = 30 * u.km
    shadow = Shadow(mass=mass, fov=fov, n_rays=1000)
    return shadow


def test_plotter_has_correct_attributes(dummy_data):
    shadow = dummy_data
    cl = ShadowPlotter(shadow=shadow)
    assert isinstance(cl.shadow, Shadow)
    assert cl.is_intensity_plot


@mock.patch("einsteinpy.plotting.rays.shadow.plt.plot")
def test_plot_calls_plt_plot(mock_patch, dummy_data):
    shadow = dummy_data
    cl = ShadowPlotter(shadow=shadow)
    cl.plot()
    expected = [
        mock.call(cl.shadow.fb1, cl.shadow.intensity, "r"),
        mock.call(cl.shadow.fb2, cl.shadow.intensity, "r"),
    ]
    assert mock_patch.call_args_list == expected


@pytest.mark.parametrize("mass", [1 * u.kg, 5 * u.kg])
def test_shadow_keeps_every_ray(mass):
    shadow = Shadow(mass=mass, fov=30 * u.km, n_rays=20)
    assert len(shadow.bfin) == 20
    m = mass.value
    for b, r in shadow.z:
        assert r > 3 * m
        assert abs(r / (1 - 2 * m / r) ** 0.5 - b) < 1e-6 * b


def test_shadow_skips_captured_rays():
    # b_crit = 3 sqrt(3) M is about 52 for M = 10, so every impact parameter
    # up to the field of view of 30 is captured, except b_crit itself
    shadow = Shadow(mass=10 * u.kg, fov=30 * u.km, n_rays=20)
    assert len(shadow.bfin) == 1
    assert_allclose(shadow.z[0], [3 * np.sqrt(3) * 10, 30], rtol=1e-6)


def test_shadow_turning_points_use_the_full_mass():
    # The root equation used int(mass), so for M = 1.5 the turning points
    # belonged to a hole of mass 1
    m = 1.5
    shadow = Shadow(mass=m * u.kg, fov=30 * u.km, n_rays=20)
    assert len(shadow.bfin) == 20
    for b, r in shadow.z:
        assert r >= 3 * m * (1 - 1e-9)
        assert abs(r / (1 - 2 * m / r) ** 0.5 - b) < 1e-6 * b
