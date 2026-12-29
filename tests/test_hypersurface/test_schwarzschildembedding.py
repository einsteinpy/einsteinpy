import numpy as np
import pytest
from astropy import units as u
from numpy.testing import assert_allclose

from einsteinpy.hypersurface import SchwarzschildEmbedding


def test_gradient():
    M = 4e24 * u.kg
    r = 1200
    obj = SchwarzschildEmbedding(M)
    grad = obj.gradient(r)
    grad_test_value = 0.389480
    assert_allclose(grad_test_value, grad, 1e-4)


def test_radial_coord():
    M = 5.972e24 * u.kg
    r = 170000
    obj = SchwarzschildEmbedding(M)
    R = obj.radial_coord(r)
    R_test_value = 170059.7514
    assert_allclose(R_test_value, R, 1e-4)


def test_get_values():
    M = 5.972e24 * u.g
    obj = SchwarzschildEmbedding(M)
    x_axis, y_axis = obj.get_values(100)
    x_axis = x_axis[:10]
    y_axis = y_axis[:10]
    x_axis_test_value = [
        0.31031436748282454,
        0.3103211992691816,
        0.31033806032413,
        0.3103646908134154,
        0.3104008399665836,
        0.31044626567977485,
        0.3105007341394409,
        0.3105640194657007,
        0.31063590337413993,
        0.3107161748549419,
    ]
    y_axis_test_value = [
        0,
        0.0017896025089197108,
        0.003567379655504122,
        0.00533350646711002,
        0.007088154498623629,
        0.008831491899529961,
        0.010563683481212047,
        0.012284890784256125,
        0.013995272145568264,
        0.0156949827651345,
    ]
    assert_allclose(x_axis_test_value, x_axis, 1e-4)
    assert_allclose(y_axis_test_value, y_axis, 1e-4)


def test_get_values_surface():
    M = 5.972e24 * u.g
    obj = SchwarzschildEmbedding(M)
    X, Y, Z = obj.get_values_surface(100)
    X = X[1][:10].tolist()
    Y = Y[1][:10].tolist()
    Z = Z[1].tolist()
    X_test_value = [
        0.3085563745933694,
        0.3085631676762918,
        0.3085799332099953,
        0.3086064128322384,
        0.30864235719323163,
        0.3086875255606821,
        0.30874168544564184,
        0.30880461224788464,
        0.3088760889196209,
        0.3089559056464467,
    ]
    Y_test_value = [
        0.03298439576620688,
        0.03298512194059198,
        0.03298691416089414,
        0.03298974480842477,
        0.03299358722791822,
        0.03299841568531133,
        0.03300420532774708,
        0.03301093214566557,
        0.03301857293685553,
        0.03302710527234805,
    ]
    Z_test_value = 0.0017896025089197108
    assert_allclose(X_test_value, X, 1e-4)
    assert_allclose(Y_test_value, Y, 1e-4)
    assert_allclose(Z_test_value, Z, 1e-4)


@pytest.mark.parametrize("M", [4e24 * u.kg, 5.972e24 * u.g])
@pytest.mark.parametrize("k", [2.5, 3.5, 6.0, 20.0])
def test_gradient_gives_an_isometric_embedding(M, k):
    # The surface (R, z) must carry the radial length of the optical geometry,
    # so (dR/dr)**2 + (dz/dr)**2 = 1 / f**2 with f = 1 - 2M/r
    obj = SchwarzschildEmbedding(M)
    m = obj.M.value
    r = k * m
    h = 1e-6 * r
    dR = (obj.radial_coord(r + h) - obj.radial_coord(r - h)) / (2 * h)
    f = 1 - 2 * m / r
    assert_allclose(dR**2 + obj.gradient(r) ** 2, 1 / f**2, rtol=1e-7)
