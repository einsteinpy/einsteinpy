from itertools import product

import pytest
from sympy import (
    Array,
    Function,
    Matrix,
    MatrixSymbol,
    cos,
    cosh,
    diff,
    simplify,
    sin,
    sinh,
    symbols,
)

from einsteinpy.symbolic import (
    ChristoffelSymbols,
    PPWave,
    RicciTensor,
    RiemannCurvatureTensor,
    find,
)


def test_pp_wave_profile():
    metric = PPWave()
    u, v, x, y = symbols("u v x y")
    assert metric.symbols() == (u, v, x, y)
    assert "PPWave" in find("ppwave")
    h = Function("H")(u, x, y)
    assert metric.tensor() == Array(
        [[h, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    )

    # The null vector d/dv is parallel, even for a nonstationary profile.
    chris = ChristoffelSymbols.from_metric(metric)
    gamma = chris.array()
    assert gamma[:, :, 1] == Array.zeros(4, 4)
    assert gamma[1, 0, 0] == -diff(h, u) / 2
    riemann = RiemannCurvatureTensor.from_christoffels(chris)
    assert riemann.tensor()[2, 0, 3, 0] == -diff(h, x, y) / 2


@pytest.mark.parametrize(
    "value", [Matrix([[1]]), MatrixSymbol("M", 2, 2), Array([1]), None, [1]]
)
def test_pp_wave_requires_scalar(value):
    with pytest.raises(TypeError, match="scalar"):
        PPWave(lambda u, x, y: value)


def test_pp_wave_rejects_v_dependence():
    with pytest.raises(ValueError, match="independent of v"):
        PPWave(lambda u, x, y: symbols("v") * x)


def test_pp_wave_flat_limit():
    metric = PPWave(lambda u, x, y: 0)
    assert RiemannCurvatureTensor.from_metric(metric).tensor() == Array.zeros(4, 4, 4, 4)


def test_pp_wave_ricci_tensor():
    # The Ricci scalar alone would vanish even in this nonvacuum case.
    metric = PPWave(lambda u, x, y: -u * (x**2 + y**2))
    ricci = RicciTensor.from_metric(metric).tensor()
    assert ricci[0, 0] == 2 * symbols("u")
    assert ricci[1:, :] == Array.zeros(3, 4)
    assert ricci[0, 1:] == Array.zeros(3)


def test_pp_wave_vacuum_geodesic():
    metric = PPWave(lambda u, x, y: x**2 - y**2)
    chris = ChristoffelSymbols.from_metric(metric)
    riemann = RiemannCurvatureTensor.from_christoffels(chris)
    assert RicciTensor.from_riemann(riemann).tensor() == Array.zeros(4, 4)
    assert riemann.tensor()[2, 0, 2, 0] == -1
    assert riemann.tensor()[3, 0, 3, 0] == 1

    # Null geodesic in the documentation, with affine parameter s.
    s = symbols("s")
    curve = (s, (sinh(2 * s) - sin(2 * s)) / 4, cosh(s), cos(s))
    point = dict(zip(metric.symbols(), curve))
    velocity = [diff(z, s) for z in curve]
    gamma = chris.array().subs(point)
    for i in range(4):
        force = sum(
            gamma[i, j, k] * velocity[j] * velocity[k]
            for j, k in product(range(4), repeat=2)
        )
        assert simplify(diff(velocity[i], s) + force) == 0
    g = metric.tensor().subs(point)
    norm = sum(
        g[i, j] * velocity[i] * velocity[j] for i, j in product(range(4), repeat=2)
    )
    assert simplify(norm) == 0
