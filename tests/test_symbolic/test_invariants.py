"""
Reference values for the curvature invariants tested in this module are
primarily based on Müller and Grave (2010).

Unless stated otherwise, the Kretschmann scalar and Ricci scalar are taken
directly from that reference. The reference values for the Ricci squared,
Weyl squared, and Euler density invariants were calculated by hand from the
Ricci tensor components provided therein.
"""

import math

import pytest
import sympy
from sympy import Function, diag, diff, lambdify, pi, sin, symbols

import einsteinpy.symbolic.invariants as invariants
from einsteinpy.symbolic import (
    CurvatureInvariants,
    EulerDensity,
    KretschmannScalar,
    MetricTensor,
    RicciSquared,
    RicciTensor,
    RiemannCurvatureTensor,
    WeylSquared,
    WeylTensor,
)
from einsteinpy.symbolic.predefined import (
    AntiDeSitterStatic,
    BarriolaVilekin,
    BertottiKasner,
    DeSitter,
    FriedmannLemaitreRobertsonWalker,
    JanisNewmanWinicour,
    Kerr,
    Minkowski,
    MinkowskiCartesian,
    MinkowskiPolar,
    ReissnerNordstorm,
    Schwarzschild,
)

t, r, theta, phi = symbols("t r theta phi")
M, Q = symbols("M Q", positive=True)

##### A few helpers for the tests


def symbols_of(metric, names):
    """Symbols of a predefined metric, picked by name.

    The predefined metrics use ``constants.c`` and symbols with assumptions, which
    do not compare equal to ``sympy.symbols("c")``, so they are taken from the metric.
    """
    found = {sym.name: sym for sym in metric.tensor().free_symbols}
    return [found[name] for name in names.split()]


def assert_equal(expr, expected):  # We use this one for equating symbolic expressions
    assert sympy.simplify(expr - expected) == 0


def sphere(dims):
    # Unit sphere S^dims written with nested angles
    coords = symbols("x1:{}".format(dims + 1))
    entries, factor = [], 1
    for x in coords:
        entries.append(factor)
        factor = factor * sin(x) ** 2
    return MetricTensor(diag(*entries).tolist(), coords, "ll")


##### Verification against spacetimes with known invariants


@pytest.mark.parametrize("factory", [Minkowski, MinkowskiCartesian, MinkowskiPolar])
def test_minkowski_is_flat(factory):
    engine = CurvatureInvariants(factory())
    assert engine.kretschmann == 0
    assert engine.ricci_squared == 0
    assert engine.weyl_squared == 0
    assert engine.euler_density == 0


def test_schwarzschild_invariants():
    rs, r = symbols("r_s r")
    engine = CurvatureInvariants(Schwarzschild(c=1, sch=rs))
    expected = 12 * rs**2 / r**6
    ric2 = 0  # vacuum solution, so Ricci-flat
    assert_equal(engine.kretschmann, expected)
    assert engine.ricci_squared == ric2
    assert_equal(
        engine.weyl_squared, expected
    )  # Weyl tensor is equal to Riemann tensor
    assert_equal(engine.euler_density, expected)  # Ric^2 and R^2 vanish, so E = K


def test_reissner_nordstrom_invariants():
    # Not Ricci-flat, so Ricci^2 and the Weyl identity are nontrivial
    engine = CurvatureInvariants(
        ReissnerNordstorm(c=1, G=1, eps_0=1 / (4 * pi), sch=2 * M, Q=Q)
    )
    k = 8 * (6 * M**2 * r**2 - 12 * M * Q**2 * r + 7 * Q**4) / r**8
    ric2 = 4 * Q**4 / r**8
    w2 = k - 2 * ric2  # 48 * (M * r - Q**2) ** 2 / r**8
    euler = k - 4 * ric2  # R = 0 for RN
    assert_equal(engine.kretschmann, k)
    assert_equal(engine.ricci_squared, ric2)
    assert_equal(engine.weyl_squared, w2)
    assert_equal(engine.euler_density, euler)


def test_de_sitter_invariants():
    engine = CurvatureInvariants(DeSitter())
    alpha = symbols("alpha")
    k = 24 / alpha**4
    ric2 = 36 / alpha**4
    w2 = 0  # conformally flat
    euler = 24 / alpha**4
    assert_equal(engine.kretschmann, k)
    assert_equal(engine.ricci_squared, ric2)
    assert engine.weyl_squared == w2
    assert_equal(engine.euler_density, euler)


def test_schwarzschild_default_symbols_carry_c_to_the_fourth():
    # The predefined metric is the usual one divided by c**2, so K scales as c**4
    metric = Schwarzschild()
    r, r_s, c = symbols_of(metric, "r r_s c")
    engine = CurvatureInvariants(metric)
    assert_equal(engine.kretschmann, 12 * r_s**2 * c**4 / r**6)
    assert engine.ricci_squared == 0


def test_barriola_vilenkin_invariants():
    # Only the angular sector is curved: kappa = c^2 (1 - k^2) / (k^2 r^2)
    metric = BarriolaVilekin(c=sympy.Integer(1))
    r, k = symbols_of(metric, "r k")
    kappa = (1 - k**2) / (k**2 * r**2)
    engine = CurvatureInvariants(metric)
    assert_equal(engine.kretschmann, 4 * kappa**2)
    assert_equal(engine.ricci_squared, 2 * kappa**2)
    assert_equal(engine.weyl_squared, 4 * kappa**2 / 3)
    assert engine.euler_density == 0


def test_bertotti_kasner_invariants():
    # Product of two 2D spaces with equal Gaussian curvature kappa = lambda c^2:
    # R = 4 kappa, K = 8 kappa^2, Ric^2 = 4 kappa^2, C^2 = 16 kappa^2 / 3
    metric = BertottiKasner()
    c, lam = symbols_of(metric, "c l")
    kappa = lam * c**2
    engine = CurvatureInvariants(metric)
    assert_equal(engine.kretschmann, 8 * kappa**2)
    assert_equal(engine.ricci_squared, 4 * kappa**2)
    assert_equal(engine.weyl_squared, 16 * kappa**2 / 3)
    assert_equal(engine.euler_density, 8 * kappa**2)


def test_flrw_invariants():
    metric = FriedmannLemaitreRobertsonWalker()
    t = metric.syms[0]
    (k,) = symbols_of(metric, "k")
    a = Function("a")(t)
    ad, add = diff(a, t), diff(a, t, 2)
    big_a, big_b = add / a, (ad**2 + k) / a**2
    engine = CurvatureInvariants(metric)
    assert_equal(engine.kretschmann, 12 * (big_a**2 + big_b**2))
    assert_equal(engine.ricci_squared, 12 * (big_a**2 + big_a * big_b + big_b**2))
    assert engine.weyl_squared == 0  # conformally flat
    assert_equal(engine.euler_density, 24 * add * (ad**2 + k) / a**3)


# This helper fuction only holds for the JNW spacetime check. Carefully read its docstring
# to understand its purpose.
def assert_equal_in_alpha(expr, expected, alpha, power):
    """``assert_equal`` for expressions of the form ``alpha**power`` times a rational function.

    ``sympy.simplify`` does not merge powers of ``alpha`` with a symbolic exponent,
    so each side has the power replaced by a placeholder and divided out first.
    """

    def same_as_alpha(base):
        # sympy.factor may rewrite 1 - r_s/(gam r) as (gam r - r_s)/(gam r)
        return base == alpha or sympy.simplify(base - alpha) == 0

    def reduced(expression):
        placeholder = sympy.Dummy("alpha", positive=True)
        expression = expression.replace(
            lambda x: x.is_Pow and same_as_alpha(x.base),
            lambda x: placeholder**x.exp,
        )
        expression = sympy.powsimp(
            sympy.expand_power_exp(sympy.expand(expression)), force=True
        )
        expression = sympy.powsimp(expression / placeholder**power, force=True)
        return sympy.simplify(expression.subs(placeholder, alpha))

    assert_equal(reduced(expr), reduced(expected))


def test_janis_newman_winicour_invariants():
    metric = JanisNewmanWinicour(c=1)
    r, G, M, gam = symbols_of(metric, "r G M gam")
    r_s = 2 * G * M
    alpha = 1 - r_s / (gam * r)
    power = 2 * gam - 4
    # Only R_rr is non-zero, so R_ab R^ab = R**2
    ricci_scalar = r_s**2 * (1 - gam**2) * alpha ** (gam - 2) / (2 * gam**2 * r**4)
    ricci_squared = ricci_scalar**2
    kretschmann = (
        r_s**2
        * alpha**power
        / (4 * gam**4 * r**8)
        * (
            7 * gam**2 * (2 + gam**2) * r_s**2
            + 48 * gam**4 * r**2 * alpha
            + 8 * gam * r_s * (2 * gam**2 + 1) * (r_s - 2 * gam * r)
            + 3 * r_s**2
        )
    )
    engine = CurvatureInvariants(metric)
    assert_equal_in_alpha(engine.kretschmann, kretschmann, alpha, power)
    assert_equal_in_alpha(engine.ricci_squared, ricci_squared, alpha, power)
    # C^2 = K - 2 R_ab R^ab + R^2 / 3 and Euler = K - 4 R_ab R^ab + R^2 (n = 4)
    assert_equal_in_alpha(
        engine.weyl_squared, kretschmann - 5 * ricci_squared / 3, alpha, power
    )
    assert_equal_in_alpha(
        engine.euler_density, kretschmann - 3 * ricci_squared, alpha, power
    )


def test_janis_newman_winicour_reduces_to_schwarzschild():
    jnw_metric = JanisNewmanWinicour(gam=1)
    c, G, M = symbols_of(jnw_metric, "c G M")
    jnw = CurvatureInvariants(jnw_metric)
    schwarzschild = CurvatureInvariants(Schwarzschild(c=c, sch=2 * G * M / c**2))
    assert_equal(jnw.kretschmann, schwarzschild.kretschmann)
    assert jnw.ricci_squared == 0
    assert_equal(jnw.weyl_squared, schwarzschild.weyl_squared)


def test_schwarzschild_eddington_finkelstein():
    # Curved and off-diagonal: must reproduce the Schwarzschild invariants
    v = symbols("v")
    metric = MetricTensor(
        [
            [-(1 - 2 * M / r), 1, 0, 0],
            [1, 0, 0, 0],
            [0, 0, r**2, 0],
            [0, 0, 0, r**2 * sin(theta) ** 2],
        ],
        (v, r, theta, phi),
    )
    engine = CurvatureInvariants(metric)
    assert_equal(engine.kretschmann, 48 * M**2 / r**6)
    assert engine.ricci_squared == 0
    assert_equal(engine.weyl_squared, 48 * M**2 / r**6)


def test_kerr_invariants_numerically(monkeypatch):
    # Building the Riemann tensor of Kerr symbolically takes many minutes, because
    # EinsteinPy applies sympy.simplify to each of its components. With that
    # switched off, the invariants are built from the unsimplified curvature and
    # compared numerically with the closed form at a sample point
    monkeypatch.setattr(sympy, "simplify", lambda expr, *args, **kwargs: expr)
    engine = CurvatureInvariants(Kerr(c=sympy.Integer(1)), simplify=False)
    exprs = [
        engine.kretschmann,
        engine.ricci_squared,
        engine.weyl_squared,
        engine.euler_density,
    ]

    point = {"r_s": 2.6, "a": 0.6, "r": 5.0, "theta": 1.1}
    cos2 = math.cos(point["theta"]) ** 2
    sigma = point["r"] ** 2 + point["a"] ** 2 * cos2
    expected = (
        12
        * point["r_s"] ** 2
        * (point["r"] ** 2 - point["a"] ** 2 * cos2)
        * (sigma**2 - 16 * point["r"] ** 2 * point["a"] ** 2 * cos2)
        / sigma**6
    )
    symbols = sorted(set().union(*(expr.free_symbols for expr in exprs)), key=str)
    function = lambdify(symbols, exprs, "mpmath", cse=True)
    k, ric2, weyl2, euler = (
        float(v) for v in function(*[point[s.name] for s in symbols])
    )
    assert k == pytest.approx(expected, rel=1e-9)
    assert ric2 == pytest.approx(0, abs=1e-9)
    # Ricci-flat: Weyl^2 and the Euler density reduce to K
    assert weyl2 == pytest.approx(expected, rel=1e-9)
    assert euler == pytest.approx(expected, rel=1e-9)


################ Tests related to the invariants themselves


@pytest.mark.parametrize(
    "factory", [BarriolaVilekin, BertottiKasner, AntiDeSitterStatic]
)
def test_independent_routes_agree(factory):
    # Bivector Kretschmann vs the full four-index contraction, and the Weyl
    # identity vs a direct contraction of the Weyl tensor
    metric = factory()
    engine = CurvatureInvariants(metric)
    riemann = RiemannCurvatureTensor.from_metric(metric)
    lower = riemann.change_config("llll", metric=metric).tensor()
    upper = riemann.change_config("uuuu", metric=metric).tensor()
    full = sum(x * y for x, y in zip(lower.reshape(256), upper.reshape(256)))
    assert_equal(engine.kretschmann, full)
    direct = WeylSquared.from_weyl(WeylTensor.from_metric(metric))
    assert_equal(direct.expr, engine.weyl_squared)


def test_kretschmann_matches_full_contraction():
    metric = ReissnerNordstorm(c=1, G=1, eps_0=1 / (4 * pi), sch=2 * M, Q=Q)
    riemann = RiemannCurvatureTensor.from_metric(metric)
    lower = riemann.change_config("llll", metric=metric).tensor()
    upper = riemann.change_config("uuuu", metric=metric).tensor()
    full = sum(a * b for a, b in zip(lower.reshape(256), upper.reshape(256)))
    assert_equal(KretschmannScalar.from_riemann(riemann).expr, full)


def test_weyl_squared_matches_direct_contraction():
    metric = ReissnerNordstorm(c=1, G=1, eps_0=1 / (4 * pi), sch=2 * M, Q=Q)
    weyl = WeylTensor.from_metric(metric)
    direct = WeylSquared.from_weyl(weyl)
    assert_equal(direct.expr, WeylSquared.from_metric(metric).expr)
    raised = weyl.change_config("ulll", metric=metric)
    assert_equal(WeylSquared.from_weyl(raised).expr, direct.expr)
    without_metric = WeylTensor(raised.tensor(), raised.syms, config=raised.config)
    with pytest.raises(ValueError, match="Parent Metric not found"):
        WeylSquared.from_weyl(without_metric)


def test_two_sphere():
    # S^2: R = 2, R_ab R^ab = 2, K = 4, Euler density vanishes; see Henry (1999)
    engine = CurvatureInvariants(sphere(2))
    k, ric2, euler = 4, 2, 0
    assert engine.kretschmann == k
    assert engine.ricci_squared == ric2
    assert engine.euler_density == euler


def test_two_dimensions_have_no_weyl_squared():
    with pytest.raises(ValueError):
        WeylSquared.from_metric(sphere(2))
    with pytest.raises(ValueError):
        CurvatureInvariants(sphere(2)).weyl_squared


def test_three_sphere_has_no_weyl_squared():
    # Weyl tensor vanishes identically in three dimensions
    engine = CurvatureInvariants(sphere(3))
    k, ric2, w2, euler = 12, 12, 0, 0
    assert engine.kretschmann == k
    assert engine.ricci_squared == ric2
    assert engine.weyl_squared == w2
    assert engine.euler_density == euler


def test_class_attributes():
    metric = Schwarzschild(c=1)
    k = KretschmannScalar.from_metric(metric)
    assert k.order == 0
    assert k.name == "KretschmannScalar"
    assert k.parent_metric is metric
    assert k.syms == metric.syms
    assert RicciSquared.from_metric(metric).name == "RicciSquared"
    assert RicciSquared.from_metric(metric).expr == 0
    assert WeylSquared.from_metric(metric).name == "WeylSquared"
    assert EulerDensity.from_metric(metric).name == "EulerDensity"


def test_from_riemann_and_from_ricci():
    metric = DeSitter()
    riemann = RiemannCurvatureTensor.from_metric(metric)
    ricci = RicciTensor.from_riemann(riemann)
    alpha = symbols("alpha")
    assert_equal(KretschmannScalar.from_riemann(riemann).expr, 24 / alpha**4)
    assert_equal(RicciSquared.from_ricci(ricci).expr, 36 / alpha**4)
    # a metric given explicitly takes the place of the parent metric
    assert_equal(
        RicciSquared.from_ricci(ricci, parent_metric=metric).expr, 36 / alpha**4
    )


def test_index_configurations_are_converted():
    metric = Schwarzschild(c=1)
    riemann = RiemannCurvatureTensor.from_metric(metric).change_config(
        "llll", metric=metric
    )
    ricci = RicciTensor.from_metric(metric).change_config("ul", metric=metric)
    reference = CurvatureInvariants(metric)
    assert_equal(
        CurvatureInvariants(riemann=riemann).kretschmann, reference.kretschmann
    )
    assert CurvatureInvariants(ricci=ricci).ricci_squared == 0


def test_missing_metric_raises():
    with pytest.raises(ValueError):
        CurvatureInvariants()
    zeros = sympy.Array([0] * 16, (2, 2, 2, 2))
    riemann = RiemannCurvatureTensor(zeros, symbols("x y"), parent_metric=None)
    with pytest.raises(ValueError):
        KretschmannScalar.from_riemann(riemann)


def test_ricci_squared_from_ricci_builds_no_riemann(monkeypatch):
    metric = DeSitter()
    ricci = RicciTensor.from_metric(metric)

    def forbidden(*args, **kwargs):
        raise AssertionError("the Riemann tensor must not be built")

    monkeypatch.setattr(RiemannCurvatureTensor, "from_metric", forbidden)
    alpha = symbols("alpha")
    assert_equal(RicciSquared.from_ricci(ricci, metric).expr, 36 / alpha**4)


def test_ricci_squared_does_not_contract_kretschmann(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("the Kretschmann contraction must not run")

    monkeypatch.setattr(invariants, "_kretschmann", forbidden)
    alpha = symbols("alpha")
    assert_equal(RicciSquared.from_metric(DeSitter()).expr, 36 / alpha**4)


def test_engine_reuses_intermediate_results(monkeypatch):
    calls = {"riemann": 0, "kretschmann": 0}
    original_from_metric = RiemannCurvatureTensor.from_metric.__func__
    original_kretschmann = invariants._kretschmann

    def counting_from_metric(cls, metric):
        calls["riemann"] += 1
        return original_from_metric(cls, metric)

    def counting_kretschmann(*args, **kwargs):
        calls["kretschmann"] += 1
        return original_kretschmann(*args, **kwargs)

    monkeypatch.setattr(
        RiemannCurvatureTensor, "from_metric", classmethod(counting_from_metric)
    )
    monkeypatch.setattr(invariants, "_kretschmann", counting_kretschmann)
    engine = CurvatureInvariants(DeSitter())
    engine.kretschmann
    engine.weyl_squared
    engine.euler_density
    engine.ricci_squared
    engine.kretschmann
    assert calls == {"riemann": 1, "kretschmann": 1}


def test_simplify_options():
    metric = ReissnerNordstorm(c=1, G=1, eps_0=1 / (4 * pi), sch=2 * M, Q=Q)
    reference = CurvatureInvariants(metric).kretschmann
    unsimplified = CurvatureInvariants(metric, simplify=False).kretschmann
    assert_equal(unsimplified, reference)
    custom = CurvatureInvariants(metric, simplify=sympy.cancel).kretschmann
    assert_equal(custom, reference)
    with pytest.raises(TypeError):
        CurvatureInvariants(metric, simplify="yes")


def test_non_diagonal_metric():
    # Boosted flat space (constant off-diagonal terms) is still flat
    x, y = symbols("x y")
    metric = MetricTensor([[0, 1], [1, 0]], (x, y), "ll")
    engine = CurvatureInvariants(metric)
    assert engine.kretschmann == 0
    assert engine.ricci_squared == 0
