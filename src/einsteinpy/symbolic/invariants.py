r"""
Scalar curvature invariants that are quadratic in the curvature.

======================  =====================================================
Class                   Invariant
======================  =====================================================
``KretschmannScalar``   :math:`K = R_{abcd}R^{abcd}`
``RicciSquared``        :math:`R_{ab}R^{ab}`
``WeylSquared``         :math:`C_{abcd}C^{abcd}`
``EulerDensity``        :math:`E = K - 4R_{ab}R^{ab} + R^2`
======================  =====================================================

Reminder: most Kretschmann scalars and Ricci-squared invariants were found
in Müller and Grave (2010), "Classification of Spacetimes".

For the curvarure invariants we never explicitly build the Weyl tensor. 
In :math:`D` dimensions, it holds that

.. math::
    C_{abcd}C^{abcd} = K - \frac{4}{D-2} R_{ab}R^{ab}
                       + \frac{2}{(D-1)(D-2)} R^2 .

See e.g. Zhao and Modesto (2023) for a complete derivation.

``WeylSquared.from_weyl`` contracts an existing ``WeylTensor`` directly and is
mainly useful as a cross-check of this identity.

The Kretschmann scalar is evaluated through the bivector form
:math:`K = 4\,\mathrm{tr}(M^2)`, where
:math:`M^{A}{}_{B} = R^{ab}{}_{cd}` and :math:`A=(a<b)`, :math:`B=(c<d)`.
This uses the antisymmetry of the Riemann tensor in each index pair and needs
far fewer products than the full contraction over four indices (the equality
is also checked in the unit tests).

Each class computes only what it needs. :class:`CurvatureInvariants` is the
engine behind them: the Riemann tensor, the Ricci tensor and the raw
contractions are built on first use and cached, so asking for several
invariants of one metric shares the work, while asking for one pays for one.

Notes
-----
All invariants scale with the metric. The predefined metrics that carry the
speed of light ``c`` (for example ``Schwarzschild()``) are the usual metric
divided by ``c**2``, so a quadratic invariant carries a factor ``c**4``. Pass
``c=1`` to compare with textbook expressions.

Examples
--------
>>> from einsteinpy.symbolic import KretschmannScalar
>>> from einsteinpy.symbolic.predefined import Schwarzschild
>>> KretschmannScalar.from_metric(Schwarzschild(c=1)).expr
12*r_s**2/r**6
"""

from functools import cached_property
from itertools import combinations, product

import sympy
from sympy import Rational

from einsteinpy.symbolic.ricci import RicciTensor
from einsteinpy.symbolic.riemann import RiemannCurvatureTensor
from einsteinpy.symbolic.tensor import BaseRelativityTensor


def _resolve_simplify(simplify):
    """
    Turn the ``simplify`` argument into a function.

    ``True`` gives ``sympy.simplify``, ``False`` or ``None`` gives the
    identity, and a callable (e.g. ``sympy.cancel``) is returned unchanged.
    """
    if simplify is True:
        return sympy.simplify
    if simplify is False or simplify is None:
        return lambda expr: expr
    if callable(simplify):
        return simplify
    raise TypeError("simplify should be a bool or a callable")


def _inverse_metric(metric):
    return metric.lower_config().inv().tensor()


def _kretschmann(riemann_ulll, ginv, dims):
    """
    Unsimplified Kretschmann scalar from :math:`R^a{}_{bcd}`.

    Uses :math:`R^{ab}{}_{cd} = g^{be}R^a{}_{ecd}` and the bivector form
    :math:`K = 4\\,\\mathrm{tr}(M^2)`.
    """
    pairs = list(combinations(range(dims), 2))
    mat = [
        [
            sum(ginv[b, e] * riemann_ulll[a, e, c, d] for e in range(dims))
            for (c, d) in pairs
        ]
        for (a, b) in pairs
    ]
    size = len(pairs)
    return 4 * sum(mat[i][j] * mat[j][i] for i in range(size) for j in range(size))


def _mixed_ricci(ricci_ll, ginv, dims):
    """:math:`R^a{}_b = g^{ac}R_{cb}` as a nested list."""
    return [
        [sum(ginv[a, c] * ricci_ll[c, b] for c in range(dims)) for b in range(dims)]
        for a in range(dims)
    ]


class CurvatureInvariants:
    """
    Lazy, cached evaluation of the quadratic curvature invariants.

    Intermediate results (Riemann tensor, Ricci tensor, raw contractions) are
    computed on first use and reused, so requesting several invariants of the
    same metric does not repeat work.

    Attributes
    ----------
    metric : ~einsteinpy.symbolic.metric.MetricTensor
        Metric the invariants refer to.
    dims : int
        Dimension of the space-time.
    kretschmann : ~sympy.core.expr.Expr
        :math:`R_{abcd}R^{abcd}`.
    ricci_squared : ~sympy.core.expr.Expr
        :math:`R_{ab}R^{ab}`.
    weyl_squared : ~sympy.core.expr.Expr
        :math:`C_{abcd}C^{abcd}`. Requires ``dims >= 3``.
    euler_density : ~sympy.core.expr.Expr
        :math:`K - 4R_{ab}R^{ab} + R^2`.
    """

    def __init__(self, metric=None, riemann=None, ricci=None, simplify=True):
        """
        Constructor and Initializer

        Parameters
        ----------
        metric : ~einsteinpy.symbolic.metric.MetricTensor or None
            Needed unless ``riemann`` or ``ricci`` carries a parent metric.
        riemann : ~einsteinpy.symbolic.riemann.RiemannCurvatureTensor or None
            Reused if given, otherwise built from ``metric`` on first use.
        ricci : ~einsteinpy.symbolic.ricci.RicciTensor or None
            Reused if given, otherwise built from the Riemann tensor on first
            use. If only ``ricci`` is given, invariants that need the Riemann
            tensor build it from ``metric``.
        simplify : bool or callable
            ``True`` applies ``sympy.simplify`` to each result, ``False`` skips
            simplification and a callable (e.g. ``sympy.cancel``) is applied
            instead. Defaults to ``True``.

        Raises
        ------
        ValueError
            Raised when no metric is given and none can be taken from
            ``riemann`` or ``ricci``.
        TypeError
            Raised when ``simplify`` is neither a bool nor a callable.

        """
        if metric is None:
            for tensor in (riemann, ricci):
                if tensor is not None and tensor.parent_metric is not None:
                    metric = tensor.parent_metric
                    break
        if metric is None:
            raise ValueError(
                "A metric is required, either directly or as the parent "
                "metric of the given Riemann or Ricci tensor"
            )
        self.metric = metric
        self.dims = metric.dims
        self._given_riemann = riemann
        self._given_ricci = ricci
        self._simplify = _resolve_simplify(simplify)

    @cached_property
    def _inverse(self):
        return _inverse_metric(self.metric)

    @cached_property
    def riemann(self):
        """Riemann tensor with configuration ``ulll``."""
        riemann = self._given_riemann
        if riemann is None:
            return RiemannCurvatureTensor.from_metric(self.metric)
        if riemann.config != "ulll":
            riemann = riemann.change_config(newconfig="ulll", metric=self.metric)
        return riemann

    @cached_property
    def ricci(self):
        """Ricci tensor with configuration ``ll``."""
        ricci = self._given_ricci
        if ricci is None:
            return RicciTensor.from_riemann(self.riemann, parent_metric=self.metric)
        if ricci.config != "ll":
            ricci = ricci.change_config(newconfig="ll", metric=self.metric)
        return ricci

    @cached_property
    def _ricci_mixed(self):
        return _mixed_ricci(self.ricci.tensor(), self._inverse, self.dims)

    # Raw (unsimplified) contractions, shared between the invariants.
    @cached_property
    def _kretschmann_raw(self):
        return _kretschmann(self.riemann.tensor(), self._inverse, self.dims)

    @cached_property
    def _ricci_squared_raw(self):
        mixed, dims = self._ricci_mixed, self.dims
        return sum(mixed[a][b] * mixed[b][a] for a in range(dims) for b in range(dims))

    @cached_property
    def _ricci_scalar_raw(self):
        return sum(self._ricci_mixed[a][a] for a in range(self.dims))

    @cached_property
    def kretschmann(self):
        """Kretschmann scalar :math:`R_{abcd}R^{abcd}`."""
        return self._simplify(self._kretschmann_raw)

    @cached_property
    def ricci_squared(self):
        """Ricci-squared invariant :math:`R_{ab}R^{ab}`."""
        return self._simplify(self._ricci_squared_raw)

    @cached_property
    def weyl_squared(self):
        """
        Weyl-squared invariant :math:`C_{abcd}C^{abcd}`.

        Raises
        ------
        ValueError
            Raised when the dimension of the space-time is less than 3.

        """
        dims = self.dims
        if dims < 3:
            raise ValueError("Dimension of the space/space-time should be 3 or more")
        return self._simplify(
            self._kretschmann_raw
            - Rational(4, dims - 2) * self._ricci_squared_raw
            + Rational(2, (dims - 1) * (dims - 2)) * self._ricci_scalar_raw**2
        )

    @cached_property
    def euler_density(self):
        """Euler (Gauss-Bonnet) density :math:`K - 4R_{ab}R^{ab} + R^2`."""
        return self._simplify(
            self._kretschmann_raw
            - 4 * self._ricci_squared_raw
            + self._ricci_scalar_raw**2
        )


class _ScalarInvariant(BaseRelativityTensor):
    """
    Base class of the scalar curvature invariants (rank-0 tensors).

    Subclasses set ``_name`` and ``_key``, the name of the
    :class:`CurvatureInvariants` attribute they read.
    """

    _name = "ScalarInvariant"
    _key = None

    def __init__(self, arr, syms, parent_metric=None):
        """
        Constructor and Initializer

        Parameters
        ----------
        arr : ~sympy.core.expr.Expr or int or float
            The value of the invariant.
        syms : tuple or list
            Tuple of crucial symbols denoting time-axis, 1st, 2nd, and 3rd axis
            (t,x1,x2,x3)
        parent_metric : ~einsteinpy.symbolic.metric.MetricTensor or None
            Metric the invariant was computed from. Defaults to None.

        Raises
        ------
        TypeError
            Raised when syms is not a list or tuple

        """
        super().__init__(
            arr=arr,
            syms=syms,
            config="",
            parent_metric=parent_metric,
            name=self._name,
        )
        self._order = 0

    @property
    def expr(self):
        """Returns the symbolic expression of the invariant."""
        return sum(self.arr)

    @classmethod
    def _from_engine(cls, engine):
        return cls(
            getattr(engine, cls._key),
            engine.metric.syms,
            parent_metric=engine.metric,
        )

    @classmethod
    def from_metric(cls, metric, simplify=True):
        """
        Get the invariant calculated from a Metric Tensor

        Parameters
        ----------
        metric : ~einsteinpy.symbolic.metric.MetricTensor
            Metric Tensor
        simplify : bool or callable
            Simplification applied to the result. See
            :class:`CurvatureInvariants`. Defaults to ``True``.

        """
        return cls._from_engine(CurvatureInvariants(metric=metric, simplify=simplify))

    @classmethod
    def from_riemann(cls, riemann, parent_metric=None, simplify=True):
        """
        Get the invariant calculated from an existing Riemann Tensor

        Parameters
        ----------
        riemann : ~einsteinpy.symbolic.riemann.RiemannCurvatureTensor
            Riemann Tensor
        parent_metric : ~einsteinpy.symbolic.metric.MetricTensor or None
            Metric used to raise and lower indices. None if it should be taken
            from the Riemann Tensor. Defaults to None.
        simplify : bool or callable
            Simplification applied to the result. See
            :class:`CurvatureInvariants`. Defaults to ``True``.

        Raises
        ------
        ValueError
            Raised when no metric is available.

        """
        return cls._from_engine(
            CurvatureInvariants(
                metric=parent_metric, riemann=riemann, simplify=simplify
            )
        )


class KretschmannScalar(_ScalarInvariant):
    """
    Class for defining the Kretschmann scalar :math:`R_{abcd}R^{abcd}`
    """

    _name = "KretschmannScalar"
    _key = "kretschmann"


class RicciSquared(_ScalarInvariant):
    """
    Class for defining the Ricci-squared invariant :math:`R_{ab}R^{ab}`
    """

    _name = "RicciSquared"
    _key = "ricci_squared"

    @classmethod
    def from_ricci(cls, ricci, parent_metric=None, simplify=True):
        """
        Get the invariant calculated from an existing Ricci Tensor

        No Riemann Tensor is built.

        Parameters
        ----------
        ricci : ~einsteinpy.symbolic.ricci.RicciTensor
            Ricci Tensor
        parent_metric : ~einsteinpy.symbolic.metric.MetricTensor or None
            Metric used to raise and lower indices. None if it should be taken
            from the Ricci Tensor. Defaults to None.
        simplify : bool or callable
            Simplification applied to the result. See
            :class:`CurvatureInvariants`. Defaults to ``True``.

        Raises
        ------
        ValueError
            Raised when no metric is available.

        """
        return cls._from_engine(
            CurvatureInvariants(metric=parent_metric, ricci=ricci, simplify=simplify)
        )


class WeylSquared(_ScalarInvariant):
    """
    Class for defining the Weyl-squared invariant :math:`C_{abcd}C^{abcd}`

    Requires a space-time of dimension 3 or more.
    """

    _name = "WeylSquared"
    _key = "weyl_squared"

    @classmethod
    def from_weyl(cls, weyl, parent_metric=None, simplify=True):
        """
        Get the invariant by contracting a Weyl Tensor directly

        Slower than the other constructors, which use an identity in terms of
        the Riemann and Ricci tensors. Mainly useful as a cross-check.

        Parameters
        ----------
        weyl : ~einsteinpy.symbolic.weyl.WeylTensor
            Weyl Tensor
        parent_metric : ~einsteinpy.symbolic.metric.MetricTensor or None
            Metric used to raise and lower indices. None if it should be taken
            from the Weyl Tensor. Defaults to None.
        simplify : bool or callable
            Simplification applied to the result. See
            :class:`CurvatureInvariants`. Defaults to ``True``.

        Raises
        ------
        ValueError
            Raised when no metric is available.

        """
        simplify = _resolve_simplify(simplify)
        if parent_metric is None:
            parent_metric = weyl.parent_metric
        if parent_metric is None:
            raise ValueError("Parent Metric not found, can't raise indices")
        if weyl.config != "llll":
            weyl = weyl.change_config(newconfig="llll", metric=parent_metric)
        dims, ginv, c_ll = weyl.dims, _inverse_metric(parent_metric), weyl.tensor()
        # C^{ab}_{cd} = g^{ae} g^{bf} C_{efcd}
        c_uull = {}
        for a, b, c, d in product(range(dims), repeat=4):
            value = sum(
                ginv[a, e] * ginv[b, f] * c_ll[e, f, c, d]
                for e in range(dims)
                for f in range(dims)
            )
            if value != 0:
                c_uull[(a, b, c, d)] = value
        total = sum(
            value * c_uull[(c, d, a, b)]
            for (a, b, c, d), value in c_uull.items()
            if (c, d, a, b) in c_uull
        )
        return cls(simplify(total), weyl.syms, parent_metric=parent_metric)


class EulerDensity(_ScalarInvariant):
    """
    Class for defining the Euler (Gauss-Bonnet) density
    :math:`K - 4R_{ab}R^{ab} + R^2`

    Excludes the factor :math:`\\sqrt{|g|}` and any normalisation constant.
    Topological only in four dimensions.
    """

    _name = "EulerDensity"
    _key = "euler_density"
