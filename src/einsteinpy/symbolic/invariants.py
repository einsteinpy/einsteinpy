r"""
Scalar curvature invariants for provided metrics. Included are:

======================  =====================================================
Class                   Invariant
======================  =====================================================
``KretschmannScalar``   :math:`K = R_{abcd}R^{abcd}`
``RicciSquared``        :math:`R_{ab}R^{ab}`
``WeylSquared``         :math:`C_{abcd}C^{abcd}`
``EulerDensity``        :math:`E = K - 4R_{ab}R^{ab} + R^2`
======================  =====================================================

For the curvature invariants we never explicitly build the Weyl tensor.
In :math:`D` dimensions, it holds that

.. math::
    C_{abcd}C^{abcd} = K - \frac{4}{D-2} R_{ab}R^{ab}
                       + \frac{2}{(D-1)(D-2)} R^2 ,

which helps speed up the computation. See e.g. Zhao and Modesto (2023) for
a complete derivation.

Each class computes only what it actually needs. :class:`CurvatureInvariants`
drives all computations: the Riemann tensor, the Ricci tensor and the raw
contractions are built first and cached, so asking for several invariants
of one metric shares the work.

The predefined metrics use coordinates with components divided by
:math:`c^2`, where applicable. As a result, curvature components and all
four invariants (Kretschmann, Ricci-squared, Weyl-squared, and Euler
density) carry the corresponding :math:`c^4` scaling by default. For
example, the Schwarzschild Kretschmann scalar is
:math:`12 r_s^2 c^4/r^6`, rather than the textbook
:math:`12 r_s^2/r^6`. Set or supply :math:`c=1` to obtain the
textbook normalization.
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


#def _kretschmann(riemann_ulll, ginv, dims):
    """
    Unsimplified Kretschmann scalar from :math:`R^a{}_{bcd}`.

    We choose to evaluate the Kretschmann scalar through the bivector form
    :math:`K = 4 \\mathrm{tr}(M^2)`, where :math:`M^{A}{}_{B} = R^{ab}{}_{cd}`
    and :math:`A=(a<b)`, :math:`B=(c<d)`. This uses the antisymmetry of the
    Riemann tensor in each index pair and needs far fewer products than the
    full contraction over four indices (the equality is also checked in the
    unit tests).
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

def _kretschmann(riemann_ulll, ginv, dims):
    """
    Kretschmann scalar from :math:`R^a{}_{bcd}`, not simplified as a whole.

    We choose to evaluate the Kretschmann scalar through the bivector form
    :math:`K = 4 \\mathrm{tr}(M^2)`, where :math:`M^{A}{}_{B} = R^{ab}{}_{cd}`
    and :math:`A=(a<b)`, :math:`B=(c<d)`. This uses the antisymmetry of the
    Riemann tensor in each index pair and needs far fewer products than the
    full contraction over four indices (the equality is also checked in the
    unit tests). Each entry of :math:`M` is factored before the products are
    formed, which keeps the intermediate expressions compact.
    """
    pairs = list(combinations(range(dims), 2))
    mat = [
        [
            sympy.factor(
                sum(ginv[b, e] * riemann_ulll[a, e, c, d] for e in range(dims))
            )
            for (c, d) in pairs
        ]
        for (a, b) in pairs
    ]
    size = len(pairs)
    return 4 * sum(mat[i][j] * mat[j][i] for i in range(size) for j in range(size))


def _mixed_ricci(ricci_ll, ginv, dims):
    """Computes :math:`R^a{}_b = g^{ac}R_{cb}` as a nested list."""
    return [
        [sum(ginv[a, c] * ricci_ll[c, b] for c in range(dims)) for b in range(dims)]
        for a in range(dims)
    ]


class CurvatureInvariants:
    """
    Provides a cached evaluation of the curvature invariants.

    Intermediate results (Riemann tensor, Ricci tensor, raw contractions) are
    computed first and reused, so requesting several invariants of the same
    metric does not repeat work.

    The invariants are exposed through the properties ``kretschmann``,
    ``ricci_squared``, ``weyl_squared``, and ``euler_density``.

    Attributes
    ----------
    metric : ~einsteinpy.symbolic.metric.MetricTensor
        Metric the invariants refer to.
    dims : int
        Dimension of the space-time.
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
            This option only affects the final invariant expressions. The
            Riemann and Ricci tensors are still simplified when they are built,
            so ``False`` does not avoid that simplification cost.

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
        if dims == 3:
            return sympy.S.Zero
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

    _name: str = "ScalarInvariant"
    _key: str | None = None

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


# Helper functions for WeylSquared
def _raise_pair(tensor_llll, ginv, indices, dims):
    """
    One component of ``T^{ab}_{cd} = g^{ae} g^{bf} T_{efcd}``, for
    ``indices = (a, b, c, d)``.
    """
    a, b, c, d = indices
    return sum(
        ginv[a, e] * ginv[b, f] * tensor_llll[e, f, c, d]
        for e in range(dims)
        for f in range(dims)
    )


def _pair_exchange_trace(components):
    """
    ``sum T^{ab}_{cd} T^{cd}_{ab}`` over a dict of components keyed by ``(a, b, c, d)``.
    Components missing from the dict are zero.
    """
    return sum(
        value * components[(c, d, a, b)]
        for (a, b, c, d), value in components.items()
        if (c, d, a, b) in components
    )


def _squared_norm(tensor_llll, ginv, dims):
    """Unsimplified ``T_{abcd} T^{abcd}`` of a tensor with the Riemann index symmetries."""
    components = {}
    for indices in product(range(dims), repeat=4):
        value = _raise_pair(tensor_llll, ginv, indices, dims)
        if value != 0:
            components[indices] = value
    return _pair_exchange_trace(components)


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
        total = _squared_norm(weyl.tensor(), _inverse_metric(parent_metric), weyl.dims)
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
