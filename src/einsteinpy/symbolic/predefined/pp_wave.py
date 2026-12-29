from sympy import Expr, Function, SympifyError, symbols, sympify

from einsteinpy.symbolic.metric import MetricTensor


def PPWave(profile=Function("H")):
    r"""
    A pp-wave in Brinkmann coordinates :math:`(u, v, x, y)`.

    The line element in geometric units is

    .. math::

        ds^2 = -2\,du\,dv + H(u,x,y)\,du^2 + dx^2 + dy^2.

    Parameters
    ----------
    profile : callable, optional
        Use the supplied coordinate symbols :math:`u, x, y` to return a scalar
        expression independent of :math:`v`. The default leaves the profile
        as an arbitrary function :math:`H(u,x,y)`.

    Returns
    -------
    ~einsteinpy.symbolic.metric.MetricTensor
        Covariant metric with signature :math:`(-,+,+,+)`.

    Raises
    ------
    TypeError
        If the profile does not return a scalar expression.
    ValueError
        If the profile depends on the coordinate :math:`v`.

    Notes
    -----
    The only potentially nonzero Ricci component is
    :math:`R_{uu}=-(H_{,xx}+H_{,yy})/2`. A harmonic transverse profile
    therefore gives a vacuum wave. See Harte and Drivas,
    `Eqs. (2.1)–(2.4) <https://arxiv.org/pdf/1202.0540#page=4>`_.
    """
    coords = symbols("u v x y")
    u, v, x, y = coords
    value = profile(u, x, y)
    try:
        h = sympify(value, strict=True)
    except SympifyError as exc:
        raise TypeError("The pp-wave profile must return a scalar.") from exc
    if not isinstance(h, Expr) or not h.is_commutative:
        raise TypeError("The pp-wave profile must return a scalar.")
    if v in h.free_symbols:
        raise ValueError("The pp-wave profile must be independent of v.")

    metric = [[h, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    return MetricTensor(metric, coords, "ll", name="PPWaveMetric")
