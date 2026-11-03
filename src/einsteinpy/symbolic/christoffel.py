import warnings

import numpy as np
import sympy

from einsteinpy.symbolic.helpers import _change_name
from einsteinpy.symbolic.tensor import BaseRelativityTensor, _change_config


class ChristoffelSymbols(BaseRelativityTensor):
    """
    Class for defining Christoffel symbols (Levi-Civita connection coefficients).

    Note that Christoffel symbols are not tensors: they do not transform
    homogeneously under general coordinate transformations. Use :meth:`array`
    to access the underlying SymPy array.
    """

    def __init__(
        self, arr, syms, config="ull", parent_metric=None, name="ChristoffelSymbols"
    ):
        """
        Constructor and Initializer

        Parameters
        ----------
        arr : ~sympy.tensor.array.dense_ndim_array.ImmutableDenseNDimArray or list
            Sympy Array or multi-dimensional list containing Sympy Expressions
        syms : tuple or list
            Tuple of crucial symbols denoting time-axis, 1st, 2nd, and 3rd axis (t,x1,x2,x3)
        config : str
            Configuration of contravariant and covariant indices in tensor. 'u' for upper and 'l' for lower indices. Defaults to 'ull'.
        parent_metric : ~einsteinpy.symbolic.metric.MetricTensor
            Metric Tensor from which Christoffel symbol is calculated. Defaults to None.
        name : str
            Name of the Christoffel symbols object. Defaults to "ChristoffelSymbols".

        Raises
        ------
        TypeError
            Raised when arr is not a list or sympy Array
        TypeError
            syms is not a list or tuple
        ValueError
            config has more or less than 3 indices

        """
        super(ChristoffelSymbols, self).__init__(
            arr=arr, syms=syms, config=config, parent_metric=parent_metric, name=name
        )
        self._order = 3
        if not len(self.config) == self._order:
            raise ValueError("config should be of length {}".format(self._order))

    def __str__(self):
        """
        Returns a String with a readable representation of the object of class ChristoffelSymbols

        """
        representation = self.name if self.name is not None else self.__class__.__name__
        representation += "\n"
        representation += self.arr.__str__()
        return representation

    def tensor(self):
        """
        Returns the sympy Array.

        .. deprecated::
            Christoffel symbols are not tensors. Use :meth:`array` instead;
            ``ChristoffelSymbols.tensor()`` will be removed in release 0.6.0.

        Returns
        -------
        ~sympy.tensor.array.dense_ndim_array.ImmutableDenseNDimArray
            Sympy Array object

        """
        warnings.warn(
            "Christoffel symbols are not tensors; use `array()` instead of `tensor()`. "
            "`ChristoffelSymbols.tensor()` will be removed in release 0.6.0.",
            DeprecationWarning,
            stacklevel=2,
        )
        return self.array()

    @classmethod
    def from_metric(cls, metric):
        """
        Get Christoffel symbols calculated from a metric tensor

        Parameters
        ----------
        metric : ~einsteinpy.symbolic.metric.MetricTensor
            Space-time Metric from which Christoffel Symbols are to be calculated

        """
        dims = metric.dims
        tmplist = np.zeros((dims, dims, dims), dtype=int).tolist()
        mat, syms = metric.lower_config().tensor(), metric.symbols()
        matinv = sympy.Matrix(mat.tolist()).inv()
        for t in range(dims**3):
            # i,j,k each goes from 0 to (dims-1)
            # hack for codeclimate. Could be done with 3 nested for loops
            k = t % dims
            j = (int(t / dims)) % (dims)
            i = (int(t / (dims**2))) % (dims)
            if k <= j:
                tmpvar = 0
                for n in range(dims):
                    tmpvar += (matinv[i, n] / 2) * (
                        sympy.diff(mat[n, j], syms[k])
                        + sympy.diff(mat[n, k], syms[j])
                        - sympy.diff(mat[j, k], syms[n])
                    )
                tmplist[i][j][k] = tmplist[i][k][j] = tmpvar
        return cls(tmplist, syms, config="ull", parent_metric=metric)

    def change_config(self, newconfig="lll", metric=None):
        """
        Changes the index configuration(contravariant/covariant)

        Parameters
        ----------
        newconfig : str
            Specify the new configuration. Defaults to 'lll'
        metric : ~einsteinpy.symbolic.metric.MetricTensor or None
            Parent metric tensor for changing indices.
            Already assumes the value of the metric tensor from which it was initialized if passed with None.
            Compulsory if not initialized with 'from_metric'. Defaults to None.

        Returns
        -------
        ~einsteinpy.symbolic.christoffel.ChristoffelSymbols
            New ChristoffelSymbols object with the requested index configuration. Defaults to 'lll'

        Raises
        ------
        Exception
            Raised when a parent metric could not be found.

        """
        if metric is None:
            metric = self._parent_metric
        if metric is None:
            raise Exception("Parent Metric not found, can't do configuration change")
        new_tensor = _change_config(self, metric, newconfig)
        new_obj = ChristoffelSymbols(
            new_tensor,
            self.syms,
            config=newconfig,
            parent_metric=metric,
            name=_change_name(self.name, context="__" + newconfig),
        )
        return new_obj

    def lorentz_transform(self, transformation_matrix):
        """
        Performs a Lorentz transform on the tensor.

        Christoffel symbols are not tensors under general coordinate changes,
        but the extra term in their transformation law contains
        :math:`\\partial^2 x'^{\\mu} / \\partial x^{\\nu} \\partial x^{\\rho}`,
        which vanishes for a constant matrix. So they transform like a
        :math:`(1, 2)` tensor under a Lorentz transform.

        Parameters
        ----------
            transformation_matrix : ~sympy.tensor.array.dense_ndim_array.ImmutableDenseNDimArray or list
                Sympy Array or multi-dimensional list containing Sympy Expressions

        Returns
        -------
            ~einsteinpy.symbolic.christoffel.ChristoffelSymbols
                lorentz transformed tensor

        """
        t = super(ChristoffelSymbols, self).lorentz_transform(transformation_matrix)
        return ChristoffelSymbols(
            t.tensor(),
            syms=self.syms,
            config=self._config,
            parent_metric=t.parent_metric,
            name=_change_name(self.name, context="__lt"),
        )
