All Available Metrics
=====================

All the currently available pre-defined metrics are listed here.



Minkowski Space-Time
--------------------

.. automodule:: einsteinpy.symbolic.predefined.minkowski
    :members:


Vacuum Solutions
----------------

.. automodule:: einsteinpy.symbolic.predefined.vacuum_solutions
    :members:


De Sitter and Anti De Sitter
----------------------------

This module contains pre-defined functions to obtain instances of 
various forms of Anti-De-Sitter and De-Sitter space-times. 

.. automodule:: einsteinpy.symbolic.predefined.de_sitter
    :members:


C-Metric
--------

.. automodule:: einsteinpy.symbolic.predefined.cmetric
    :members:


Godel
-----

.. automodule:: einsteinpy.symbolic.predefined.godel
    :members:


Davidson
--------

.. automodule:: einsteinpy.symbolic.predefined.davidson
    :members:


Bessel Gravitational Wave
-------------------------

.. automodule:: einsteinpy.symbolic.predefined.bessel_gravitational_wave
    :members:


Plane-fronted Wave with Parallel Rays (pp-wave)
-----------------------------------------------

.. automodule:: einsteinpy.symbolic.predefined.pp_wave
    :members:

An exact null geodesic
~~~~~~~~~~~~~~~~~~~~~~

Choose a linearly polarised vacuum wave with :math:`H=x^2-y^2`.
The two transverse directions have opposite tidal accelerations.

.. code-block:: python

    from einsteinpy.symbolic import ChristoffelSymbols, PPWave, RicciTensor

    wave = PPWave(lambda u, x, y: x**2 - y**2)
    gamma = ChristoffelSymbols.from_metric(wave).array()
    ricci = RicciTensor.from_metric(wave).tensor()

Here :math:`R_{ab}=0`, but :math:`\Gamma^x_{uu}=-x` and
:math:`\Gamma^y_{uu}=y`. Take :math:`u` as affine parameter and write
primes for derivatives with respect to it. Then :math:`x''=x` and
:math:`y''=-y`. For a null geodesic, the remaining coordinate satisfies
:math:`2v'=x'^2+y'^2+x^2-y^2`. Starting at :math:`(u,v,x,y)=(0,0,1,1)`
with zero transverse velocity gives

.. math::

    x=\cosh u,\qquad y=\cos u,\qquad
    v=\frac{\sinh(2u)-\sin(2u)}{4}.


Barriola Vilekin
----------------

.. automodule:: einsteinpy.symbolic.predefined.barriola_vilenkin
    :members:


Bertotti Kasner
---------------

.. automodule:: einsteinpy.symbolic.predefined.bertotti_kasner
    :members:


Ernst
-----

.. automodule:: einsteinpy.symbolic.predefined.ernst
    :members:


Janis Newman Winicour
---------------------

.. automodule:: einsteinpy.symbolic.predefined.janis_newman_winicour
    :members: