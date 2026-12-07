Pipes
=====

The pipe models compute the pressure drop of a fluid that flows through a pipe
and the mass of fluid that the pipe contains, which is called its charge. They
take the inlet state, the mass flow rate and the geometry, and they neglect the
heat exchanged with the surroundings, so that the outlet enthalpy equals the
inlet enthalpy. Each model covers single-phase flows and two-phase flows, in
which liquid and vapour flow together.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Model
     - What it represents
     - What it needs
   * - :doc:`straight_pipe`
     - A straight pipe of circular cross-section, horizontal or inclined
     - Diameter, length, roughness, inclination
   * - :doc:`curved_elbow`
     - A bend of constant diameter
     - Diameter, bend angle, radius of curvature
   * - ``Pipe`` (below)
     - A line made of straight sections and bends in series
     - The geometry of each segment

Both segment models evaluate the fluid properties at the inlet of the segment.
A long line, or a line in which the pressure drop is large compared with the
pressure, is therefore better described as a chain of short segments, which
the class ``Pipe`` builds and solves.

.. toctree::
   :maxdepth: 1

   straight_pipe
   curved_elbow


Lines made of several segments
------------------------------

``Pipe`` chains straight sections and bends. The segments are added in the
order of the flow, with ``add_straight`` and ``add_curved_elbow``, which take
the parameters of :doc:`straight_pipe` and :doc:`curved_elbow`. ``solve``
creates one ``StraightPipe`` or ``CurvedElbow`` per segment, gives each
segment the outlet state of the previous one as its inlet state, and solves
the segments in turn. The outlet state of the line and its charge follow from
the sums over the :math:`N` segments:

.. math::

   \Delta P = \sum_{k=1}^{N} \Delta P_k

   m_{ch} = \sum_{k=1}^{N} m_{ch,k}

   P_{ex} = P_{su} - \Delta P, \qquad h_{ex} = h_{su}

where :math:`\Delta P_k` and :math:`m_{ch,k}` are the pressure drop and the
charge of segment :math:`k`, :math:`P_{su}` and :math:`h_{su}` the pressure
and the specific enthalpy at the inlet of the line, and :math:`P_{ex}` and
:math:`h_{ex}` those at its outlet.

.. list-table::
   :header-rows: 1
   :widths: 30 52 18

   * - Name
     - Meaning
     - Unit
   * - **Inputs**
     -
     -
   * - ``fluid``
     - working fluid, by its CoolProp name
     - –
   * - ``P_su``
     - inlet pressure
     - Pa
   * - ``T_su`` or ``h_su``
     - inlet temperature, or inlet specific enthalpy
     - K or J/kg
   * - ``m_dot``
     - mass flow rate
     - kg/s
   * - **Segments**
     -
     -
   * - ``add_straight(D, L, K=0.0, theta=0.0, two_phase_correlation="Friedel", one_phase_correlation="Churchill", void_fraction_model="Zivi")``
     - adds a straight section, with the parameters of :doc:`straight_pipe`
     - –
   * - ``add_curved_elbow(D, delta, R0)``
     - adds a bend, with the parameters of :doc:`curved_elbow`; the bend is
       smooth, because this method takes no roughness
     - –
   * - **Outputs**
     -
     -
   * - ``ex``
     - outlet state
     - SI
   * - ``dP_total``
     - pressure drop of the line, :math:`\Delta P`
     - Pa
   * - ``charge``
     - mass of fluid in the line, :math:`m_{ch}`
     - kg
   * - ``components``
     - list of the solved segments, in the order of the flow
     - –

Both ``add_`` methods return the ``Pipe`` itself, so that the calls can be
chained. In the current version, ``print_results`` stops with an
``AttributeError``; the results are read from the attributes listed above.

The following example sends 0.1 kg/s of water at 3 bar and 300 K through a
horizontal section of 1 m, a 90° bend and a vertical section of 1 m in which
the water flows upwards, all of 10 mm inner diameter:

.. code-block:: python

   from labothappy.component.pipe.pipe import Pipe

   pipe = Pipe()
   pipe.add_straight(D=0.01, L=1.0)
   pipe.add_curved_elbow(D=0.01, delta=90, R0=0.02)
   pipe.add_straight(D=0.01, L=1.0, theta=90)
   pipe.set_inputs(fluid="Water", P_su=3e5, T_su=300.0, m_dot=0.1)
   pipe.solve()

   [seg.dP for seg in pipe.components]   # 2265, 119, 12042 Pa
   pipe.dP_total                         # 14427 Pa
   pipe.charge                           # 0.159 kg

The vertical section loses 9777 Pa more than the horizontal one, because the
water must also be lifted by 1 m. The file
``labothappy/component/examples/pipe/pipe_example.py`` gives another example,
with water and with R410A.

.. autoclass:: labothappy.component.pipe.pipe.Pipe
