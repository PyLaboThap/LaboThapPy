.. rst-class:: home-title

LaboThApPy
==========

.. image:: _static/logo/labothappy-horizontal.svg
   :class: only-light home-logo
   :alt: LaboThApPy

.. image:: _static/logo/labothappy-horizontal-dark.svg
   :class: only-dark home-logo
   :alt: LaboThApPy

.. rst-class:: home-lead

   An open-source tool for advanced thermodynamic cycle simulation, designed for
   researchers and engineers.

.. code-block:: bash

   pip install labothappy

LaboThApPy is a Python library of steady-state models of thermodynamic
components, such as compressors, expanders, pumps and heat exchangers, together
with solvers that assemble these components into complete cycles, such as
organic Rankine cycles and heat pumps. Each component is available in several
models, from a constant efficiency to semi-empirical models, which combine
physical equations with parameters fitted on measurements. Because all models
of a component share the same inputs and outputs, a detailed model can replace
a simple one in a cycle without any change to the rest of the cycle.


What you will find
------------------

.. grid:: 1 2 2 3
   :gutter: 3

   .. grid-item-card:: Components
      :link: models/index
      :link-type: doc

      About thirty models of compressors, expanders, pumps, heat exchangers,
      valves, tanks, pipes, thermal storage and solar collectors, each with its
      assumptions and sources.

   .. grid-item-card:: Cycles
      :link: cycles
      :link-type: ref

      Two solvers that connect components into a cycle and iterate until the
      state at the end of the loop matches the state at its start.

   .. grid-item-card:: Correlations and sizing
      :link: correlations-and-sizing
      :link-type: ref

      Correlations for heat transfer, pressure drop and losses, and routines
      that size heat exchangers and turbomachines before they are simulated.

   .. grid-item-card:: Tutorials
      :link: getting_started/tutorials
      :link-type: doc

      Examples that introduce the library step by step, starting from a single
      component.

   .. grid-item-card:: Publications
      :link: research/publications
      :link-type: doc

      Studies that use LaboThApPy, grouped by application, and the procedure
      to add a new one.

   .. grid-item-card:: How to cite
      :link: research/citing
      :link-type: doc

      The reference paper of the library and the archived version of each
      release.


A first model
-------------

The following example computes the outlet state of a compressor with a
constant isentropic efficiency of 0.8, which compresses R1233zd(E) from
3.19 bar to 6.06 bar:

.. code-block:: python

   from labothappy.component.compressor.compressor_csteff import CompressorCstEff

   cp = CompressorCstEff()
   cp.set_inputs(P_su=3.19e5, T_su=331.0, P_ex=6.06e5, fluid="R1233ZDE", m_dot=0.1)
   cp.set_parameters(eta_is=0.8)
   cp.solve()

   cp.ex.T      # outlet temperature: 354.3 K
   cp.W.W_dot   # shaft power: 1537 W

All components are used through the same sequence of calls. The inlet state
and the parameters are set first, the model is then solved, and the results are
read on the outlet connectors. The :doc:`user_guide/concepts` page describes
this sequence in detail.


Why LaboThApPy
--------------

The name joins LaboThAp, the Laboratoire de Thermodynamique Appliquée (Applied
Thermodynamics Laboratory) of the University of Liège, and Py, for Python. The
library grew out of a problem that researchers of this laboratory met
repeatedly. For each new study, identical or similar models of components were
written again in a different software or code, and some models were lost when
the researchers who had written them left. LaboThApPy gathers these models in
a single Python library with a common structure, so that a model validated in
one study remains available, documented and ready to run in the next.

.. rst-class:: home-footer

   LaboThApPy is developed at the Laboratoire de Thermodynamique Appliquée of
   the University of Liège, with contributions from UCLouvain and UMONS, and is
   released under the :doc:`Apache 2.0 license <project/license>`.


.. toctree::
   :hidden:
   :caption: Getting started

   getting_started/installation
   getting_started/tutorials

.. toctree::
   :hidden:
   :caption: User guide

   user_guide/concepts

.. toctree::
   :hidden:
   :caption: Model library

   Overview <models/index>

.. toctree::
   :hidden:
   :caption: Reference

   reference/bibliography

.. toctree::
   :hidden:
   :caption: Research

   research/publications
   research/citing

.. toctree::
   :hidden:
   :caption: Project

   project/contributing
   project/changelog
   project/authors
   project/license
