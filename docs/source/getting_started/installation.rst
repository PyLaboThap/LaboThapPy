Installation
============

LaboThApPy requires Python 3.10 or later. Its installation also installs
NumPy, SciPy, pandas and CoolProp, the library that computes the properties of
the fluids.


From PyPI
---------

The library is published on PyPI, the Python package index, under the name
``labothappy``:

.. code-block:: bash

   pip install labothappy matplotlib

Matplotlib, which draws the temperature-entropy diagrams of the components, is
not yet installed with the library and must therefore be added to the command.
Package names on PyPI do not depend on case, so ``pip install LaboThapPy``
installs the same package.

.. note::

   The version currently on PyPI (0.1.0, November 2024) predates most of the
   models described in this documentation. Until the next release, the current
   version can be installed from GitHub:

   .. code-block:: bash

      pip install git+https://github.com/PyLaboThap/LaboThapPy.git matplotlib


From the source code
--------------------

Contributors install the library from a copy of the repository, in editable
mode, so that their changes to the source code take effect without a new
installation:

.. code-block:: bash

   git clone https://github.com/PyLaboThap/LaboThapPy.git
   cd LaboThapPy
   pip install -e . matplotlib

The page :doc:`../project/contributing` describes how to propose a change.


Checking the installation
-------------------------

The following session computes the outlet temperature of a compressor. If it
prints 354.3, the library and CoolProp are installed correctly.

.. code-block:: python

   >>> from labothappy.component.compressor.compressor_csteff import CompressorCstEff
   >>> cp = CompressorCstEff()
   >>> cp.set_inputs(P_su=3.19e5, T_su=331.0, P_ex=6.06e5, fluid="R1233ZDE", m_dot=0.1)
   >>> cp.set_parameters(eta_is=0.8)
   >>> cp.solve()
   >>> round(cp.ex.T, 1)
   354.3

The :doc:`tutorials` then introduce the library step by step.
