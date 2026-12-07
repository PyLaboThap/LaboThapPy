Publications
============

This page lists the studies that use LaboThApPy, grouped by application. The
authors of a study that uses the library can add it to the list, as described
in the last section of this page.


The library
-----------

.. bibliography::
   :list: bullet
   :filter: keywords % "software"


Heat exchangers
---------------

.. bibliography::
   :list: bullet
   :filter: keywords % "heat-exchangers"


Energy storage
--------------

.. bibliography::
   :list: bullet
   :filter: keywords % "storage"


Heat pumps
----------

.. bibliography::
   :list: bullet
   :filter: keywords % "heat-pumps"


.. _add-publication:

Adding a publication
--------------------

A study is added through a pull request that adds its BibTeX entry to
``docs/source/research/publications.bib``. The entry needs a ``keywords`` field
that names its section on this page (``heat-exchangers``, ``storage`` or
``heat-pumps``). Authors who do not use Git can instead open an issue on
`GitHub <https://github.com/PyLaboThap/LaboThapPy/issues>`_ with the reference
and its DOI. Citing the library in the paper itself, as described in
:doc:`citing`, also helps other researchers find the studies that use it.
