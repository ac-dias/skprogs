**************
SkProgs manual
**************

SkProgs generates the electronic part of Slater-Koster (SK) files for DFTB:
``slateratom`` (atomic calculations), ``sktwocnt`` (two-center integrals) and
the ``sktools`` scripts, mainly the driver ``skgen``.

`installation.rst <installation.rst>`_
  Requirements, ``install.sh`` (conda env, system tools, MPI, environment
  modules), CMake by hand, build options, testing, troubleshooting.

`usage.rst <usage.rst>`_
  The programs, a quick start, ``skgen`` options, the ``skdef.hsd`` input,
  the low-level inputs of ``slateratom`` and ``sktwocnt``, and how to run
  ``sktwocnt`` in parallel (OpenMP, MPI) with example timings.

`skprogs-manual.pdf <skprogs-manual.pdf>`_
  Both guides as one PDF. LaTeX sources: ``skprogs-manual.tex`` (title page,
  preamble) with ``installation.tex`` and ``usage.tex``, converted from the
  ``.rst`` files with pandoc and edited; when you change a guide, change the
  ``.rst`` and the ``.tex`` and rebuild with ``latexmk -pdf skprogs-manual.tex``.

Examples of ``skdef.hsd`` files are in the ``examples/`` folder of the source
tree.
