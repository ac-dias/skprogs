*******
SkProgs
*******

Package containing a few programs that are useful in generating Slater-Koster
files for the DFTB-method.

**Manual**: installation and usage are described in `doc/manual
<doc/manual/README.rst>`_ (`installation <doc/manual/installation.rst>`_,
`usage <doc/manual/usage.rst>`_, or the whole manual as a PDF:
`skprogs-manual.pdf <doc/manual/skprogs-manual.pdf>`_).

**NOTE**: This packages comes with a currently rather fragile user interface. It is considered to be neither stable nor
robust. Make sure, you check results as careful as possible. Use at your own
risk!


Changes in this fork (ac-dias/skprogs)
======================================

This fork of `dftbplus/skprogs <https://github.com/dftbplus/skprogs>`_ is used by
`dftb_sk_gen <https://github.com/ac-dias/dftb_sk_gen>`_, which fits the confinement
of the SK tables to DFT band structures and calls ``sktwocnt`` thousands of times.
It is based on the current upstream ``main`` (``0d5edc7``), keeps the upstream
license (LGPL-3.0-or-later) and produces the **same tables** as upstream
(maximum difference 1e-13, i.e. rounding; identical for any number of threads):

* **Faster sktwocnt, serial** (2-4x, depending on the grid):
  ``sktwocnt/lib/gridorbital.f90`` evaluates the cubic interpolation of the
  radial functions with Newton coefficients computed once per grid window
  instead of Neville's scheme on every call, and the interpolation window is
  computed once per point and shared by all radial functions, potentials and
  densities; ``sktwocnt/lib/twocnt.F90`` evaluates the real spherical harmonics
  once per (l, m) and atom for each distance. Bug fix: ``TGridorb2_getValue``
  used ``rmax`` without setting it.

* **OpenMP in sktwocnt** (CMake option ``WITH_OMP``, default on; combines with
  ``WITH_MPI``): the dimer distances of each batch are shared among
  ``OMP_NUM_THREADS`` threads, e.g. Si-Si, Ge-Ge, Mo-S and Mo-Mo (0.02 bohr,
  400x200 points) about 8x faster on 12 cores. Also fixes the cropping of
  enlarged batches (more ranks or threads than distances per bohr), which could
  give a table different from a serial run (row count, false "maximal distance"
  warning, rows written when r0 is already converged). MPI × OpenMP tested
  (OpenMPI, up to 4 ranks × 3 threads): identical tables.

* **Faster skgen and slateratom**: ``skgen sktable -j N`` runs the
  one-center calculations (free atoms, compressions) side by side (Mo-S from
  scratch: 104 s -> 66 s, same SK-files); ``slateratom`` takes factorials from a
  table instead of a loop (about 8% faster), computes the normalization of each
  basis function once per shell in the density and its derivatives instead of
  twice per basis pair (about 1.4x), and reuses ``exp(-(alpha+beta)r)`` for all
  polynomial orders of an exponent pair in the density and the XC matrix, with
  the XC normalizations once per matrix element and one ``cc`` table per
  exponent quadruple in the Coulomb and exchange matrices (about 1.5x more),
  and the powers of r once per point for all basis pairs (about 1.8x more). In
  all: Mo atom 4.5 -> 1.2 s, Mo compression 3.4 -> 1.05 s, Fe atom
  5.9 -> 1.55 s (OpenBLAS); hybrids (Mo, PBE0 / LCY-PBE / CAMY-B3LYP) 1.7-1.9x
  faster than before the last step. The relativistic (ZORA) calculation gets
  the same treatment (all ``exp_int`` powers from one recursion in the Coulomb
  potential; normalizations, exponentials and powers of r once per matrix
  element, pair and point): Mo with ZORA 5.0 -> 1.9 s. Output bit-identical.

* **nvfortran** (NVHPC 24.11) builds all programs and passes ``ctest``: the
  OpenMP region of ``sktwocnt`` keeps one integrator per thread instead of a
  ``firstprivate`` derived type, which nvfortran cannot compile (tables as with
  gfortran up to 1e-12, identical for any number of threads and MPI ranks;
  see the installation guide). Intel ``ifx`` (2022.2, tested locally besides
  the CI) gives identical tables for any number of threads too.

* **Manual** in English: `doc/manual <doc/manual/README.rst>`_
  (installation, programs, ``skdef.hsd``, low-level inputs, parallelisation),
  also as PDF (``skprogs-manual.pdf``, LaTeX sources alongside).

* **CI** repaired (single conda install per job, libXC build with CMake 4;
  ``UCX_TLS=self,sm`` for the MPICH job, whose ``MPI_Init`` aborted on runners
  with an Azure ``mana`` network card). ``ctest`` sets ``OMP_NUM_THREADS`` to
  ``TEST_OMP_THREADS`` (default 2) for every test.

* **install.sh**: builds and installs the package and, on machines with
  environment modules (Environment Modules or Lmod), writes a modulefile for the
  installed version::

    ./install.sh --create-env                     # conda env "skprogs" with all dependencies (conda-forge)
    ./install.sh --conda-env myenv                # dependencies from an existing conda env
    ./install.sh --conda-env myenv --mpi          # MPI + OpenMP (--no-openmp to drop OpenMP)
    ./install.sh --create-env --mpi --into-env    # conda env "skprogs-mpi" with skprogs inside
    ./install.sh --prefix /opt/programs/skprogs/VERSION --modulefiles /usr/share/modules/modulefiles
    module load skprogs/VERSION                   # or: source PREFIX/bin/skprogs-activate.sh

  Default prefix ``$HOME/opt/skprogs/<version>`` (version from ``git describe``),
  modulefiles in ``$HOME/modulefiles``; ``./install.sh --help`` lists all options.
  The CMake workflow below still works as before.


Installation
============

|build status|

Prerequisites
-------------

* Fortran 2003 compliant compiler

* CMake (>= 3.16)

* Python3 (>= 3.2)

* LAPACK/BLAS libraries (or compatible equivalents)

* libXC library with f03 interface (6 or 7), built by the same compiler

* MpiFx (>=1.5, MPI-enabled build only)


Obtaining via Conda
-------------------

The preferred way of obtaining SkProgs is to install it via the conda package
management framework using `Miniconda
<https://docs.conda.io/en/latest/miniconda.html>`_ or `Anaconda
<https://www.anaconda.com/products/individual>`_. Make sure to add/enable the
``conda-forge`` channel in order to be able to access SkProgs::

  conda config --add channels conda-forge
  conda config --set channel_priority strict

We recommend to set up a dedicated conda environment and to use the
`mamba solver <https://mamba.readthedocs.io/>`_ ::

  conda install -n base mamba
  conda create -n skprogs
  conda activate skprogs

to install the latest stable release of SkProgs (Fortran and Python
components)::

  mamba install skprogs skprogs-python


Building from source
--------------------

Follow the usual CMake build workflow:

* Configure the project, specify your compilers (e.g. ``gfortran``),
  the install location (i.e. path stored in ``YOUR_SKPROGS_INSTALL_FOLDER``,
  e.g. ``$HOME/opt/skprogs``) and the build directory (e.g. ``_build``)::

    FC=gfortran cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=YOUR_SKPROGS_INSTALL_FOLDER -B _build .

  OpenMP is enabled by default (``-DWITH_OMP=0`` to disable it). An MPI enabled
  build is obtained by additionally setting ``-DWITH_MPI=1`` (default:
  ``-DWITH_MPI=0``); both can be combined. At the moment only the two-center
  integration code ``sktwocnt`` is parallelized and benefits from multiple
  processors (see `doc/manual/usage.rst <doc/manual/usage.rst>`_, section
  *Parallelisation*).

  If libXC is installed in a non-standard location, you may need to specify
  either the ``CMAKE_PREFIX_PATH`` environment variable (if libXC was built with
  CMake) or the ``PKG_CONFIG_PATH`` environment variable (if libXC was built
  with autotools) in order to guide the library search::

    CMAKE_PREFIX_PATH=YOUR_LIBXC_INSTALL_FOLDER FC=gfortan cmake [...]

    PKG_CONFIG_PATH=FOLDER_WITH_LIBXC_PC_FILES FC=gfortran cmake [...]

* If the configuration was successful, build the code ::

    cmake --build _build -- -j

* After successful build, you should test the code by running ::

    pushd _build
    ctest -j
    popd

  Each test runs ``sktwocnt`` with ``TEST_OMP_THREADS`` OpenMP threads (default
  2, set in ``config.cmake`` or with ``-DTEST_OMP_THREADS=N``), independent of
  the ``OMP_NUM_THREADS`` of your shell.

* If you want to test the MPI enabled binary with more than one MPI-process, you
  should set the ``TEST_MPI_PROCS`` variable in ``config.cmake`` accordingly,
  e.g.::

    set(TEST_MPI_PROCS "2" CACHE STRING "Nr. of processes used for testing")

  The ``TEST_MPI_PROCS`` cache variable can be updated or changed also after the
  compilation by invoking CMake with the appropriate ``-D`` option, e.g.::

    cmake -B _build -DTEST_MPI_PROCS=2 .
    pushd _build; ctest; popd

* If the tests were successful, install the package via ::

    cmake --install _build


Building libXC from source
--------------------------

Follow the usual CMake build workflow:

* Clone the official libXC repository and checkout the latest release tag, e.g.
  ``6.2.2``::

    git clone https://gitlab.com/libxc/libxc.git libxc
    cd libxc/
    git checkout 6.2.2

* Configure the project, specify your compilers (e.g. ``gfortran`` and ``gcc``),
  the install location (i.e. path stored in ``YOUR_LIBXC_INSTALL_FOLDER``, e.g.
  ``$HOME/opt/libxc``) and the build directory (e.g. ``_build``)::

      FC=gfortran CC=gcc cmake -DENABLE_FORTRAN=True -DCMAKE_INSTALL_PREFIX=YOUR_LIBXC_INSTALL_FOLDER -B _build .

* If the configuration was successful, build the code ::

    cmake --build _build -- -j

* After successful build, you should test the code by running ::

    pushd _build
    ctest -j
    popd

* If the tests were successful, install the package via ::

    cmake --install _build


Advanced build configuration
============================

Controlling the toolchain file selection
----------------------------------------

You can override the toolchain file, and select a different provided case,
passing the ``-DTOOLCHAIN`` option with the relevant name, e.g.::

  -DTOOLCHAIN=gnu

or ::

  -DTOOLCHAIN=intel

or by setting the toolchain name in the ``SKPROGS_TOOLCHAIN`` environment
variable. If you want to load an external toolchain file instead of one from the
source tree, you can specify the file path with the ``-DTOOLCHAIN_FILE`` option
::

  -DTOOLCHAIN_FILE=/path/to/myintel.cmake

or with the ``SKPROGS_TOOLCHAIN_FILE`` environment variable.

Similarly, you can also use an alternative build config file instead of
`config.cmake` in the source tree by specifying it with the
``-DBUILD_CONFIG_FILE`` option or by defining the ``SKPROGS_BUILD_CONFIG_FILE``
environment variable.


Generating SK-files
===================

The basic steps of generating the electronic part of the SK-tables are as
follows:

* If you have build SkProgs from source, initialize the necessary environment
  variables by sourceing the ``skprogs-activate.sh`` script (provided you have
  BASH or a compatible shell, otherwise inspect the script and set up the
  environment variables manually)::

    source <SKPROGS_INSTALL_FOLDER>/bin/skprogs-activate.sh

* Then create a file ``skdef.hsd`` containing the definitions for the elements
  and element pairs you wish to create. See the ``examples/`` folder for some
  examples.

* Run the ``skgen`` script to create the SK-tables. For example, in order to
  generate the electronic part of the SK-tables for C, H and O with dummy (zero)
  repulsives added, using 8 OpenMP threads for the two-center integrals, issue ::

    export OMP_NUM_THREADS=8
    skgen -o slateratom -t sktwocnt sktable -d C,H,O C,H,O

  Always set ``OMP_NUM_THREADS``; if it is unset, ``sktwocnt`` uses every
  hardware thread of the machine.

  For an MPI enabled binary, make sure to prepend any required information to
  the two-center binary, e.g.::

    skgen -o slateratom -t "mpirun -np 2 sktwocnt" sktable -d C C |& tee output

  The SK-files will be created in the current folder. See the help (e.g. ``skgen
  -h``) for additional options.

The programs, the ``skdef.hsd`` keywords, the low-level inputs of
``slateratom`` and ``sktwocnt`` and the parallelisation options are described in
`doc/manual/usage.rst <doc/manual/usage.rst>`_.


License
=======

SkProgs is released under the GNU Lesser General Public License.

You can redistribute it and/or modify it under the terms of the GNU Lesser
General Public License as published by the Free Software Foundation, either
version 3 of the License, or (at your option) any later version. See the files
`COPYING <COPYING>`_ and `COPYING.LESSER <COPYING.LESSER>`_ for the detailed
licensing conditions.


.. |build status| image:: https://img.shields.io/github/actions/workflow/status/ac-dias/skprogs/build.yml?branch=main
    :target: https://github.com/ac-dias/skprogs/actions/
