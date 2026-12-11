*********************
SkProgs installation
*********************

This guide explains how to build and install SkProgs (``slateratom``,
``sktwocnt`` and the ``sktools`` Python scripts such as ``skgen``) on a
workstation or a cluster, with or without parallelisation. How to run the
programs is described in `usage.rst <usage.rst>`_.

.. contents::
   :local:
   :depth: 2


Requirements
============

* A Fortran 2003 compiler (tested: gfortran; Intel ``ifx`` (the CI, and 2022.2
  locally); NVIDIA ``nvfortran`` 24.11, also with MPI, see `NVIDIA HPC
  compilers`_) and a C compiler.
* CMake >= 3.16 and ``make``.
* LAPACK/BLAS (e.g. OpenBLAS or MKL).
* libXC **6 or 7** with the Fortran 2003 interface (``libxcf03``). Fortran
  module files only work with the compiler (and version) that built them, so
  libXC must come from the same compiler as SkProgs: take both from the same
  conda environment, or build libXC yourself (see `libXC from source`_).
* Python 3 with ``numpy`` and ``scipy`` (for ``skgen`` and the other scripts).
* ``fypp`` (Fortran preprocessor; fetched by pip/conda, see below).
* Optional, for MPI: an MPI library with Fortran bindings built by the same
  compiler (OpenMPI or MPICH). MpiFx is downloaded during the build if it is
  not installed.
* Optional: OpenMP is part of gfortran, ``ifx`` and ``nvfortran``; nothing to install.


Option 1: ``install.sh`` (recommended for this fork)
=====================================================

``install.sh`` in the top folder configures, builds, tests the result and
installs everything into one folder per version. ``skgen`` and the other
scripts get launchers that work without ``PYTHONPATH``. On machines with
environment modules (Environment Modules or Lmod) it also writes a modulefile.

Typical uses::

  ./install.sh --create-env                # new conda env "skprogs" (conda-forge)
  ./install.sh --conda-env myenv           # dependencies from an existing conda env
  ./install.sh --no-conda                  # system compilers and libraries
  ./install.sh --conda-env myenv --mpi     # also MPI (mpifort from the env)
  ./install.sh --create-env --mpi --into-env   # env "skprogs-mpi" with skprogs inside
  ./install.sh --prefix /opt/programs/skprogs/VERSION \
               --modulefiles /usr/share/modules/modulefiles

Then::

  module load skprogs/VERSION                     # if a modulefile was written
  source PREFIX/bin/skprogs-activate.sh           # otherwise

Options:

========================  ==================================================================
``--prefix DIR``          install folder (default ``$HOME/opt/skprogs/<version>``)
``--conda-env NAME``      take compilers, libXC, LAPACK and Python from this conda env
                          (a name or a path)
``--create-env [NAME]``   create that env first (default name ``skprogs``, or
                          ``skprogs-mpi`` with ``--mpi``, which also gets ``openmpi``)
``--into-env``            install into the conda env itself (prefix = the env, no
                          modulefile): ``conda activate`` is then enough
``--no-conda``            ignore any active conda env; use the system tools
``--mpi``                 build with MPI (``-DWITH_MPI=TRUE``); the Fortran compiler
                          defaults to ``mpifort``/``mpif90``
``--no-openmp``           build without OpenMP (``-DWITH_OMP=FALSE``)
``--modulefiles DIR``     where to write the modulefile (default ``$HOME/modulefiles``)
``--module-name NAME``    module name (default ``skprogs``)
``--no-module``           do not write a modulefile
``--version STR``         version string (default: from ``git describe``)
``--build-dir DIR``       CMake build folder (default ``_build_install``)
``--jobs N``              parallel build jobs (default: all hardware threads)
========================  ==================================================================

``FC``, ``CC`` and ``PYTHON`` in the environment override the compilers and the
Python interpreter that are found automatically. The installed folder holds a
``VERSION`` file with the source commit, compiler and parallel options.

Using an MPI from a module
--------------------------

The MPI compiler wrapper, libXC and SkProgs must share one compiler. If your
cluster provides MPI as a module, load it together with a libXC built by the
same compiler, then::

  module load openmpi            # example
  FC=mpifort ./install.sh --no-conda --mpi

If the MPI module was built by another compiler version than the libXC you
have, CMake stops with errors about module files (``*.mod``) "created by a
different version of GNU Fortran". The simplest fix is a conda env where all
three come from conda-forge, which ``install.sh`` creates::

  ./install.sh --create-env --mpi --into-env
  conda activate skprogs-mpi
  OMP_NUM_THREADS=4 mpirun -np 2 sktwocnt     # in a folder with sktwocnt.in

An MPI build started without ``mpirun`` spends about 2 s starting Open MPI; for
many short runs on one node keep an OpenMP-only build as well (see the
parallelisation section of `usage.rst <usage.rst>`_).


Option 2: CMake by hand
=======================

::

  FC=gfortran cmake -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_INSTALL_PREFIX=$HOME/opt/skprogs -B _build .
  cmake --build _build -- -j
  cmake --install _build

If libXC is in a non-standard place, point CMake to it with
``CMAKE_PREFIX_PATH`` (libXC built with CMake) or ``PKG_CONFIG_PATH`` (built
with autotools)::

  CMAKE_PREFIX_PATH=/path/to/libxc FC=gfortran cmake [...]

Build options:

=====================  ===========  ================================================
``WITH_OMP``           ``TRUE``     OpenMP threads in ``sktwocnt``
``WITH_MPI``           ``FALSE``    MPI ranks in ``sktwocnt`` (use the MPI wrapper,
                                    e.g. ``FC=mpifort``)
``TEST_MPI_PROCS``     ``1``        MPI ranks used by ``ctest``
``TEST_OMP_THREADS``   ``2``        OpenMP threads per process used by ``ctest``
                                    (set as ``OMP_NUM_THREADS`` for each test)
``CMAKE_BUILD_TYPE``   ``Release``  ``Release``, ``RelWithDebInfo`` or ``Debug``
``TOOLCHAIN``          auto         ``gnu``, ``intel``, ... (``sys/*.cmake``);
                                    auto: chosen from the compiler
=====================  ===========  ================================================

Example, MPI + OpenMP::

  FC=mpifort cmake -DWITH_MPI=TRUE -DWITH_OMP=TRUE -DCMAKE_BUILD_TYPE=Release -B _build .

``cmake --install`` installs ``sktools`` with pip. The current ``sktools``
uses the ``hatchling`` build backend; if pip cannot get it (offline machines),
use ``install.sh``, which copies the package instead.

Option 3: conda package (upstream release)
==========================================

The upstream release (without the changes of this fork) is on conda-forge::

  conda create -n skprogs -c conda-forge skprogs skprogs-python


Testing
=======

The regression tests must run inside the source tree (e.g. a build folder
``_build`` or ``t_build`` in the top folder)::

  cd _build
  ctest -j 4                            # TEST_OMP_THREADS threads per test
  ctest                                 # MPI build: TEST_MPI_PROCS ranks each

``ctest`` sets ``OMP_NUM_THREADS`` to ``TEST_OMP_THREADS`` (default 2) for
every test, whatever your shell exports; change it with e.g.
``cmake -B _build -DTEST_OMP_THREADS=4 .``. Keep ``ctest -j`` times
``TEST_MPI_PROCS`` times ``TEST_OMP_THREADS`` within the number of cores.

The test driver imports ``sktools`` with the configured Python. If another,
older ``sktools`` is installed in that Python (e.g. in a conda env on your
``PATH``), the tests can fail while reading SK-files (``IndexError``): configure
with a Python that has no ``sktools`` installed, or use
``-DPython3_EXECUTABLE=...``.


libXC from source
=================

::

  git clone https://gitlab.com/libxc/libxc.git && cd libxc && git checkout 6.2.2
  FC=gfortran CC=gcc cmake -DENABLE_FORTRAN=True -DCMAKE_INSTALL_PREFIX=$HOME/opt/libxc \
      -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -B _build .
  cmake --build _build -- -j && cmake --install _build

``-DCMAKE_POLICY_VERSION_MINIMUM=3.5`` is needed with CMake 4, which rejects the
old ``cmake_minimum_required`` of libXC 6.


NVIDIA HPC compilers
====================

``nvfortran`` (NVHPC 24.11, tested on x86_64 with OpenMP) builds all programs,
passes ``ctest`` and gives the same tables as gfortran up to 1e-12 (identical
for any number of threads). It uses the ``generic`` toolchain file. libXC must
be built by ``nvc``/``nvfortran`` as well, and the ``sktwocnt`` region over the
distances keeps one integrator per thread because nvfortran 24.11 cannot
compile a ``firstprivate`` derived type (internal compiler error). Example,
with a build folder inside the sources (``ctest`` needs it) and NVHPC's BLAS::

  module load nvhpc-nompi/24.11
  git clone https://gitlab.com/libxc/libxc.git && cd libxc && git checkout 6.2.2
  CC=nvc FC=nvfortran cmake -B _build -DENABLE_FORTRAN=ON -DBUILD_TESTING=OFF \
      -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_INSTALL_PREFIX=$HOME/opt/libxc-nv
  cmake --build _build -j && cmake --install _build
  cd ..
  L=$NVHPC_ROOT/compilers/lib      # set by the module (/opt/nvidia/hpc_sdk/Linux_x86_64/24.11)
  CC=nvc FC=nvfortran CMAKE_PREFIX_PATH=$HOME/opt/libxc-nv cmake -B t_build_nv \
      -DCMAKE_BUILD_TYPE=Release -DBLAS_LIBRARY=$L/libblas.so -DLAPACK_LIBRARY=$L/liblapack.so
  cmake --build t_build_nv -j && (cd t_build_nv && ctest)

MPI works as well: load ``nvhpc/24.11`` (not ``nvhpc-nompi``; it brings NVHPC's
OpenMPI and ``mpifort``), use ``FC=mpifort`` and ``-DWITH_MPI=ON`` (MpiFx is
fetched by CMake). Tested on one node with ``UCX_TLS=self,sm``: ``ctest`` with
``-DTEST_MPI_PROCS=2`` passes, and the tables are identical for 2x3, 1x12 and
4x2 ranks x threads.

GPU offload was evaluated and dropped: the tables need double precision, which
consumer GPUs compute far slower than a multicore CPU.


After installing
================

* Check: ``sktwocnt`` prints ``OpenMP threads: <n>`` at start (OpenMP builds).
* Set ``OMP_NUM_THREADS`` in your job scripts (see the parallelisation section
  of `usage.rst <usage.rst>`_). A shell profile that exports
  ``OMP_NUM_THREADS=1`` makes ``sktwocnt`` serial.
* dftb_sk_gen: ``dftb-sk-gen config set skprogs.bin_dir PREFIX/bin``.


Troubleshooting
===============

``... .mod ... created by a different version of GNU Fortran``
  libXC, MPI and SkProgs were built by different compilers. Use one conda env
  (see `Using an MPI from a module`_) or rebuild libXC.

``SkProgs requires libXC version >=6.0.0``
  Install libXC 6 or 7 with the Fortran interface.

``sktwocnt`` uses one core only
  ``OMP_NUM_THREADS=1`` is set (look in ``~/.bashrc``), or the build has
  ``WITH_OMP=FALSE`` (no ``OpenMP threads`` line in the output).

MPI run hangs or refuses ranks
  OpenMPI refuses more ranks than cores unless ``--oversubscribe`` is given;
  with ranks × threads, keep the product at or below the number of physical
  cores.
