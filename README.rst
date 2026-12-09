*******
SkProgs
*******

Package containing a few programs that are useful in generating Slater-Koster
files for the DFTB-method.

**NOTE**: This packages comes with minimal documentation and with a currently
rather fragile user interface. It is considered to be neither stable nor
robust. Make sure, you check results as careful as possible. Use at your own
risk!


Changes in this fork (ac-dias/skprogs)
======================================

This fork of `dftbplus/skprogs <https://github.com/dftbplus/skprogs>`_ is used by
`dftb_sk_gen <https://github.com/ac-dias/dftb_sk_gen>`_, which fits the confinement
of the SK tables to DFT band structures and calls ``sktwocnt`` thousands of times.
It keeps the upstream license (LGPL-3.0-or-later) and produces the **same tables**
as upstream revision ``0e4b7bc`` (maximum difference 1e-13, i.e. rounding):

* **Faster sktwocnt** (2-4x, depending on the grid):

  - ``sktwocnt/lib/gridorbital.f90``: the cubic interpolation of the radial
    functions uses Newton coefficients computed once per grid window (Horner
    evaluation) instead of Neville's scheme on every call; the interpolation
    window (``gridorb2_window``) is computed once per point and shared by all
    radial functions, potentials and densities (``getValueWin``).
  - ``sktwocnt/lib/twocnt.f90``: the real spherical harmonics are evaluated once
    per (l, m) and atom for each distance instead of twice per integral.
  - Bug fix: ``TGridorb2_getValue`` used ``rmax`` without setting it (now the
    cutoff ``rcut``).

  Measured (same machine, same input): Si-Si 0.05 bohr grid 25.9 -> 6.7 s;
  Ge-Ge fine grid (0.02 bohr, 40 bohr, 400x200 points) 378 -> 92 s; Mo-Mo, Mo-S,
  S-S and Fe-Fe (0.1 bohr, 150x75 points) ~15 -> ~7 s.

* **NumPy >= 1.24**: ``sktools/src/sktools/taggedfile.py`` used ``np.float`` /
  ``np.int``, removed from NumPy (now ``float`` / ``int``; same behaviour).

* **install.sh**: builds and installs the package and, on machines with
  environment modules (Environment Modules or Lmod), writes a modulefile for the
  installed version::

    ./install.sh --create-env                     # conda env "skprogs" with all dependencies (conda-forge)
    ./install.sh --conda-env myenv                # dependencies from an existing conda env
    ./install.sh --prefix /opt/programs/skprogs/VERSION --modulefiles /usr/share/modules/modulefiles
    module load skprogs/VERSION                   # or: source PREFIX/bin/skprogs-activate.sh

  Default prefix ``$HOME/opt/skprogs/<version>`` (version from ``git describe``),
  modulefiles in ``$HOME/modulefiles``; ``./install.sh --help`` lists all options.
  The CMake workflow below still works as before.


Installing
==========

Prerequisites
-------------

* Fortran 2003 compliant compiler

* CMake (>= 3.16)

* Python3 (>= 3.2)

* LAPACK/BLAS libraries (or compatible equivalents)

* libXC library with f03 interface (tested with version 5.1.7, version 4.x does
  not work due to interface changes in libXC)


Building the code
-----------------

Follow the usual CMake build workflow:

* Configure the project, specify your compiler (e.g. ``gfortran``), the install
  location (e.g. ``$HOME/opt/skprogs``) and the build directory
  (e.g. ``_build``)::

    FC=gfortran cmake -DCMAKE_INSTALL_PREFIX=$HOME/opt/skprogs -B _build .

  If libXC is installed in a non-standard location, you may need to specify
  either the ``CMAKE_PREFIX_PATH`` environment variable (if libXC was built with
  CMake) or the ``PKG_CONFIG_PATH`` environment variable (if libXC was built
  with autotools) in order to guide the library search::

    CMAKE_PREFIX_PATH=YOUR_LIBXC_INSTALL_FOLDER FC=gfortan cmake [...]

    PKG_CONFIG_PATH=FOLDER_WITH_LIBXC_PC_FILES FC=gfortran cmake [...]

* If the configuration was successful, build the code ::

    cmake --build _build -- -j

* If the build was successful, install the code ::

    cmake --install _build


Advanced build configuration
============================

Controlling the toolchain file selection
----------------------------------------

You can override the toolchain file, and select a different provided case,
passing the ``-DTOOLCHAIN`` option with the relevant name, e.g.::

  -DTOOLCHAIN=gnu

or by setting the toolchain name in the ``SKPROGS_TOOLCHAIN`` environment
variable. If you want to load an external toolchain file instead of one from the
source tree, you can specify the file path with the ``-DTOOLCHAIN_FILE`` option
::

  -DTOOLCHAIN_FILE=/some/path/myintel.cmake

or with the ``SKPROGS_TOOLCHAIN_FILE`` environment variable.

Similarly, you can also use an alternative build config file instead of
`config.cmake` in the source tree by specifying it with the
``-DBUILD_CONFIG_FILE`` option or by defining the ``SKPROGS_BUILD_CONFIG_FILE``
environment variable.


Generating SK-files
===================

The basic steps of generating the electronic part of the SK-tables are as
follows:

* Initialize the necessary environment variables by sourceing the
  ``skprogs-activate.sh`` script (provided you have BASH or compatible shell,
  otherwise inspect the script and set up the environment variables manually)::

    source <SKPROGS_INSTALL_FOLDER>/bin/skprogs-activate.sh

* Then create a file ``skdef.hsd`` containing the definitions for the elements
  and element pairs you wish to create. See the ``examples/`` folder for some
  examples.

* Run the ``skgen`` script to create the SK-tables. For example, in order to
  generate the electronic part of the SK-tables for C, H and O with dummy (zero)
  repulsives added, issue ::

    skgen -o slateratom -t sktwocnt sktable -d C,H,O C,H,O

  The SK-files will be created in the current folder. See the help (e.g. ``skgen
  -h``) for additional options.

Further documentation will be presented in a separate document later.


License
=======

SkProgs is released under the GNU Lesser General Public License.

You can redistribute it and/or modify it under the terms of the GNU Lesser
General Public License as published by the Free Software Foundation, either
version 3 of the License, or (at your option) any later version. See the files
`COPYING <COPYING>`_ and `COPYING.LESSER <COPYING.LESSER>`_ for the detailed
licensing conditions.
