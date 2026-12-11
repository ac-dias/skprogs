**************
SkProgs usage
**************

This guide explains how to run the SkProgs codes, how their inputs are
structured and how to run them in parallel. Installation is described in
`installation.rst <installation.rst>`_.


Overview
========

The electronic part of a Slater-Koster (SK) table is generated in two stages:
atomic calculations (one-center) and dimer integrals (two-center). The programs
involved are:

``skgen`` (Python, package ``sktools``)
  Driver. Reads ``skdef.hsd``, writes the inputs of the binaries below, runs
  them, caches their results in a build directory and assembles the SK-files.
  Normally the only program you call.

``slateratom`` (Fortran)
  Atomic DFT (or HF) in a Slater-type basis. Computes the free atom
  (eigenlevels, Hubbard values, spin couplings) and the compressed atoms whose
  wave functions and densities/potentials enter the two-center integrals.

``sktwocnt`` (Fortran)
  Two-center integrals: Hamiltonian and overlap matrix elements of an atom pair
  on a grid of dimer distances. Usually the most expensive step, and the one
  that runs in parallel (MPI and/or OpenMP, see `Parallelisation`_).

Helper scripts (also from ``sktools``):

* ``collectspinw``: collects spin-coupling constants into a DFTB+ input block.
* ``collectwavecoeffs``: collects wave-function coefficients (e.g. for waveplot).
* ``skdiff``: compares two sets of SK-files.
* ``skmanip``: manipulates SK-files.
* ``skexp``: helps generating Slater-type exponents.
* ``splinerepfit``: fits a spline repulsive.

Each script prints its options with ``-h``.


Quick start
===========

1. Make the programs available. For a build from source::

     source <SKPROGS_INSTALL_FOLDER>/bin/skprogs-activate.sh

2. Write a ``skdef.hsd`` for your elements (see `The skdef.hsd file`_ and the
   ``examples/`` folder).

3. Generate the SK-files, e.g. for C, H, O with dummy (zero) repulsives::

     export OMP_NUM_THREADS=8
     skgen -o slateratom -t sktwocnt sktable -d C,H,O C,H,O

The SK-files (``C-C.skf``, ``C-H.skf``, ...) are written to the current folder
(``-o OUTDIR`` to change it). Intermediate calculations are kept in ``_build/``
(``-b BUILDDIR``) and reused by later runs with the same parameters, so changing
one element only recomputes what depends on it.

Useful ``skgen`` options (``skgen -h``, ``skgen <subcommand> -h``):

========================  ====================================================
``-c CONFIGFILE``         input file (default ``./skdef.hsd``)
``-b BUILDDIR``           build/cache directory (default ``_build``)
``-I INCLUDEDIR``         further directories searched for cached results
``-o ONECNT_BINARY``      one-center binary, e.g. ``slateratom``
``-t TWOCNT_BINARY``      two-center binary, e.g. ``sktwocnt`` or
                          ``"mpirun -np 4 sktwocnt"``
``-l LEVEL``              log level: ``debug``, ``info``, ``warning``, ``error``
========================  ====================================================

Subcommands: ``atom`` (free atom), ``denscomp`` (density compression),
``wavecomp`` (wave-function compression), ``twocnt`` (two-center integrals),
``sktable`` (complete SK-files for element pairs; ``-d`` adds a dummy
repulsive; ``-j N`` runs up to N one-center calculations at the same time,
see `What runs in parallel`_).


The skdef.hsd file
==================

``skdef.hsd`` is written in the HSD format (as DFTB+ inputs). Keywords are case
insensitive. Variables defined with ``$NAME = ...`` (or ``$NAME { ... }``) can
be reused with ``$NAME``. The file has five top-level entries::

  SkdefVersion = 1

  Globals { ... }              # functional and superposition
  AtomParameters { ... }       # atoms: configuration and compressions
  OnecenterParameters { ... }  # how the atoms are computed
  TwoCenterParameters { ... }  # how the dimer integrals are computed

Globals
-------

``XCFunctional``
  One of

  * (semi-)local: ``LDA {}``, ``PBE {}``, ``BLYP {}``
  * long-range corrected: ``LCY-PBE { omega = 0.3 }``,
    ``LCY-BNL { omega = 0.3 }``
  * global hybrids: ``PBE0 { alpha = 0.25 }``, ``B3LYP {}``
  * CAM: ``CAMY-PBEh { omega = 0.3; alpha = 0.25; beta = 0.75 }``,
    ``CAMY-B3LYP { omega = 0.3; alpha = 0.19; beta = 0.46 }``

``Superposition``
  ``density`` or ``potential``: how the dimer potential is built from the
  atomic quantities.

AtomParameters
--------------

One block per element::

  C {
    AtomConfig {
      AtomicNumber = 6
      Mass = 12.01
      Occupations {          # spin up, spin down
        1S = 1.0 1.0
        2S = 1.0 1.0
        2P = 1.0 1.0
      }
      ValenceShells = 2s 2p
      Relativistics = None   # or Zora
    }
    DftbAtom {
      ShellResolved = No
      DensityCompression = PowerCompression { Power = 2; Radius = 7.0 }
      WaveCompressions = SingleAtomCompressions {
        S = PowerCompression { Power = 2; Radius = 2.7 }
        P = PowerCompression { Power = 2; Radius = 2.7 }
      }
      # optional: CustomizedOnsites { ... }, CustomizedHubbards { ... },
      #           CustomizedOccupations { ... }   (values per shell, e.g. 2P = ...)
    }
  }

Compression potentials:

* ``PowerCompression { Power = n; Radius = r0 }``: ``(r/r0)^n``.
* ``WoodsSaxonCompression { W = 100.0; a = 2.0; r0 = 6.0 }``: Woods-Saxon
  potential (J. Chem. Theory Comput. 12, 53 (2016), eq. 4); ``W`` defaults to
  100.

Occupation sets can be shared through variables (``$OCCUPATIONS_Ne { ... }``),
as in ``examples/mio/skdef.hsd``.

OnecenterParameters
-------------------

One block per element, choosing the atomic calculator::

  C {
    DeltaFilling = 0.01
    Calculator = SlaterAtom {
      Exponents {
        S = 0.5 1.14 2.62 6.0
        P = 0.5 1.14 2.62 6.0
      }
      MaxPowers {
        S = 3
        P = 3
      }
      # optional: ScfTolerance = 1e-10, MaxScfIterations = 120
    }
  }

``DeltaFilling`` is the occupation change used for the finite-difference
Hubbard values. ``Exponents`` are the Slater exponents per angular momentum,
``MaxPowers`` the highest polynomial power per angular momentum.

TwoCenterParameters
-------------------

Grid and calculator per element pair, usually through variables::

  TwoCenterParameters {
    $EqGrid = EquidistantGrid {
      GridStart = 0.4        # first distance (Bohr)
      GridSeparation = 0.02  # distance step (Bohr)
      Tolerance = 5e-5       # integrals below this end the table
      MaxDistance = 40.0     # see below
    }
    $SkTwocnt_400_200 = Sktwocnt {
      IntegrationPoints = 400 200   # radial and angular points
    }
    C-C { Grid = $EqGrid; Calculator = $SkTwocnt_400_200 }
    C-H { Grid = $EqGrid; Calculator = $SkTwocnt_400_200 }
  }

``MaxDistance`` > 0
  Dynamic length: distances are computed in batches of 1 Bohr until a whole
  batch is below ``Tolerance`` (that batch is dropped) or ``MaxDistance`` is
  passed.

``MaxDistance`` < 0
  Fixed length: the table goes up to ``|MaxDistance|``.

Every pair of the elements given to ``skgen sktable`` must be listed (for
``A-B`` with A ≠ B, one of ``A-B``/``B-A`` is enough).


Low-level inputs
================

``skgen`` writes these files itself; you only need them to run a binary by
hand, e.g. for testing or profiling. Each ``_build/<pair>/twocnt.*`` and
``_build/<element>/*`` folder holds a ready-to-run input.

sktwocnt
--------

``sktwocnt`` reads ``./sktwocnt.in`` (not standard input) and writes
``at1-at2.ham.dat`` and ``at1-at2.over.dat``: first line = number of rows, then
one row per distance with all integrals of the pair. Text after ``#`` is a
comment. Layout::

  homo density 2              # homo|hetero, density|potential, functional
  [functional parameters]     # only for hybrids/range-separated, see below
  0.4 0.02 5e-05 40.0         # r0, dr, tolerance, maxdist (<0: fixed length)
  400 200                     # radial and angular integration points
  <atom 1>
  <atom 2>                    # only for hetero

Functional numbers: 1 LDA-PW91, 2 GGA-PBE96, 3 GGA-BLYP, 4 LCY-PBE96,
5 LCY-BNL, 6 PBE0, 7 B3LYP, 8 CAMY-B3LYP, 9 CAMY-PBEh. Extra lines:

* LCY (4, 5): ``omega``, then ``nRadial nAngular ll_max rm``
* PBE0 (6): ``alpha``, then ``nRadial nAngular ll_max rm``
* B3LYP (7): ``nRadial nAngular ll_max rm``
* CAMY (8, 9): ``omega alpha beta``, then ``nRadial nAngular ll_max rm``

Atom block::

  2                           # nr. of basis functions (+ nr. of core orbitals
                              #   for hybrids/range-separated)
  'wave1_2s.dat' 0            # file and angular momentum, one per function
  'wave1_2p.dat' 1
  ['core_1s.dat' 0 2.0]       # core file, l, occupation (hybrids only)
  'potentials1.dat'           # atomic potentials
  'density1.dat'              # density (or noread for potential superposition)

sktwocnt prints ``OpenMP threads: <n>`` when built with OpenMP.

slateratom
----------

``slateratom`` reads standard input (``slateratom < slateratom.in``); text after
the values on a line is ignored, so lines can carry comments. Example (N, PBE,
power compression)::

  7 1 120 1e-10 .false.   # Z, max. l, max. SCF iterations, SCF tolerance, ZORA
  3                       # functional
  1                       # compression type for l = 0 (0 none, 1 power, 2 Woods-Saxon)
  1                       # compression type for l = 1 (must be the same for all l)
  2.2 2                   # r0 and power for l = 0 (Woods-Saxon: W a r0)
  2.2 2                   # r0 and power for l = 1
  2                       # nr. of occupied shells, l = 0
  1                       # nr. of occupied shells, l = 1
  4 2                     # nr. of exponents (<= 10) and max. power, l = 0
  4 2                     # same, l = 1
  .false.                 # generate exponents automatically?
  0.5                     # exponents, l = 0 (or "min max" per l if automatic)
  1.2
  2.9
  7.0
  0.5                     # exponents, l = 1
  1.2
  2.9
  7.0
  .false.                 # print eigenvectors?
  2 0.1                   # mixer (1 simple, 2 Broyden) and mixing factor
  1 1                     # occupations up/down: l = 0, shell 1
  1 1                     #                      l = 0, shell 2
  1.5 1.5                 #                      l = 1, shell 1
  1 2                     # principal quantum numbers written, l = 0: from to
  1 2                     # same, l = 1

Functional numbers: 0 HF, 1 X-Alpha (followed by a line with the alpha
parameter), 2 LDA-PW91, 3 GGA-PBE96, 4 GGA-BLYP, 5 LCY-PBE96, 6 LCY-BNL,
7 PBE0, 8 B3LYP, 9 CAMY-B3LYP, 10 CAMY-PBEh. After the functional line: LCY
reads ``omega``; PBE0 reads ``alpha``; CAMY reads ``omega alpha beta``; LCY,
CAMY and the global hybrids then read ``nRadial nAngular ll_max rm``. ZORA is
DFT only; max. l is 4.


Parallelisation
===============

What runs in parallel
---------------------

Only ``sktwocnt`` is parallel. Its dimer distances are independent, so each
batch of distances is shared among MPI ranks and, within each rank, among
OpenMP threads. Every distance is computed whole by one thread, so the tables
do not depend on the number of ranks or threads. With dynamic length
(``MaxDistance`` > 0) a batch normally holds 1 Bohr of distances
(``ceil(1/GridSeparation)``); when ranks × threads exceed that, the batch grows to
ranks × threads and the result is cropped back to the 1 Bohr batches, so the
table is the same as in a serial run, at the cost of at most one extra batch of
discarded distances. With fixed length the whole grid is one batch.

``slateratom`` is serial (a free atom or compression takes a few seconds, e.g.
Mo atom 1.2 s, Fe atom 1.6 s), but ``skgen sktable -j N`` runs up to N
one-center calculations at the same time: the free atom and the density and
wave-function compressions of every element of the call are independent of
each other, so they run side by side before the two-center step (default
``-j 1``: one after the other). The SK-files are the same. Example (Mo-S, both
elements new, 12 cores): ``skgen sktable -j 6 Mo,S Mo,S`` takes 66 s instead
of 104 s. A good value is the number of one-center calculations (3 per new
element), at most the number of cores; then set ``OMP_NUM_THREADS`` for the
two-center step::

  export OMP_NUM_THREADS=12
  skgen -o slateratom -t sktwocnt sktable -j 6 -d Mo,S Mo,S

Build flags (CMake)
-------------------

===================  =========  =============================================
``WITH_OMP``         ``TRUE``   OpenMP threads in ``sktwocnt``
``WITH_MPI``         ``FALSE``  MPI ranks in ``sktwocnt`` (needs an MPI
                                compiler; MpiFx is fetched if not found)
``TEST_MPI_PROCS``   ``1``      MPI ranks used by ``ctest``
===================  =========  =============================================

For example::

  FC=gfortran cmake -DWITH_OMP=TRUE -DWITH_MPI=TRUE -B _build .

Runtime settings
----------------

``OMP_NUM_THREADS``
  Threads per ``sktwocnt`` process. **Always set it**: if it is unset the
  OpenMP runtime uses every hardware thread of the machine, which
  oversubscribes the node when several processes run at once. ``sktwocnt``
  prints ``OpenMP threads: <n>`` at start.

MPI ranks
  Prepend the launcher to the two-center binary given to ``skgen``::

    skgen -o slateratom -t "mpirun -np 4 sktwocnt" sktable -d C C

  An MPI build started without ``mpirun`` still works (one rank), but Open MPI
  needs about 2 s to start each time. For many short ``sktwocnt`` runs on one
  node (e.g. a fitting code), use a build without MPI (OpenMP only) and keep
  the MPI build for ``mpirun`` across nodes.

Both combine: 4 ranks × 8 threads use 32 cores::

  export OMP_NUM_THREADS=8
  skgen -o slateratom -t "mpirun -np 4 sktwocnt" sktable -d C C

``OMP_PROC_BIND=close`` (and ``OMP_PLACES=cores``) can help on large nodes by
keeping threads on their cores.

Recommendations
---------------

* One node, one ``skgen`` run: use OpenMP only, ``OMP_NUM_THREADS`` = number
  of physical cores (on nodes with hyper-threading, e.g. 72 hardware threads
  on 36 cores, use 36; see `Example timings`_).
* Several independent ``skgen`` runs (or a fitting code running several pairs)
  on one node: divide the cores, e.g. 4 runs × ``OMP_NUM_THREADS=8`` on 32
  cores.
* Several nodes for one table: MPI ranks across nodes, OpenMP threads within
  each node (``mpirun -np <nodes> --map-by node`` with ``OMP_NUM_THREADS`` =
  cores per node).
* More threads than distances per batch are allowed but only help up to the
  number of distances of a batch (``ceil(1/GridSeparation)``), or of the whole
  grid for fixed length; extra distances computed beyond convergence are
  discarded.

Example timings
---------------

``sktwocnt`` wall time in seconds on an AMD Ryzen 9 3900X (12 cores, 24
hardware threads), grid step 0.02 Bohr up to 40 Bohr, 400 × 200 integration
points, dynamic length; tables identical for all thread counts:

===========================  =======  =======  =======  =======
Pair                         serial   4 thr.   12 thr.  24 thr.
===========================  =======  =======  =======  =======
Si-Si (density)              219      59       28       30
Ge-Ge (density)              264      64       34       30
Mo-S (density, hetero)       269      73       32       33
Mo-Mo (density)              461      110      53       57
Fe-Fe (potential)            189      69       51       48
===========================  =======  =======  =======  =======

"serial" is the code before OpenMP; one thread runs the same plain loop and
takes the same time. The speed-up stops at the number of physical cores;
hyper-threads add little.

Testing
-------

From the build directory::

  OMP_NUM_THREADS=4 ctest              # OpenMP build
  ctest                                # MPI build, TEST_MPI_PROCS ranks
