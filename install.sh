#!/usr/bin/env bash
# Build and install skprogs (slateratom, sktwocnt and the sktools scripts: skgen, collectspinw, ...) on this machine,
# and, when environment modules (Environment Modules or Lmod) are available, write a modulefile for this version.
#
#   ./install.sh                         # dependencies from the active conda env, or from the system
#   ./install.sh --create-env            # create a conda env "skprogs" with all dependencies (conda-forge) and use it
#   ./install.sh --conda-env dftb-sk-gen # use the dependencies of an existing conda env
#   ./install.sh --prefix /opt/programs/skprogs/<version> --modulefiles /usr/share/modules/modulefiles
#   ./install.sh --conda-env dftb-sk-gen --mpi  # sktwocnt with MPI (mpifort) in addition to OpenMP
#   ./install.sh --create-env --mpi --into-env  # conda env "skprogs-mpi" (OpenMPI, libXC, ...) with skprogs inside
#
# Options:
#   --prefix DIR         install folder (default: $HOME/opt/skprogs/<version>)
#   --conda-env NAME     take compilers, libXC, LAPACK and Python from this conda env
#   --create-env [NAME]  create that conda env first (default name: skprogs, or skprogs-mpi with --mpi)
#   --into-env           install into the conda env itself (prefix = the env; no modulefile)
#   --no-conda           ignore any active conda env; use the system compilers and libraries
#   --modulefiles DIR    where to write the modulefile (default: $HOME/modulefiles); written as DIR/skprogs/<version>
#   --module-name NAME   module name (default: skprogs)
#   --no-module          do not write a modulefile
#   --version STR        version string (default: from git describe)
#   --build-dir DIR      CMake build folder (default: _build_install)
#   --jobs N             parallel build jobs (default: number of cores)
#   --mpi                build with MPI (-DWITH_MPI=TRUE; FC defaults to mpifort/mpif90; with --create-env the
#                        env also gets openmpi). Run with: mpirun -np N sktwocnt
#   --no-openmp          build without OpenMP (-DWITH_OMP=FALSE); OpenMP is on by default (threads: OMP_NUM_THREADS)
#   -h, --help           this help
#
# Requirements: a Fortran 2003 compiler, CMake >= 3.16, LAPACK/BLAS, libXC with the Fortran 2003 interface
# (libxcf03; version 6 or 7), Python 3 with numpy and scipy.
# With --create-env all of them come from conda-forge.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="" ; CONDA_ENV="" ; CREATE_ENV=0 ; NO_CONDA=0
MODULEFILES="$HOME/modulefiles" ; MODULE_NAME="skprogs" ; WRITE_MODULE=1
VERSION="" ; BUILD="$HERE/_build_install" ; JOBS="$(nproc --all 2>/dev/null || echo 4)"
WITH_MPI=0 ; WITH_OMP=1 ; INTO_ENV=0

usage() { sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; }
say() { printf '\n==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) PREFIX="$2"; shift ;;
    --conda-env) CONDA_ENV="$2"; shift ;;
    --create-env) CREATE_ENV=1; if [ $# -gt 1 ] && [ "${2#-}" = "$2" ]; then CONDA_ENV="$2"; shift; fi ;;
    --no-conda) NO_CONDA=1 ;;
    --modulefiles) MODULEFILES="$2"; shift ;;
    --module-name) MODULE_NAME="$2"; shift ;;
    --no-module) WRITE_MODULE=0 ;;
    --version) VERSION="$2"; shift ;;
    --build-dir) BUILD="$2"; shift ;;
    --jobs) JOBS="$2"; shift ;;
    --mpi) WITH_MPI=1 ;;
    --no-openmp) WITH_OMP=0 ;;
    --into-env) INTO_ENV=1 ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown option $1 (see --help)" ;;
  esac
  shift
done

# ---------------------------------------------------------------- version
if [ -z "$VERSION" ]; then
  base="$(sed -n 's/^version *= *"\{0,1\}\([^"]*\)"\{0,1\}/\1/p' "$HERE/sktools/pyproject.toml" | head -1)"
  rev="$(git -C "$HERE" describe --always --dirty 2>/dev/null || echo dev)"
  branch="$(git -C "$HERE" rev-parse --abbrev-ref HEAD 2>/dev/null || echo)"
  case "$rev" in "$base"-*|"$base") rev="${rev#"$base"-}" ;; esac  # git describe may already start with the tag
  VERSION="${base:-dev}-${rev}"
  [ -n "$branch" ] && [ "$branch" != "main" ] && [ "$branch" != "HEAD" ] && VERSION="${base:-dev}-${branch}-${rev}"
  VERSION="${VERSION//\//-}"
fi

# ---------------------------------------------------------------- dependencies (conda env or system)
DEPS=""
if [ "$NO_CONDA" = 0 ]; then
  if [ "$CREATE_ENV" = 1 ] || [ -n "$CONDA_ENV" ]; then
    command -v conda >/dev/null || die "conda not found (needed for --conda-env / --create-env)"
    eval "$(conda shell.bash hook)"
    CONDA_ENV="${CONDA_ENV:-$([ "$WITH_MPI" = 1 ] && echo skprogs-mpi || echo skprogs)}"
    # the classic solver can take very long with conda-forge
    "$(conda info --base)/bin/python" -c "import conda_libmamba_solver" 2>/dev/null && export CONDA_SOLVER=libmamba
    if [ "$CREATE_ENV" = 1 ] && ! conda env list | awk '{print $1}' | grep -qx "$CONDA_ENV"; then
      say "creating conda env $CONDA_ENV (conda-forge)"
      # gfortran/gcc: plain compiler names, which the OpenMPI wrappers (mpifort) call
      conda create -y -n "$CONDA_ENV" -c conda-forge --override-channels \
        python=3.11 numpy scipy cmake make pkg-config gfortran gcc \
        "libxc=6.2.2=cpu*" openblas "liblapack=*=*openblas" "libblas=*=*openblas" \
        $([ "$WITH_MPI" = 1 ] && echo openmpi)
    fi
    conda activate "$CONDA_ENV" || die "conda env $CONDA_ENV not found"
  fi
  DEPS="${CONDA_PREFIX:-}"
fi
if [ "$INTO_ENV" = 1 ]; then
  [ -n "$DEPS" ] || die "--into-env needs a conda env (--conda-env or --create-env)"
  PREFIX="$DEPS" ; WRITE_MODULE=0
fi
PREFIX="${PREFIX:-$HOME/opt/skprogs/$VERSION}"

if [ "$WITH_MPI" = 1 ]; then
  FC="${FC:-$(command -v mpifort || command -v mpif90 || true)}"
  [ -n "$FC" ] || die "--mpi: no MPI Fortran compiler (mpifort/mpif90) found; install openmpi or mpich"
  command -v mpirun >/dev/null || command -v mpiexec >/dev/null || die "--mpi: mpirun/mpiexec not found"
fi
FC="${FC:-$(command -v gfortran || command -v x86_64-conda-linux-gnu-gfortran || true)}"
CC="${CC:-$(command -v gcc || command -v x86_64-conda-linux-gnu-gcc || true)}"
PY="${PYTHON:-$(command -v python3 || command -v python || true)}"
[ -n "$FC" ] || die "no Fortran compiler (gfortran) found"
command -v cmake >/dev/null || die "cmake not found"
[ -n "$PY" ] || die "python3 not found"
PY="$(command -v "$PY")"
"$PY" -c "import numpy, scipy" 2>/dev/null || die "$PY lacks numpy/scipy (pip install numpy scipy, or use --create-env)"

say "skprogs $VERSION"
echo "  sources     : $HERE"
echo "  install     : $PREFIX"
echo "  dependencies: ${DEPS:-system}"
echo "  compilers   : FC=$FC CC=$CC"
echo "  parallel    : OpenMP $([ "$WITH_OMP" = 1 ] && echo on || echo off), MPI $([ "$WITH_MPI" = 1 ] && echo on || echo off)"
echo "  python      : $PY"

# ---------------------------------------------------------------- build
say "configuring"
CMAKE_ARGS=(-S "$HERE" -B "$BUILD" -DCMAKE_INSTALL_PREFIX="$PREFIX" -DCMAKE_BUILD_TYPE=Release
            -DPython3_EXECUTABLE="$PY"
            -DWITH_MPI="$([ "$WITH_MPI" = 1 ] && echo TRUE || echo FALSE)"
            -DWITH_OMP="$([ "$WITH_OMP" = 1 ] && echo TRUE || echo FALSE)")
if [ -n "$DEPS" ]; then
  # find libXC/LAPACK in the env and keep them reachable at run time without LD_LIBRARY_PATH
  CMAKE_ARGS+=(-DCMAKE_INSTALL_RPATH="$DEPS/lib" -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON)
  export CMAKE_PREFIX_PATH="$DEPS${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
  export PKG_CONFIG_PATH="$DEPS/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
else
  CMAKE_ARGS+=(-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON)
fi
case "$(basename "$FC")" in *gfortran*|mpif*) CMAKE_ARGS+=(-DTOOLCHAIN=gnu) ;; esac
FC="$FC" CC="$CC" cmake "${CMAKE_ARGS[@]}"

say "building ($JOBS jobs)"
cmake --build "$BUILD" -- -j"$JOBS"

say "installing into $PREFIX"
mkdir -p "$PREFIX/bin"
# the sktools part of 'cmake --install' uses the deprecated 'setup.py install'; it is replaced below by a
# self-contained copy, so its failure does not stop the installation
cmake --install "$BUILD" || echo "  (cmake --install reported an error; checking the executables below)"
for exe in slateratom sktwocnt; do
  [ -x "$PREFIX/bin/$exe" ] || cp "$BUILD/${exe}/prog/${exe}" "$PREFIX/bin/$exe"
done

# sktools: package copied into PREFIX/lib/sktools-python and launchers with a fixed interpreter, so skgen works
# without PYTHONPATH (also when a program calls PREFIX/bin/skgen directly)
PYLIB="$PREFIX/lib/sktools-python"
rm -rf "$PYLIB"
# plain copy: sktools is pure Python, and its pyproject build backend (hatchling) may not be installed
mkdir -p "$PYLIB" && cp -r "$HERE/sktools/src/sktools" "$PYLIB/" || die "could not copy sktools"
for script in skgen collectspinw collectwavecoeffs skdiff skmanip skexp splinerepfit; do
  cat > "$PREFIX/bin/$script" <<EOF
#!$PY
# skprogs $VERSION launcher (written by install.sh)
import sys
sys.path.insert(0, "$PYLIB")
from sktools.scripts.$script import main
sys.exit(main())
EOF
  chmod +x "$PREFIX/bin/$script"
done
cat > "$PREFIX/bin/skprogs-activate.sh" <<EOF
# source this file to use skprogs $VERSION (written by install.sh)
export PATH="$PREFIX/bin\${PATH:+:\$PATH}"
EOF
cat > "$PREFIX/VERSION" <<EOF
skprogs $VERSION
source: $HERE ($(git -C "$HERE" rev-parse HEAD 2>/dev/null || echo unknown))
built: $(date '+%Y-%m-%d %H:%M') with FC=$FC, dependencies ${DEPS:-system}
parallel: OpenMP $([ "$WITH_OMP" = 1 ] && echo on || echo off), MPI $([ "$WITH_MPI" = 1 ] && echo on || echo off)
EOF

say "checking the installation"
for exe in slateratom sktwocnt skgen collectspinw; do
  [ -x "$PREFIX/bin/$exe" ] || die "$PREFIX/bin/$exe is missing"
done
"$PREFIX/bin/skgen" --help >/dev/null || die "skgen does not start"
if command -v ldd >/dev/null && ldd "$PREFIX/bin/sktwocnt" | grep -q "not found"; then
  ldd "$PREFIX/bin/sktwocnt" | grep "not found"
  die "sktwocnt has unresolved libraries"
fi
echo "  ok: slateratom, sktwocnt, skgen, collectspinw"

# ---------------------------------------------------------------- environment module
have_modules() {
  [ -n "${MODULESHOME:-}" ] || [ -n "${LMOD_CMD:-}" ] || command -v modulecmd >/dev/null 2>&1 \
    || [ -d /usr/share/modules ] || [ -d /etc/modulefiles ]
}
MODFILE=""
if [ "$WRITE_MODULE" = 1 ]; then
  if have_modules; then
    MODFILE="$MODULEFILES/$MODULE_NAME/$VERSION"
    say "writing modulefile $MODFILE"
    mkdir -p "$(dirname "$MODFILE")" || die "cannot create $(dirname "$MODFILE") (use --modulefiles DIR)"
    cat > "$MODFILE" <<EOF
#%Module1.0
## skprogs $VERSION (slateratom, sktwocnt, skgen, collectspinw) — written by install.sh
proc ModulesHelp { } {
    puts stderr "skprogs $VERSION: SK-table generation tools for DFTB"
    puts stderr "installed in $PREFIX"
    puts stderr "source: $HERE"
}
module-whatis "skprogs $VERSION: slateratom, sktwocnt, skgen (electronic part of DFTB SK files)"
conflict $MODULE_NAME
set root $PREFIX
prepend-path PATH \$root/bin
setenv SKPROGS_ROOT \$root
setenv SKPROGS_VERSION $VERSION
EOF
  else
    echo "  environment modules not found: no modulefile written (use: source $PREFIX/bin/skprogs-activate.sh)"
  fi
fi

say "done"
echo "  executables : $PREFIX/bin"
if [ -n "$MODFILE" ]; then
  case ":${MODULEPATH:-}:" in
    *":$MODULEFILES:"*) echo "  module      : module load $MODULE_NAME/$VERSION" ;;
    *) echo "  module      : module use $MODULEFILES && module load $MODULE_NAME/$VERSION"
       echo "                (add 'module use $MODULEFILES' to ~/.bashrc to keep it)" ;;
  esac
fi
echo "  without modules: source $PREFIX/bin/skprogs-activate.sh"
echo "  dftb_sk_gen : dftb-sk-gen config set skprogs.bin_dir $PREFIX/bin"
