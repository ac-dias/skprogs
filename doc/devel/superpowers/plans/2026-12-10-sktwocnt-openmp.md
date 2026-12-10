# sktwocnt OpenMP + user documentation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `sktwocnt` computes the dimer distances of each batch on `OMP_NUM_THREADS` threads with bit-for-bit
(≤1e-12) identical tables, and skprogs gets an English user guide (usage, inputs, parallelisation flags).

**Architecture:** `!$omp parallel do` over `lpDist` in `get_twocenter_integrals` (`sktwocnt/lib/twocnt.F90`);
each distance is computed whole by one thread into its own buffer column. The batch-enlargement path that
already exists for MPI (`tCoresExceedBatch` + `cropData`) is driven by `nProcs * nThreads`. New CMake option
`WITH_OMP` (default TRUE). Docs in `doc/usage.rst`, linked from `README.rst`.

**Tech Stack:** Fortran 2008 + fypp, CMake ≥3.16, OpenMP (gfortran `-fopenmp` via `OpenMP::OpenMP_Fortran`),
libXC ≥6, optional MPI/MpiFx; reStructuredText for docs.

**Spec:** `doc/devel/superpowers/specs/2026-12-10-sktwocnt-openmp-design.md`

## Global Constraints

- Tables identical to the serial/original binary: max abs difference ~1e-12, for any thread count.
- `WITH_OMP` CMake option, default `TRUE`; `WITH_OMP=FALSE` must build and behave exactly as today.
- MPI and OpenMP combine (ranks × threads); `WITH_MPI` behaviour unchanged with 1 thread.
- Hybrids (LC/CAM/global) are parallelised too (`beckeInt` firstprivate).
- No change to inputs, outputs or file formats. Docs in English.
- Build/test env (from CLAUDE.md on fork main): `export PATH=/opt/anaconda3/envs/dftb-sk-gen/bin:$PATH`,
  `FC=gfortran CMAKE_PREFIX_PATH=/opt/anaconda3/envs/dftb-sk-gen`. ctest needs an in-source build dir
  (e.g. `t_build/`). The Claude sandbox reports `nproc = 1`: timing runs must be done outside the sandbox.

## Review Focus

1. Dynamic length with more threads than distances per bohr (e.g. 24 threads, dr=0.05 → 20/bohr): batch grows to
   24, `cropData` must give the same rows as serial — covered by Task 1 Step 6 (`Dynamic-conv`/`Dynamic-noconv`
   with `OMP_NUM_THREADS=24`).
2. Hybrid functionals sharing `beckeInt`, Gaunt tables and libXC handles across threads — Task 1 Step 6 runs the
   HYB/LCY/CAMY sktable tests with 24 threads.
3. `dist > maxdist` stop test now that `dist` is private: must use the batch's largest distance, not whatever
   thread finished last — Task 1 Step 3 computes it explicitly; covered by `Dynamic-noconv` (stops on maxdist).
4. `WITH_MPI=TRUE` + threads (rank with an empty or short range) — Task 1 Step 7.
5. `OMP_NUM_THREADS` unset on a 72-thread node: one sktwocnt grabs every thread; docs (Task 3) must say to set it,
   and `sktwocnt` prints the thread count so it is visible — Task 1 Step 3.

---

### Task 1: OpenMP over the distance loop

**Files:**
- Modify: `config.cmake` (add option next to `WITH_MPI`, line 10)
- Modify: `CMakeLists.txt:~33` (find OpenMP when `WITH_OMP`)
- Modify: `sktwocnt/lib/CMakeLists.txt` (link `OpenMP::OpenMP_Fortran` when `WITH_OMP`, beside the MPI block)
- Modify: `sktwocnt/lib/twocnt.F90:171-430` (`get_twocenter_integrals`)
- Test: existing `test/prog/sktable` ctest suite, run with `OMP_NUM_THREADS`

**Interfaces:**
- Consumes: nothing new.
- Produces: CMake option `WITH_OMP` (BOOL, default TRUE); `sktwocnt` honours `OMP_NUM_THREADS`; stdout line
  `OpenMP threads: <n>` printed once by `get_twocenter_integrals` (only when compiled with OpenMP). Task 3
  documents these names.

- [ ] **Step 1: Baseline build and suite (before any change)**

Run (from repo root):
```bash
export PATH=/opt/anaconda3/envs/dftb-sk-gen/bin:$PATH
FC=gfortran CMAKE_PREFIX_PATH=/opt/anaconda3/envs/dftb-sk-gen cmake -S . -B t_build -DCMAKE_BUILD_TYPE=Release
cmake --build t_build -j && (cd t_build && ctest --output-on-failure)
cp t_build/sktwocnt/prog/sktwocnt /tmp/claude-1000/s/599440713608/scratchpad/sktwocnt.serial
```
Expected: all 11 `sktable_*` tests pass. Keep the copied binary as the serial reference for Task 2.

- [ ] **Step 2: CMake plumbing**

`config.cmake`: `option(WITH_OMP "Whether SkProgs should support OpenMP-parallelism" TRUE)`.
`CMakeLists.txt`: `if(WITH_OMP) find_package(OpenMP REQUIRED COMPONENTS Fortran) endif()`.
`sktwocnt/lib/CMakeLists.txt`: `if(WITH_OMP) target_link_libraries(skprogs-sktwocnt OpenMP::OpenMP_Fortran) endif()`
(the link propagates `-fopenmp` to the compile of `twocnt.F90` and to the executable).
No fypp define: the code uses `!$` / `!$omp` sentinels, inert without `-fopenmp`.

- [ ] **Step 3: Thread-parallel `lpDist` in `get_twocenter_integrals`**

- `!$ use omp_lib, only : omp_get_max_threads` in the module's use list.
- New local `integer :: nThreads`; `nThreads = 1` then `!$ nThreads = omp_get_max_threads()`, set right after
  `nProcs`/`rank`; `!$ write(stdOut, "(A,I0)") "OpenMP threads: ", nThreads`.
- `tCoresExceedBatch = (nDistPer1Bohr < nProcs * nThreads)` and `nBatchline = nProcs * nThreads` in that branch
  (comment: "MPI ranks times OpenMP threads"). `cropData` is untouched.
- `nRad = size(quads(1)%xx)` / `nAng = size(quads(2)%xx)` move above `lpBatch` (loop invariant).
- Around `lpDist`:
  `!$omp parallel do schedule(dynamic) default(shared) private(ir, dist, grid1, grid2, dots, weights) firstprivate(beckeInt)`
  … `!$omp end parallel do`.
- After the loop, before the MPI allreduce:
  `dist = inp%r0 + inp%dr * real(nBatch * nBatchline + iParallelEnd - 1, dp)` (largest distance of this rank's
  range; MPI_MAX then gives the batch max, as before).
- Check while editing: everything else read inside `getskintegrals` is `intent(in)` (atoms, `imap`, quadratures,
  `rr3`, libXC handles) or written only per-thread (`skhambuffer(:, ir)`, `skoverbuffer(:, ir)`, `denserr(ir)`).
  `getLongRangeHFContribution` takes `beckeInt` `intent(inout)`: firstprivate makes that per-thread.

- [ ] **Step 4: Build with OpenMP**

Run: `cmake -S . -B t_build -DWITH_OMP=TRUE && cmake --build t_build -j`
Expected: builds; `grep -c fopenmp t_build/sktwocnt/lib/CMakeFiles/skprogs-sktwocnt.dir/flags.make` ≥ 1.

- [ ] **Step 5: Suite with 1 thread**

Run: `cd t_build && OMP_NUM_THREADS=1 ctest --output-on-failure`
Expected: 11/11 pass; a test log contains `OpenMP threads: 1`.

- [ ] **Step 6: Suite with more threads than distances per bohr**

Run: `cd t_build && OMP_NUM_THREADS=24 ctest --output-on-failure` (outside the sandbox if it limits CPUs; the
result must hold even when oversubscribed), then again with `OMP_NUM_THREADS=3`.
Expected: 11/11 pass both times, including `Dynamic-conv`, `Dynamic-noconv`, `HYB-*`, `LCY-*`, `CAMY-*`.

- [ ] **Step 7: Other build variants**

Run:
```bash
cmake -S . -B t_build_noomp -DWITH_OMP=FALSE && cmake --build t_build_noomp -j && (cd t_build_noomp && ctest)
cmake -S . -B t_build_mpi -DWITH_MPI=TRUE -DTEST_MPI_PROCS=2 && cmake --build t_build_mpi -j \
  && (cd t_build_mpi && OMP_NUM_THREADS=3 ctest --output-on-failure)
```
Expected: both pass. If no MPI compiler is in the env, record that Step 7b was skipped and why.

- [ ] **Step 8: Commit**

```bash
git add config.cmake CMakeLists.txt sktwocnt/lib/CMakeLists.txt sktwocnt/lib/twocnt.F90
git commit -m "sktwocnt: OpenMP over the dimer distances of each batch (WITH_OMP, same tables)"
```

### Task 2: Real-input equality and scaling (evidence, no repo code)

**Files:** none in the repo; scripts and results in `/tmp/claude-1000/s/599440713608/scratchpad/`.

**Interfaces:**
- Consumes: `t_build/sktwocnt/prog/sktwocnt` (Task 1), `scratchpad/sktwocnt.serial` (Task 1 Step 1), installed
  `/opt/anaconda3/envs/dftb-sk-gen/bin/sktwocnt`.
- Produces: a table (input × threads → time, max diff) pasted into the commit message of Task 3 / CLAUDE.md.

- [ ] **Step 1: Collect inputs** — copy (`cp -rL`) one `twocnt.*` folder each for Si-Si (0.05 bohr), Ge-Ge fine
  grid (0.02 / 40 / 400x200), Mo-Mo, Mo-S, Fe-Fe from the `dftb_sk_gen` `_build` trees (see CLAUDE.md on fork
  main for paths), plus the HYB-PBE0 and CAMY-B3LYP `test/prog/sktable` inputs.
- [ ] **Step 2: Equality** — run serial binary and new binary with `OMP_NUM_THREADS` = 1 and 24, compare
  `at1-at2.ham.dat` / `at1-at2.over.dat` with `np.loadtxt(..., skiprows=1)`; same row count and max abs diff
  ≤ 1e-12 for every case. Any larger difference stops the plan (back to Task 1).
- [ ] **Step 3: Scaling** — time Si and Ge with 1, 4, 12, 24 threads outside the sandbox
  (`dangerouslyDisableSandbox` or ask the user to run `! <cmd>`). Expected: ≥ 8x at 24 threads on Ge.

### Task 3: User documentation (English)

**Files:**
- Create: `doc/usage.rst`
- Modify: `README.rst:174-207` ("Generating SK-files": add `OMP_NUM_THREADS` example and point to
  `doc/usage.rst`; drop "Further documentation will be presented in a separate document later.")
- Modify: `README.rst:144` ("Advanced build configuration": `WITH_OMP`, `WITH_MPI`, `TEST_MPI_PROCS`)

**Interfaces:**
- Consumes: `WITH_OMP`, `OMP_NUM_THREADS`, `OpenMP threads:` line (Task 1); Task 2 scaling table.
- Produces: `doc/usage.rst`.

Every keyword, default and command in the doc is checked against the source, not memory:
`sktools/src/sktools/skdef.py` and `sktools/src/sktools/hsd/` (skdef.hsd), `sktools/src/sktools/scripts/skgen.py`
(`skgen -h`), `sktwocnt/prog/input.f90` (sktwocnt.in), `slateratom/prog/input.F90` and `doc/input.txt`
(slateratom input; fix `doc/input.txt` where it is stale, e.g. the functional list), `examples/mio/skdef.hsd`.

- [ ] **Step 1: Write `doc/usage.rst`** with these sections:
  1. *Overview* — what each program does and how they chain: `slateratom` (atomic DFT, compressed/free atoms),
     `sktwocnt` (two-centre H/S integrals), `skgen` (driver, from `sktools`), `collectspinw`,
     `collectwavecoeffs`, `skdiff`/`skmanip`/`splinerepfit` (one line each).
  2. *Quick start* — install/activate (`skprogs-activate.sh`), `skgen -o slateratom -t sktwocnt sktable -d C,H,O C,H,O`,
     where output and `_build/` caches go.
  3. *skdef.hsd* — top-level blocks (`SkdefVersion`, `Globals` incl. `XCFunctional`, `Superposition`,
     `AtomParameters` → per element `AtomConfig`/`DftbAtom`/compressions, `OnecenterParameters`,
     `TwoCenterParameters` → grid keywords), with a trimmed annotated example from `examples/mio/skdef.hsd`;
     list of supported functionals and compression types (Power, Woods-Saxon).
  4. *Low-level inputs* — `sktwocnt.in` (read from `./sktwocnt.in`, not stdin; outputs `at1-at2.ham.dat`,
     `at1-at2.over.dat`, first line = number of rows) and the slateratom input, line by line (or link to the
     corrected `doc/input.txt`).
  5. *Parallelisation* — build flags `WITH_OMP` (default TRUE) / `WITH_MPI` (default FALSE); runtime
     `OMP_NUM_THREADS` (always set it; unset = all hardware threads), `mpirun -np N` via
     `skgen -t "mpirun -np N sktwocnt"`, hybrid ranks × threads; what is parallel (only sktwocnt's distances,
     batch grows to ranks × threads, tables identical) and what is not (slateratom, skgen); recommendations for
     32–72-thread nodes (e.g. `OMP_NUM_THREADS` = cores per sktwocnt when one pair runs; split cores when several
     pairs run concurrently; `OMP_PROC_BIND=close` optional); Task 2 scaling table; testing with
     `OMP_NUM_THREADS=… ctest` and `TEST_MPI_PROCS`.
- [ ] **Step 2: Update `README.rst`** as listed under Files.
- [ ] **Step 3: Check** — `python -m docutils doc/usage.rst /dev/null` (or `rst2html.py`) reports no errors;
  every command in the doc was run once (`skgen -h`, the quick-start line on C with `-d`, one `OMP_NUM_THREADS`
  run) and matches.
- [ ] **Step 4: Commit**

```bash
git add doc/usage.rst doc/input.txt README.rst
git commit -m "doc: user guide (programs, skdef.hsd, sktwocnt/slateratom inputs, MPI/OpenMP)"
```
