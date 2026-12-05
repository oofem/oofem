# OOFEM performance benchmarks

These scripts measure the performance of OOFEM builds reproducibly. They are used to compare code
changes aimed at performance (data locality, threading, batched evaluation, GPU offload) against a
committed baseline. The scripts also check that the changes do not alter the results.

| Script | Purpose |
|---|---|
| `gen_cube.py` | Generates a scalable benchmark problem: a cube with N×N×N cells. |
| `run_bench.py` | Runs a grid of problems (element type × size × number of threads). It records timings and metadata in JSON Lines. |
| `compare.py timings` | Compares two `run_bench.py` record files, including wall time, phase times, speedups and IP throughput. |
| `compare.py results` | Compares two result files of the json export module, for example 1 thread vs. N threads, or two builds. |

## Problems

`gen_cube.py --elem` selects the problem:

- `lspace`: 8-node hexahedra in nonlinear statics with the isotropic damage model `idm1`. It uses
  Mazars equivalent strain and exponential cohesive-crack softening. The cube is loaded in uniaxial
  tension under displacement control. The middle cell layer has a slightly lower damage threshold,
  so damage localizes there deterministically.
- `ltrspace`: the same problem with linear tetrahedra, 6 per cell.
- `tmbrick11`: an MPM thermo-mechanical transient problem (`mpmnonstationaryproblem`, `tmm` material).

Other options:

- `--solver {skyline,iml,pardiso,petsc}` selects the linear solver.
- `--regime {mnr,fullnr}` selects the Newton variant:
  - `mnr` is modified Newton-Raphson. The tangent is assembled once per step, so internal forces
    (constitutive evaluation) dominate.
  - `fullnr` rebuilds the tangent in every iteration, so assembly and the linear solve dominate.
- `--profileopt` renumbers equations with Sloan's algorithm.

## Build

Use an optimized build with the phase timers enabled:

```
cmake -S . -B build-perf -DCMAKE_BUILD_TYPE=Release -DUSE_OPENMP_PARALLEL=ON -DUSE_PERF_SCOPES=ON \
      -DUSE_SM=ON -DUSE_TM=ON -DUSE_MPM=ON
cmake --build build-perf -j 8 --target oofem
```

`USE_PERF_SCOPES` enables `OOFEM_PERF_SCOPE` timers (`src/core/perfscope.h`) for these phases:

| Scope | Measures |
|---|---|
| `nr.solve` | The whole Newton solution of a step. |
| `nr.internal` | Internal forces, which means constitutive evaluation in all integration points. |
| `nr.tangent` | The tangent matrix. |
| `nr.linsolve` | The linear solver. |
| `asm.matrix` | All matrix assemblies. |
| `asm.vector` | All vector assemblies. |
| `em.update` | Committing the converged state. |
| `em.output` | Output. |
| `em.numbering` | Equation numbering. |

Times are inclusive, so nested scopes are also counted in their parents. At the end of the
analysis they are printed to the log, or written to the file named by the environment variable
`OOFEM_PERF_JSON`. `run_bench.py` sets that variable.

## Typical use

```
# baseline of the current code
tools/bench/run_bench.py --oofem build-perf/oofem --elem lspace tmbrick11 --n 16 32 \
    --threads 1 4 8 --repeat 3 --workdir /tmp/bench_base -o base.jsonl

# ... change the code, rebuild, run the same grid into new.jsonl ...

tools/bench/compare.py timings base.jsonl new.jsonl
tools/bench/compare.py results /tmp/bench_base/lspace_n16_skyline_mnr/results_t1_r0.jsonl \
                               /tmp/bench_new/lspace_n16_skyline_mnr/results_t1_r0.jsonl
```

Each run keeps its exported results as `results_t<threads>_r<repeat>.jsonl` in the problem
directory, so results of different thread counts or builds can be compared.

`--perf` wraps every run in `perf stat`, which records cycles, instructions and cache misses. This
requires `perf` and permission to read the hardware counters (`/proc/sys/kernel/perf_event_paranoid`).

Each record stores:

- the git commit of the source tree;
- the main CMake settings of the build;
- the CPU model;
- the number of NR iterations.

If two runs differ in the number of NR iterations, their timings are not comparable;
`compare.py timings` warns about it.

## Correctness checks

A performance change must not change the results:

- With 1 thread, the output should be identical to the reference.
- With several threads, the summation order of assembled quantities changes, so differences
  up to the order of 1e-12 relative are expected.

`compare.py results` scales each difference by the largest magnitude of the same quantity, for
example all z-displacements.

## Baselines

`baselines/` keeps the committed reference measurements that later changes are compared against
(`compare.py timings baselines/<file> new.jsonl`). Timings are only comparable on the same machine
and build settings, which every record stores (`machine`, `cmake`, `git`); on another machine,
rebuild the baseline commit and rerun the same grid first.

| File | Content |
|---|---|
| `m0_i9-9900K.jsonl` | M0 baseline (commit f10f3cff2): `lspace`, `ltrspace`, `tmbrick11` × N = 8, 12, 16 × 1, 4, 8 threads, skyline, `mnr`, median of 3 runs. |
| `m0_hw_i9-9900K.jsonl` | The same grid, one run each, with `--perf` hardware counters (no LLC events: not available in the VM). |

Both were measured on an Intel i9-9900K, KVM virtual machine with 8 vCPUs, GCC 13.3, Release build
with `USE_OPENMP_PARALLEL` and `USE_PERF_SCOPES`. N is limited to 16 because the skyline solver
dominates (and runs out of memory) at larger sizes. The `results` paths in the records point to
the machine where they were measured and are informational only.
