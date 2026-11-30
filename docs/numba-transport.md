# Optional Numba transport for the Booster Neutrino Beam

Enable `transport_backend="numba"` on `ChargedPionFluxMiniBooNE` to
compile the endpoint-only RK4 loop and run independent mesons in parallel.
The default remains `"python"` and does not import Numba. This is BNB
transport, not a multi-horn or DUNE model. Both the G4BNB and digitized
BNB geometries are supported. Full trajectory histories always use Python.

From the repository root, install the optional dependencies and run:

```sh
python -m pip install -r requirements-numba.txt
python simulate_miniboone_meson_fluxes.py --backend numba --numba-workers 4 \
    --species pi_plus pi_minus k_plus --n 5000 --chunks 2
```

Numba needs compatible wheels, but no Rust installation. Set
`NUMBA_NUM_THREADS` before starting Python if limiting its pool; request
no more workers than that limit. The usual output paths and column format
are unchanged. As with the Python CLI, these commands write the requested
sample files; use a separate checkout to keep existing local samples.
The Numba CLI processes chunks sequentially, with parallel tracks *within*
each chunk. This avoids nested pools and preserves the per-chunk seeds.
Choose an event count divisible by the chunk count as for the Python CLI.

For a notebook or script, pass `transport_backend="numba"` and
`transport_workers=4` to the usual simulator constructor, then call
`simulate()` and `meson_record()` as usual. Repeated calls amortize the
first-call compilation cost, which is measured separately below.

## What is accelerated and what stays in Python?

Numba implements the existing half-drift, fixed-field RK4 update,
material energy loss and attenuation, and proper-time/stopping rules.
It reads the horn profile, current, target geometry, sleeve/fin switches,
skin depth and absorption mode from the solver, and uses the project's
material and cross-section tables. There is no fast-math approximation.
Each thread handles independent float64 tracks; results retain input order.
Sampling, free decay projection, geometry acceptance, air attenuation and
the calculation of the neutrino spectrum still run in upstream Python.

The standalone `numba_transport.transport(horn, tracks, workers=1)` takes
a built-in `RKHorn` and an (N, 7) float array. Columns are x, y, z (m);
px, py, pz (MeV/c); and remaining rest-frame lifetime (s, including
positive infinity). One batch shares mass and charge. The (N, 9) result
has final x, y, z, px, py, pz, optical depth, status and step count. Status
codes are 0 downstream exit, 1 decay during transport, 2 negative stop
(capture), 3 positive stop, 4 upstream exit, 5 step limit. The scalar
model checks its cap after stepping, so a capped track records 10,001
steps. Raw endpoints do not update the solver's last-track history.
Use the scalar solver for custom fields, materials or tracking histories.

## Reproduce the benchmark

```sh
NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 python -m benchmarks.numba_bnb \
    --tracks 500 5000 --workers 4 --repeats 10 > numba-benchmark.json
```

For each track count and species (π⁺, π⁻, K⁺), the harness reuses the
original seeds 4181, 4182 and 4183, nominal ±174 kA, 0.01–7.5 GeV/c and
0–π/2 production angles. It alternates backend order and reports all
timings, medians and paired speed ratios. The four-worker Python reference
uses a persistent process pool; Numba uses four threads in one process.
The timed full pipeline samples fresh identical tracks, transports them,
then replays the same upstream decay projection, disc-averaged neutrino
flux calculation and binning for both backends. The benchmark does not
time plots, file writes or every analysis workflow. Import and first-call
times with empty and populated JIT caches are measured in fresh processes,
after the standard Python simulation imports have loaded.

Before timing each workload, the harness requires exact match to the
scalar model's step counts and exit reasons; it checks endpoints, optical
depth, serial/threaded agreement, and the weighted spectrum. Unit tests
also compare native simulation records, filtering and CLI output against
Python. Passing these checks establishes numerical parity with RKHorn,
not independent agreement with data.

## Measured speed and parity on Linux x86-64

Four workers on AMD EPYC 9V74, ten paired warm repeats per workload.
Times in the table are medians for sampling through the binned detector
spectrum; speedup is the median paired Python/Numba ratio.

| Tracks | Species | Python (s) | Numba (s) | Speedup |
|---:|:---|---:|---:|---:|
| 500 | π⁺ | 0.182 | 0.030 | 6.11× |
| 500 | π⁻ | 0.170 | 0.029 | 5.59× |
| 500 | K⁺ | 0.134 | 0.026 | 4.69× |
| 5000 | π⁺ | 1.667 | 0.283 | 5.89× |
| 5000 | π⁻ | 1.586 | 0.282 | 5.76× |
| 5000 | K⁺ | 1.201 | 0.247 | 4.84× |

At 5,000 tracks/species, summing species medians gives 4.454 s for Python and
0.811 s for Numba (5.49×). All 16,500 tracks matched reference statuses and
step counts. The largest normalized L1 difference in the binned spectrum
was 1.60e-15. First call: 2.51 s with a clean cache, 0.20 s with a
populated cache (backend import additional). The [raw data](../benchmarks/numba-python-results.json)
include individual trials, cold-start details and stage timings. Compare
[the separate original Rust benchmark](../benchmarks/numba-rust.md).

A separate test uses the actual CLI simulation and record-merging functions
for four identical seeded chunks per species, then forms the disc-averaged
spectrum from the merged records. With 5,000 tracks/species, medians for
the three-species sum were 4.63 s for Python and 0.67 s for warm Numba;
median paired speedup 6.92× across three repeats. It includes Python pool
startup for each species but excludes interpreter launch, JIT warm-up and
file I/O. It uses the CLI proton momentum and per-chunk seeds rather than
the single-seed replay workload, so compare backends within each table.
[Raw CLI-path timings](../benchmarks/numba-cli-results.json). Reproduce with:

```sh
NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 python -m benchmarks.numba_cli \
    --tracks 5000 --workers 4 --repeats 3
```
