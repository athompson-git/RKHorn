"""Times paired Python and Numba BNB workloads."""

import argparse
from collections.abc import Callable
from multiprocessing import get_context
from multiprocessing.pool import Pool
import importlib.metadata
import json
import os
import platform
from random import Random
import statistics
import subprocess
import sys
import tempfile
import time
from typing import Any, TypeAlias

import numpy as np
from numpy.typing import NDArray

from benchmarks._reference import SPECIES, _job, inputs, python_batch
from benchmarks._reference import spectrum, validate
from rkhorn import RKHorn


Array = NDArray[np.float64]
Backend: TypeAlias = Callable[[RKHorn, Array, int], Array]


def _startup(count: int, workers: int) -> dict[str, float]:
    sim, tracks, _ = inputs("pi_plus", count, 4181)
    start = time.perf_counter()
    from numba_transport import transport

    import_s = time.perf_counter() - start
    start = time.perf_counter()
    transport(sim.rksolver, tracks, workers)
    return {
        "backend_import": import_s,
        "first_call": time.perf_counter() - start,
    }


def _startup_pair(count: int, workers: int) -> dict[str, dict[str, float]]:
    command = [
        sys.executable, "-m", "benchmarks.numba_bnb", "--startup-only",
        "--tracks", str(count), "--workers", str(workers),
    ]
    with tempfile.TemporaryDirectory() as cache:
        env = dict(os.environ, NUMBA_CACHE_DIR=cache)
        return {
            key: json.loads(subprocess.check_output(command, env=env))
            for key in ("clean_cache", "populated_cache")
        }


def _workload(
    species: str, count: int, workers: int, repeats: int,
    pool: Pool, numba_backend: Backend, seed: int,
) -> dict[str, Any]:
    def reference(horn: RKHorn, rows: Array, nworkers: int) -> Array:
        if nworkers == 1:
            return python_batch(horn, rows, sim.charge)
        chunks = [(species, batch) for batch in np.array_split(rows, nworkers)]
        return np.concatenate(pool.map(_job, chunks), axis=0)

    backends = {"python": reference, "numba": numba_backend}
    sim, tracks, rng_state = inputs(species, count, seed)
    ref = python_batch(sim.rksolver, tracks, sim.charge)
    pool.map(_job, [(species, tracks[:1])] * workers)
    checks = {
        name: validate(
            ref, transport(sim.rksolver, tracks, workers),
            transport(sim.rksolver, tracks, 1), sim, tracks, rng_state,
        )
        for name, transport in backends.items()
    }
    times: dict[str, list[float]] = {
        f"{name}_{key}": [] for name in backends for key in (
            "transport_1", "transport_workers", "pipeline",
            "sampling", "pipeline_transport", "projection_and_flux",
        )
    }
    order = list(backends)
    for repeat in range(repeats):
        sequence = order if repeat % 2 == 0 else order[::-1]
        for name in sequence:
            transport = backends[name]
            for key, threads in (("1", 1), ("workers", workers)):
                t0 = time.perf_counter()
                transport(sim.rksolver, tracks, threads)
                times[f"{name}_transport_{key}"].append(
                    time.perf_counter() - t0,
                )
        pipelines: dict[str, Array] = {}
        for name in sequence[::-1]:
            t0 = time.perf_counter()
            trial, rows, state = inputs(species, count, seed)
            t1 = time.perf_counter()
            endpoints = backends[name](trial.rksolver, rows, workers)
            t2 = time.perf_counter()
            binned = spectrum(trial, rows, state, endpoints, verify=False)
            t3 = time.perf_counter()
            times[f"{name}_sampling"].append(t1 - t0)
            times[f"{name}_pipeline_transport"].append(t2 - t1)
            times[f"{name}_projection_and_flux"].append(t3 - t2)
            times[f"{name}_pipeline"].append(t3 - t0)
            pipelines[name] = binned
        np.testing.assert_allclose(
            pipelines["numba"], pipelines["python"], rtol=1e-8, atol=1e-18,
        )
    ratios = {
        key: statistics.median([
            a / b for a, b in zip(times[f"python_{key}"], times[f"numba_{key}"])
        ])
        for key in ("transport_1", "transport_workers", "pipeline")
    }
    return {
        "species": species, "seed": seed, "tracks": count,
        "runs_s": times,
        "medians_s": {key: statistics.median(v) for key, v in times.items()},
        "median_paired_python_over_numba": ratios,
        "checks": checks,
    }


def main() -> None:
    """Runs parity and prints paired timing comparisons."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tracks", type=int, nargs="+", default=[500, 5000])
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=10)
    parser.add_argument("--species", choices=SPECIES, nargs="+",
                        default=list(SPECIES))
    parser.add_argument("--skip-startup", action="store_true")
    parser.add_argument("--startup-only", action="store_true",
                        help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not (
        1 <= args.workers <= 256 and min(args.tracks) >= args.workers
        and args.repeats >= 1
    ):
        parser.error("require tracks >= workers >= 1 and repeats >= 1")
    if args.startup_only:
        print(json.dumps(_startup(args.tracks[0], args.workers)))
        return
    os.environ.setdefault("NUMBA_NUM_THREADS", str(args.workers))
    startup = None
    if not args.skip_startup:
        startup = _startup_pair(max(args.tracks), args.workers)

    from numba import config, threading_layer
    from numba_transport import transport

    if config.NUMBA_NUM_THREADS < args.workers:
        parser.error("NUMBA_NUM_THREADS must be at least --workers")
    jobs = [
        (count, species) for count in args.tracks for species in args.species
    ]
    Random(147).shuffle(jobs)
    with get_context("spawn").Pool(args.workers) as pool:
        results = [
            _workload(
                species, count, args.workers, args.repeats, pool, transport,
                4181 + SPECIES.index(species),
            )
            for count, species in jobs
        ]
    print(json.dumps({
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "python": platform.python_version(),
        "scipy": importlib.metadata.version("scipy"),
        "cpu_affinity": sorted(os.sched_getaffinity(0))
        if hasattr(os, "sched_getaffinity") else None,
        "numpy": np.__version__,
        "numba": importlib.metadata.version("numba"),
        "llvmlite": importlib.metadata.version("llvmlite"),
        "threading_layer": threading_layer(),
        "workers": args.workers,
        "repeats": args.repeats,
        "numba_startup_s": startup,
        "results": sorted(
            results, key=lambda row: (row["tracks"], row["seed"]),
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
