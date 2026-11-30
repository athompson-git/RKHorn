"""Times the CLI simulation path plus a detector spectrum."""

import argparse
import json
import os
import statistics
import subprocess
import sys
from time import perf_counter
from typing import Any

import numpy as np

from constants import M_K, M_PI
from flux_io import flux_array
from rkhorn import disc_averaged_flux
from simulate_miniboone_meson_fluxes import NOMINAL_CURRENT, simulate_samples


def _run(backend: str, count: int, workers: int) -> dict[str, Any]:
    measured = []
    spectra = []
    for species in ("pi_plus", "pi_minus", "k_plus"):
        start = perf_counter()
        record, = simulate_samples(
            [(species, NOMINAL_CURRENT[species])], count, workers,
            4181, np.pi / 2, True, backend,
            workers if backend == "numba" else 1,
        )
        mass = M_K if species == "k_plus" else M_PI
        energy, weight = disc_averaged_flux(flux_array(record), m_meson=mass)
        edges = np.r_[np.linspace(0., 7500., 151), np.inf]
        hist = np.histogram(energy, bins=edges, weights=weight)[0]
        measured.append(perf_counter() - start)
        spectra.append(hist.tolist())
    return {"species_s": measured, "spectra": spectra}


def main() -> None:
    """Reports matched full-run timings and flux differences."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tracks", type=int, default=5000)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--backend", choices=("python", "numba"))
    args = parser.parse_args()
    if (args.tracks < args.workers or args.workers < 1 or args.repeats < 1
            or args.tracks % args.workers):
        parser.error("require divisible tracks, positive workers and repeats")
    if args.backend:
        if args.backend == "numba":
            _run("numba", 4 * args.workers, args.workers)
        print(json.dumps(_run(args.backend, args.tracks, args.workers)))
        return
    durations = {"python": [], "numba": []}
    paired_speedups = []
    max_relative_l1 = 0.
    for repeat in range(args.repeats):
        spectra = {}
        order = ("python", "numba") if repeat % 2 == 0 else ("numba", "python")
        for backend in order:
            cmd = [
                sys.executable, "-m", "benchmarks.numba_cli",
                "--tracks", str(args.tracks), "--workers", str(args.workers),
                "--backend", backend,
            ]
            run = json.loads(subprocess.check_output(cmd))
            durations[backend].append(run["species_s"])
            spectra[backend] = np.asarray(run["spectra"])
        norm = np.abs(spectra["python"]).sum(axis=1)
        if not (norm > 0.).all():
            raise AssertionError("empty weighted spectrum")
        diff = np.abs(spectra["numba"] - spectra["python"]).sum(axis=1) / norm
        max_relative_l1 = max(max_relative_l1, float(diff.max()))
        if max_relative_l1 > 1.e-7:
            raise AssertionError(f"CLI flux regression: {max_relative_l1:g}")
        paired_speedups.append(
            sum(durations["python"][-1]) / sum(durations["numba"][-1])
        )
    print(json.dumps({
        "tracks_per_species": args.tracks, "workers": args.workers,
        "chunks_per_species": args.workers, "base_seed": 4181,
        "species_order": ["pi_plus", "pi_minus", "k_plus"],
        "cpu_affinity": sorted(os.sched_getaffinity(0))
        if hasattr(os, "sched_getaffinity") else None,
        "repeats": args.repeats, "runs_s": durations,
        "summed_median_s": {
            k: statistics.median(sum(row) for row in v)
            for k, v in durations.items()
        },
        "max_relative_l1": max_relative_l1,
        "median_paired_speedup": statistics.median(paired_speedups),
    }, indent=2))


if __name__ == "__main__":
    main()
