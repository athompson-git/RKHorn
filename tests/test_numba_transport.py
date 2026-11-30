"""Tests optional BNB transport against the scalar model."""

import contextlib
import io
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from benchmarks._reference import inputs, python_batch
from rkhorn import ChargedPionFluxMiniBooNE, RKHorn
from simulate_miniboone_meson_fluxes import run_chunk

numba = pytest.importorskip("numba")
from numba_transport import transport


@pytest.mark.parametrize("species", ["pi_plus", "pi_minus", "k_plus"])
@pytest.mark.parametrize("geometry", ["g4bnb", "digitized"])
def test_material_and_charge(species: str, geometry: str) -> None:
    """Checks material crossings, current signs and stopping."""
    sim = ChargedPionFluxMiniBooNE(
        meson_species=species, geometry=geometry, n_samples=1,
        horn_current=-174. if species == "pi_minus" else 174.,
    )
    horn = sim.rksolver
    rows = np.array([
        [0., 0., .25, 0., 0., 1., np.inf],
        [.0139, 0., .25, 0., 0., 1100., np.inf],
        [.022, 0., .25, 10., 0., 900., np.inf],
        [.008, 0., .02, 0., 0., 1100., np.inf],
        [0., 0., -.005, 0., 0., -1000., np.inf],
        [0., 0., .25, 0., 0., 2500., 0.],
    ])
    for absorption in (None, "inelastic", "reaction"):
        horn.absorption = absorption
        horn.skin_depth = None if absorption is None else .0014
        before = numba.get_num_threads()
        actual = transport(horn, rows, min(2, numba.config.NUMBA_NUM_THREADS))
        assert numba.get_num_threads() == before
        ref = python_batch(horn, rows, sim.charge)
        np.testing.assert_array_equal(ref[:, 7:], actual[:, 7:])
        np.testing.assert_allclose(
            ref[:, :7], actual[:, :7], rtol=3e-10, atol=1e-10,
        )


def test_step_limit_and_order() -> None:
    """Checks the legacy step cap without reversing row order."""
    horn = RKHorn(horn_current=0.)
    rows = np.array([
        [1., 0., .25, 1., 0., 0., np.inf],
        [1., 0., .25, 0., 0., 100., 0.],
    ])
    expected = python_batch(horn, rows, 1.)
    out = transport(horn, rows, 1)
    np.testing.assert_array_equal(out[:, 7], [5, 1])
    assert out[0, 8] == 10001
    np.testing.assert_array_equal(out[:, 7:], expected[:, 7:])
    np.testing.assert_allclose(out[:, :7], expected[:, :7])


@pytest.mark.parametrize("species", ["pi_plus", "pi_minus", "k_plus"])
@pytest.mark.parametrize("keep_all", [False, True])
def test_seeded_cli_record(species: str, keep_all: bool) -> None:
    """Checks the record produced by the CLI's worker."""
    current = -174. if species == "pi_minus" else 174.
    job = (species, current, 128, 4182, .6, keep_all)
    reference = run_chunk(job)
    actual = run_chunk(job, "numba", min(2, numba.config.NUMBA_NUM_THREADS))
    assert reference["meta"] == actual["meta"]
    assert reference["weight"].size > 0
    for key in reference.keys() - {"meta"}:
        np.testing.assert_allclose(reference[key], actual[key], rtol=2.e-7)


def test_validation() -> None:
    """Checks invalid inputs and forbids custom solvers."""
    sim, rows, _ = inputs("pi_plus", 2, 721)
    horn = sim.rksolver
    assert transport(horn, rows[:0]).shape == (0, 9)
    with pytest.raises(ValueError, match="shape"):
        transport(horn, rows[:, :6])
    with pytest.raises(ValueError, match="worker count"):
        transport(horn, rows, 0)
    for value in (np.nan, -np.inf, -1.):
        changed = rows.copy()
        changed[0, 6] = value
        with pytest.raises(ValueError, match="track"):
            transport(horn, changed)
    with pytest.raises(ValueError, match="unknown transport backend"):
        ChargedPionFluxMiniBooNE(transport_backend="other")

    class _CustomHorn(RKHorn):
        pass

    with pytest.raises(TypeError, match="BNB"):
        transport(_CustomHorn(), rows)


def test_seeded_full_precision() -> None:
    """Checks post-horn floats without float32 serialization."""
    outputs = []
    for backend in ("python", "numba"):
        np.random.seed(4181)
        sim = ChargedPionFluxMiniBooNE(n_samples=512, transport_backend=backend)
        with contextlib.redirect_stderr(io.StringIO()):
            sim.simulate()
        outputs.append(sim.decayed_flux_array())
    np.testing.assert_allclose(outputs[0], outputs[1], rtol=3e-10, atol=1e-10)


def test_cli_writes_same_sample(tmp_path: Path) -> None:
    """Runs both command-line modes and reads their files."""
    import flux_io

    launcher = (
        "import os, flux_io; "
        "flux_io.PICKLE_DIR = os.environ['RKHORN_TEST_OUTPUT']; "
        "from simulate_miniboone_meson_fluxes import main; main()"
    )
    outputs = []
    for backend in ("python", "numba"):
        output = tmp_path / backend
        command = [
            sys.executable, "-c", launcher, "--backend", backend,
            "--n", "96", "--chunks", "2", "--seed", "182",
            "--species", "pi_plus", "--in-volume-only",
        ]
        subprocess.run(
            command, cwd=Path(__file__).resolve().parents[1], check=True,
            env={**os.environ, "RKHORN_TEST_OUTPUT": str(output)},
        )
        saved, = output.glob("*.pkl")
        outputs.append(flux_io.load_meson_pickle(str(saved)))
    ref, actual = outputs
    assert ref["meta"] == actual["meta"]
    assert ref["meta"]["n_samples"] == 96
    for key in ref.keys() - {"meta"}:
        np.testing.assert_allclose(ref[key], actual[key], rtol=2.e-7)
