"""Shared inputs and parity checks for BNB transport."""

from contextlib import redirect_stderr
import io
from typing import Any

import numpy as np
from numpy.typing import NDArray

from rkhorn import ChargedPionFluxMiniBooNE, disc_averaged_flux

Array = NDArray[np.float64]
SPECIES = ("pi_plus", "pi_minus", "k_plus")


def _sim(species: str, count: int) -> ChargedPionFluxMiniBooNE:
    current = -174. if species == "pi_minus" else 174.
    return ChargedPionFluxMiniBooNE(
        meson_species=species, n_samples=count, n_pot=1,
        horn_current=current,
    )


def inputs(
    species: str, count: int, seed: int
) -> tuple[ChargedPionFluxMiniBooNE, Array, tuple[Any, ...]]:
    """Creates upstream-sampled and reproducible inputs."""
    np.random.seed(seed)
    sim = _sim(species, count)
    sim.simulate_beam_spot()
    sim.meson_flux_pre_horn = sim.charged_meson_flux_mc(
        p_min=.01, p_max=7.5, theta_min=0., theta_max=np.pi / 2,
    )
    state = np.random.get_state()
    phi = np.random.uniform(0., 2 * np.pi, count)
    proper = sim.meson_lifetime * np.random.exponential(1., count)
    p, theta, _ = sim.meson_flux_pre_horn.T
    tracks = np.column_stack((
        sim.x0, sim.y0, sim.z0, p * np.cos(phi) * np.sin(theta),
        p * np.sin(phi) * np.sin(theta), p * np.cos(theta), proper,
    ))
    return sim, tracks, state


def python_batch(horn: Any, tracks: Array, charge: float) -> Array:
    """Returns reference endpoints in batch output order."""
    out = np.empty((len(tracks), 9))
    for i, row in enumerate(tracks):
        horn.set_new_particle(
            r0=row[:3], p0=row[3:6], charge=charge, proper_time=row[6],
        )
        horn.simulate(discard_history=True)
        p = [horn.px[-1], horn.py[-1], horn.pz[-1]]
        r = [horn.x[-1], horn.y[-1], horn.z[-1]]
        if horn.captured:
            status = 2
        elif not any(p):
            status = 3
        elif horn.decay_pos is not None:
            status = 1
        elif r[2] > horn.horn_end:
            status = 0
        elif r[2] < 0:
            status = 4
        else:
            status = 5
        out[i] = [*r, *p, horn.optical_depth, status, horn.n_steps]
    return out


def _job(job: tuple[str, Array]) -> Array:
    species, tracks = job
    sim = _sim(species, len(tracks))
    return python_batch(sim.rksolver, tracks, sim.charge)


class _Replay:
    def __init__(
        self, horn: Any, tracks: Array, endpoints: Array, verify: bool
    ) -> None:
        self.horn = horn
        self.tracks = tracks
        self.results = endpoints
        self.index = 0
        self.verify = verify

    def __getattr__(self, name: str) -> Any:
        return getattr(self.horn, name)

    def set_new_particle(
        self, r0: list[float], p0: list[float],
        charge: float, proper_time: float,
    ) -> None:
        """Verifies that upstream replays the same draw."""
        del charge
        if self.verify:
            np.testing.assert_allclose(
                [*r0, *p0, proper_time], self.tracks[self.index],
                rtol=1e-14, atol=0.,
            )
        row = self.results[self.index]
        self.index += 1
        self.x, self.y, self.z, self.px, self.py, self.pz = (
            [v] for v in row[:6]
        )
        self.optical_depth = row[6]
        self.captured = row[7] == 2
        self.decay_pos = row[:3].tolist() if row[7] in (1, 2, 3) else None

    def simulate(self, discard_history: bool = True) -> None:
        """Uses the already computed endpoint."""
        del discard_history


def spectrum(
    sim: ChargedPionFluxMiniBooNE,
    tracks: Array,
    state: tuple[Any, ...],
    endpoints: Array,
    verify: bool = True,
) -> Array:
    """Reuses upstream projection and weighted flux."""
    horn = sim.rksolver
    sim.rksolver = _Replay(horn, tracks, endpoints, verify)
    np.random.set_state(state)
    try:
        with redirect_stderr(io.StringIO()):
            sim.focus_pions()
    finally:
        sim.rksolver = horn
    energies, weights = disc_averaged_flux(
        sim.decayed_flux_array(), m_meson=sim.meson_mass,
    )
    edges = np.r_[np.linspace(0., 7500., 151), np.inf]
    return np.histogram(energies, bins=edges, weights=weights)[0]


def validate(
    reference: Array, native: Array, serial: Array,
    sim: ChargedPionFluxMiniBooNE, tracks: Array, state: tuple[Any, ...],
) -> dict[str, float]:
    """Checks transport, worker determinism and flux."""
    np.testing.assert_array_equal(serial, native)
    np.testing.assert_array_equal(reference[:, 7:], native[:, 7:])
    np.testing.assert_allclose(
        reference[:, :7], native[:, :7], rtol=3e-10, atol=1e-10,
    )
    ref = spectrum(sim, tracks, state, reference)
    candidate = spectrum(sim, tracks, state, native)
    normalization = float(np.abs(ref).sum())
    if normalization <= 0:
        raise AssertionError("validation has no weighted neutrino events")
    diff = float(np.abs(ref - candidate).sum() / normalization)
    if diff > 1e-8:
        raise AssertionError(f"binned spectrum mismatch: {diff:g}")
    err = np.max(np.abs(reference[:, :7] - native[:, :7]), axis=0)
    return {
        "max_position_error_m": float(err[:3].max()),
        "max_momentum_error_mev": float(err[3:6].max()),
        "max_depth_error": float(err[6]),
        "flux_l1_fraction": diff,
        "weighted_flux_sum": normalization,
    }
