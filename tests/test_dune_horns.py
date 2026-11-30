"""Checks DUNE geometry and transport independently."""

import math

import numpy as np
import pytest

from dune_horns import DUNEThreeHorn
from rkhorn import RKHorn


def test_horn_windows_and_profile() -> None:
    """Checks published lengths, starts and bore radii."""
    horn = DUNEThreeHorn()
    expected = ((0.0, 2.218), (2.956, 6.888), (17.806, 19.990))
    np.testing.assert_allclose(horn.horn_windows, expected)
    np.testing.assert_allclose(horn.inner_radius(5.08), 0.081)
    np.testing.assert_allclose(horn.inner_radius(18.50), 0.131)
    np.testing.assert_allclose(horn.outer_radius(1.0), 0.369)
    np.testing.assert_allclose(horn.outer_radius(4.0), 0.634)
    assert np.all(np.diff(horn.horn_profile[:, 0]) > 0)
    assert np.all(np.diff(horn.horn_profile[:, 1:5], axis=1) > 0)


@pytest.mark.parametrize("z, label", [(1.0, "A"), (5.0, "B"), (19.0, "C")])
def test_fields_and_polarity(z: float, label: str) -> None:
    """Checks 1/r fields and reversal in each horn."""
    radius = 0.3
    field_t = 2e-7 * 297_000.0 / radius
    horn = DUNEThreeHorn()
    assert horn.active_horn(z) == label
    np.testing.assert_allclose(horn.bfield(radius, 0, z), [0, field_t, 0])
    np.testing.assert_allclose(horn.bfield(0, radius, z), [-field_t, 0, 0])
    reversed_horn = DUNEThreeHorn(horn_current=-297.0)
    np.testing.assert_allclose(
        reversed_horn.bfield(radius, 0, z),
        [0, -field_t, 0],
    )
    np.testing.assert_array_equal(horn.bfield(0.0, 0.0, z), [0, 0, 0])
    np.testing.assert_array_equal(horn.bfield(1.0, 0.0, z), [0, 0, 0])


@pytest.mark.parametrize("z", [-0.01, 2.5, 10.0, 20.0])
def test_gaps_have_no_field_or_material(z: float) -> None:
    """Checks both inter-horn gaps and outside the line."""
    horn = DUNEThreeHorn()
    assert horn.active_horn(z) is None
    np.testing.assert_array_equal(horn.bfield(0.3, 0, z), [0, 0, 0])
    assert horn.material_at(0.3, z) is None


def test_material_does_not_use_bnb_target() -> None:
    """Checks wall material and separate BNB geometry."""
    horn = DUNEThreeHorn()
    for radius in (0.0415, 0.374):
        assert horn.material_at(radius, 1.0)["name"] == "Al"
    assert horn.material_at(0.15, 1.0) is None
    assert horn.material_at(0.001, 0.1) is None
    assert RKHorn().material_at(0.001, 0.1)["name"] == "Be"
    without_aluminum = DUNEThreeHorn(include_aluminum=False)
    assert without_aluminum.material_at(0.0415, 1.0) is None


def _track(current: float, step: float) -> DUNEThreeHorn:
    horn = DUNEThreeHorn(
        horn_current=current,
        step_size_ns=step,
        include_aluminum=False,
    )
    horn.set_new_particle(
        r0=[0.12, 0.0, 0.0],
        p0=[0.0, 0.0, 10_000.0],
        charge=1.0,
        proper_time=math.inf,
    )
    horn.simulate(discard_history=True)
    assert horn.horn_end <= horn.z[-1] <= horn.horn_end + 0.30 * step
    assert horn.decay_pos is None
    return horn


def test_transport_current_off_and_focusing() -> None:
    """Checks end-to-end drift and magnetic focusing."""
    drift = _track(0.0, 0.05)
    assert drift.x[-1] == pytest.approx(0.12)
    assert drift.px[-1] == 0.0
    assert drift.pz[-1] == 10_000.0

    nominal = _track(297.0, 0.02)
    refined = _track(297.0, 0.01)
    assert nominal.px[-1] < 0
    assert nominal.px[-1] == pytest.approx(refined.px[-1], rel=0.03)
    assert math.hypot(nominal.px[-1], nominal.pz[-1]) == pytest.approx(
        10_000.0,
        rel=1e-8,
    )


def test_step_cap_cannot_look_like_exit() -> None:
    """Checks that a capped track fails explicitly."""
    horn = DUNEThreeHorn(horn_current=0.0, step_size_ns=0.001)
    horn.set_new_particle(p0=[0, 0, 10000], proper_time=math.inf)
    with pytest.raises(RuntimeError, match="step limit"):
        horn.simulate(discard_history=True)
