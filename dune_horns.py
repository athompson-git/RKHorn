"""Historical three-horn LBNF transport prototype."""

import math

import numpy as np

if __package__:
    from .rkhorn import RKHorn
else:
    from rkhorn import RKHorn


class DUNEThreeHorn(RKHorn):
    """Transports injected mesons in the NuFact18 layout."""

    def __init__(
        self,
        horn_current: float = 297.0,
        step_size_ns: float = 0.05,
        include_aluminum: bool = True,
    ) -> None:
        """Loads the three-horn profile and disables BNB material."""
        if not math.isfinite(horn_current):
            raise ValueError("Horn current must be finite (kA).")
        if not math.isfinite(step_size_ns) or step_size_ns <= 0.0:
            raise ValueError("Step size must be positive and finite (ns).")

        super().__init__(
            horn_current=horn_current,
            step_size_ns=step_size_ns,
            horn_geometry_file="data/dune_horns_nufact2018.txt",
            target_radius=0.0,
            target_length=0.0,
            absorption=None,
            skin_depth=None,
            sleeve=False,
            fins=False,
        )
        self.include_aluminum = include_aluminum
        windows = []
        for horn_id in (1, 2, 3):
            is_horn = self.horn_radius_by_z[:, 5] == horn_id
            positions = self.horn_profile[is_horn, 0]
            windows.append((float(positions[0]), float(positions[-1])))
        self.horn_windows = tuple(windows)

    def active_horn(self, z: float) -> str | None:
        """Returns the horn containing z, in beam-axis meters."""
        for name, (start, end) in zip("ABC", self.horn_windows):
            if start <= z <= end:
                return name
        return None

    def bfield(self, x: float, y: float, z: float) -> np.ndarray:
        """Returns the field in tesla at a point in meters."""
        if self.active_horn(z) is None:
            return np.zeros(3)
        return super().bfield(x, y, z)

    def material_at(
        self,
        r: float,
        z: float,
        x: float | None = None,
        y: float | None = None,
    ) -> dict | None:
        """Returns aluminum in the modeled conductor walls."""
        if not self.include_aluminum or self.active_horn(z) is None:
            return None
        return super().material_at(r, z, x, y)

    def simulate(self, discard_history: bool = False) -> None:
        """Runs transport and rejects a step-limited track."""
        super().simulate(discard_history=discard_history)
        if self.decay_pos is None and 0.0 <= self.z[-1] <= self.horn_end:
            raise RuntimeError(
                "Transport hit RKHorn's step limit before exit or decay."
            )
