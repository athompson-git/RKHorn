# DUNE three-horn transport: first pass

This is an opt-in RKHorn transport prototype for **injected charged mesons**.
It does not predict a DUNE neutrino flux or replace the engineered G4LBNF
geometry. The existing MiniBooNE/BNB path is unchanged.

## Geometry and provenance

[Mary Bishai's NuFact 2018 presentation, pp. 18 and 20](https://indico.phys.vt.edu/event/34/contributions/725/attachments/535/656/nufact18_bishai.pdf#page=18)
shows the profile parameterization and a numerical CP-optimized example at
297 kA. This single historical parameter set supplies the lengths, radii,
segment fractions, and nominal current below. The
[LBNF beamline presentation, p. 25](https://conference-indico.kek.jp/event/16/contributions/295/attachments/61/67/170918-05-Papadimitriou-LBNF-BeamlineOverview.pdf#page=25)
also lists the reference z positions.

| Horn | Start z (m) | Length (m) | Inner conductor field-side radii (mm) | Outer conductor cavity radius (mm) |
|---|---:|---:|---|---:|
| A | 0.000 | 2.218 | 43 / 33 | 369 |
| B | 2.956 | 3.932 | 159 / 81 / 225 | 634 |
| C | 17.806 | 2.184 | 284 / 131 / 362 | 634 |

The table in `data/dune_horns_nufact2018.txt` uses absolute beam-axis z and
four radii in centimeters, followed by horn ID. The bridge maps the reported
reference positions to upstream starts. It interprets R1–R3 in beam order
as the inner conductor's field-facing radii and uses piecewise-linear
segments, with fraction vectors A = (0.53), B = (0.31, 0.22, 0.02, 0.16), and
C = (0.20, 0.09, 0.07, 0.35). Each vector lists successive segment lengths in
units of full horn length; the remainder is the downstream flat section
for B/C or the downstream taper for A. The C sketch calls its final taper
F5C while its parameter table calls it F4. The A schematic is not to scale;
the model follows the numeric R1/R2 order.

Wall thicknesses (3 mm inner and 10 mm outer, radial) are **assumptions**, not
measured DUNE dimensions. Horns are coaxial, with a hard-edge azimuthal
field `B_phi = mu0 I/(2 pi r)` between the conductors and zero field in the
gaps. There is no current diffusion, return-current penetration, fringe
field, or end-plate model. Aluminum ionization loss can be disabled.
The model applies no hadronic absorption. The longitudinal tracking region
ends at the exit of horn C (19.990 m), not at the end of a decay volume.
Graphite production/secondary interactions, target hardware, gas, decay-pipe
acceptance and any detector fold are out of scope. Do not use the BNB
Sanford–Wang or Feynman-scaling inputs as DUNE production inputs.

## Run a track

From the repository root:

```python
from dune_horns import DUNEThreeHorn

horn = DUNEThreeHorn(horn_current=297.0, include_aluminum=False)
horn.set_new_particle(
    r0=[0.12, 0.0, 0.0],
    p0=[0.0, 0.0, 10_000.0],
    charge=1.0,
    proper_time=float("inf"),
)
horn.simulate(discard_history=True)
print(horn.z[-1], horn.px[-1], horn.pz[-1])
```

Positions and momenta are meters and MeV/c. The injected track above
disables decay to isolate transport; omit the proper-time override for
normal RKHorn decay sampling. Use zero or negative current for controls.
The inherited step cap can stop slow tracks or very fine steps. The prototype
raises an error for a capped track instead of treating it as an exit.

The inherited radial interpolation methods are defined on active horn
sections only; use `active_horn(z)` before interpreting a radius. Field
and material evaluation already apply this check.

Run `python -m pytest -q tests` for geometry, field/gap, polarity,
transport and existing BNB tests. The next geometry step is to obtain the
versioned G4LBNF profiles/placements, compare identical trajectories, and
only then compare a vintage-matched G4LBNF flux with compatible hadron
production and decay inputs.
