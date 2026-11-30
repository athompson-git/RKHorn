"""Runs endpoint-only BNB transport in Numba."""

from math import exp, isfinite, log, log10, pi, sqrt, tanh
from operator import index
from typing import NamedTuple

from numba import config, get_num_threads, njit, prange, set_num_threads
import numpy as np
from numpy.typing import NDArray

if __package__:
    from . import constants as units
    from .bethe_bloch import BERYLLIUM, ALUMINUM, K_FACTOR
    from .meson_physics import PION_XS_PARAMS
    from .rkhorn import RKHorn
else:
    import constants as units
    from bethe_bloch import BERYLLIUM, ALUMINUM, K_FACTOR
    from meson_physics import PION_XS_PARAMS
    from rkhorn import RKHorn

Array = NDArray[np.float64]
Vec3 = tuple[float, float, float]
_MATERIAL_KEYS = (
    "Z", "A", "rho", "I", "a", "k", "x0", "x1", "cbar", "delta0",
)


class _Config(NamedTuple):
    dt: float
    mass: float
    charge: float
    current: float
    skin: float
    radius: float
    length: float
    sleeve: bool
    fins: bool
    absorption: int
    xs_scale: float
    axes: Array
    tau: float
    mat: Array
    xs: Array
    start: float
    end: float


@njit(inline="always")
def _norm2(v: Vec3) -> float:
    x, y, z = v
    return x * x + y * y + z * z


@njit(inline="always")
def _shift(v: Vec3, w: Vec3, k: float) -> Vec3:
    return (v[0] + k * w[0], v[1] + k * w[1], v[2] + k * w[2])


@njit(inline="always")
def _force(
    p: Vec3, bx: float, by: float, m2: float, charge: float, dt: float
) -> Vec3:
    x, y, z = p
    k = charge / sqrt(_norm2(p) + m2)
    return (
        dt * (k * (0. * y - by * z)),
        dt * (k * (-0. * x + bx * z)),
        dt * (k * (by * x - bx * y)),
    )


@njit(inline="always")
def _rk(
    p: Vec3, bx: float, by: float, m2: float, charge: float, dt: float
) -> Vec3:
    k1 = _force(p, bx, by, m2, charge, dt)
    k2 = _force(_shift(p, k1, .5), bx, by, m2, charge, dt)
    k3 = _force(_shift(p, k2, .5), bx, by, m2, charge, dt)
    k4 = _force(_shift(p, k3, 1.), bx, by, m2, charge, dt)
    return (
        p[0] + (1. / 6.) * (k1[0] + 2. * k2[0] + 2. * k3[0] + k4[0]),
        p[1] + (1. / 6.) * (k1[1] + 2. * k2[1] + 2. * k3[1] + k4[1]),
        p[2] + (1. / 6.) * (k1[2] + 2. * k2[2] + 2. * k3[2] + k4[2]),
    )


@njit(inline="always")
def _fit(p: float, m2: float, i: int, j: int, xs: Array) -> float:
    theta, slope, a, b, n, c, nr, mr, gr = xs[i, j]
    res = nr * m2 * gr * gr / ((mr * mr - m2) ** 2 + m2 * gr * gr)
    turn_on = .5 * (1. + tanh(slope * (p - theta)))
    return max(res + turn_on * (a + b * p ** n + c * log(p) ** 2), 0.)


@njit(inline="always")
def _cross_section(
    p: float, material: int, charge: float, absorption: int, xs: Array
) -> float:
    p = max(p, .15)
    mp = p * 1e3
    m2 = (
        units.M_PI * units.M_PI + units.M_P * units.M_P
        + 2. * units.M_P * sqrt(mp * mp + units.M_PI * units.M_PI)
    ) * 1e-6
    i = material * 2 + int(charge < 0.)
    s = _fit(p, m2, i, 0, xs)
    return max(s - _fit(p, m2, i, 1, xs), 0.) if absorption == 1 else s


@njit(inline="always")
def _energy_loss(
    p: float, e: float, m: float, material: int, mat: Array,
) -> float:
    z, a, rho, imin, sa, sk, x0, x1, cbar, delta0 = mat[material]
    beta, gamma = p / e, e / m
    x = log10(p / m)
    high = 2. * log(10.) * x - cbar
    if x >= x1:
        delta = high
    elif x >= x0:
        delta = high + sa * (x1 - x) ** sk
    else:
        delta = delta0 * 10. ** (2. * (x - x0))
    num = 2. * units.M_E * (beta * gamma) ** 2
    tmax = num / (1. + 2. * gamma * units.M_E / m + (units.M_E / m) ** 2)
    term = .5 * log(num * tmax / imin ** 2) - beta * beta - .5 * delta
    return rho * K_FACTOR * (z / a) * (1. / beta ** 2) * term


@njit(inline="always")
def _radii(z: float, profile: Array) -> tuple[float, float, float, float]:
    last = len(profile) - 1
    if z <= profile[0, 0]:
        return profile[0, 1], profile[0, 2], profile[0, 3], profile[0, 4]
    if z >= profile[last, 0]:
        return (
            profile[last, 1], profile[last, 2],
            profile[last, 3], profile[last, 4],
        )
    lo, hi = 0, last
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if profile[mid, 0] <= z:
            lo = mid
        else:
            hi = mid
    f = (z - profile[lo, 0]) / (profile[hi, 0] - profile[lo, 0])
    return (
        profile[lo, 1] + (profile[hi, 1] - profile[lo, 1]) * f,
        profile[lo, 2] + (profile[hi, 2] - profile[lo, 2]) * f,
        profile[lo, 3] + (profile[hi, 3] - profile[lo, 3]) * f,
        profile[lo, 4] + (profile[hi, 4] - profile[lo, 4]) * f,
    )


@njit(inline="always")
def _material(
    r: float, x: float, y: float, z: float, inside: bool,
    radii: tuple[float, float, float, float], h: _Config,
) -> int:
    if r < h.radius and 0. <= z <= h.length:
        return 0
    if (
        h.sleeve
        and units.SLEEVE_INNER_RADIUS_M <= r <= units.SLEEVE_OUTER_RADIUS_M
        and units.SLEEVE_Z_MIN_M <= z <= units.SLEEVE_Z_MAX_M
    ):
        return 0
    in_fin_radius = units.FIN_INNER_RADIUS_M <= r <= units.SLEEVE_INNER_RADIUS_M
    if h.fins and in_fin_radius:
        local = z - units.FIN_FIRST_Z_M
        station, offset = divmod(local, units.FIN_PITCH_M)
        if 0 <= station < units.FIN_STATIONS and offset <= units.FIN_LENGTH_M:
            for i in range(3):
                c, s = h.axes[i, 0], h.axes[i, 1]
                along = x * c + y * s
                if (units.FIN_INNER_RADIUS_M <= along
                        <= units.FIN_OUTER_RADIUS_M):
                    if abs(y * c - x * s) <= 0.5 * units.FIN_THICKNESS_M:
                        return 0
    ai, ao, bi, bo = radii
    if inside and (ai <= r <= ao or bi <= r <= bo):
        return 1
    return -1


@njit(inline="always")
def _field(
    r: float, x: float, y: float,
    radii: tuple[float, float, float, float], h: _Config,
) -> tuple[float, float]:
    inner, outer, cavity, _ = radii
    if r <= inner or r > cavity or cavity <= outer:
        return 0., 0.
    if r > outer:
        fraction = 1.
    elif h.skin == 0.:
        return 0., 0.
    else:
        d = h.skin
        at_r = exp((r - outer) / d) * (r - d)
        at_inner = exp((inner - outer) / d) * (inner - d)
        fraction = (at_r - at_inner) / (outer - d - at_inner)
    b = units.MU0 * (h.current * fraction) / (2. * pi * r)
    return -b * y / r, b * x / r


@njit
def _propagate(
    track: Array, profile: Array, h: _Config, out: Array
) -> None:
    x, y, z, px, py, pz, proper = track
    p = (px, py, pz)
    end_z = h.end
    m2 = h.mass * h.mass
    charge = units.MEV_PER_KG * (h.charge * units.CHARGE_COULOMBS)
    half = .5 * h.dt * units.C_LIGHT * .01
    depth = 0.
    status = 5
    steps = 0
    for steps in range(1, 10_002):
        energy = sqrt(_norm2(p) + m2)
        mx = x + half * p[0] / energy
        my = y + half * p[1] / energy
        mz = z + half * p[2] / energy
        rm = sqrt(mx * mx + my * my)
        inside = h.start <= mz <= end_z
        radii = _radii(mz, profile) if inside else (0., 0., 0., 0.)
        if inside:
            bx, by = _field(rm, mx, my, radii, h)
            if bx != 0. or by != 0.:
                p = _rk(p, bx, by, m2, charge, h.dt)
        pn2 = _norm2(p)
        pn = sqrt(pn2)
        energy = sqrt(pn2 + m2)
        material = _material(rm, mx, my, mz, inside, radii, h)
        if material >= 0 and pn > 0.:
            step = (pn / energy) * units.C_LIGHT * h.dt
            if h.absorption:
                sigma = h.xs_scale * _cross_section(
                    pn / 1e3, material, h.charge, h.absorption, h.xs,
                )
                a, rho = h.mat[material, 1], h.mat[material, 2]
                depth += (units.AVOGADRO * rho / a) * sigma * 1e-27 * step
            loss = _energy_loss(pn, energy, h.mass, material, h.mat)
            de = abs(loss * step)
            ploss = sqrt(max(energy - de, h.mass) ** 2 - m2)
            scale = ploss / pn
            p = (scale * p[0], scale * p[1], scale * p[2])
            energy = sqrt(ploss * ploss + m2)
        x = mx + half * p[0] / energy
        y = my + half * p[1] / energy
        z = mz + half * p[2] / energy
        mag2 = _norm2(p)
        gamma = sqrt(sqrt(mag2) ** 2 + m2) / h.mass
        proper -= h.dt * h.tau / (gamma * h.tau)
        if mag2 <= 0.:
            status = 2 if h.charge < 0. else 3
        elif proper < 0.:
            status = 1
        elif z > end_z:
            status = 0
        elif z < 0.:
            status = 4
        else:
            continue
        break
    out[0], out[1], out[2] = x, y, z
    out[3], out[4], out[5] = p
    out[6], out[7], out[8] = depth, status, steps


@njit(cache=True, parallel=True, fastmath=False)
def _batch(tracks: Array, profile: Array, h: _Config) -> Array:
    out = np.empty((len(tracks), 9), dtype=np.float64)
    for i in prange(len(tracks)):
        _propagate(tracks[i], profile, h, out[i])
    return out


def _config(horn: RKHorn) -> _Config:
    if type(horn) is not RKHorn:
        raise TypeError("Numba supports only the built-in BNB RKHorn solver")
    charge = horn.q / units.CHARGE_COULOMBS
    skin = 0. if horn.skin_depth is None else horn.skin_depth
    if horn.absorption not in (None, "reaction", "inelastic"):
        raise ValueError("unsupported absorption mode")
    absorption = {None: 0, "reaction": 1, "inelastic": 2}[horn.absorption]
    axes = np.asarray(horn.fin_axes, dtype=np.float64, order="C").reshape(3, 2)
    scalars = tuple(float(v) for v in (
        horn.dt, horn.m, charge, horn.current, skin,
        horn.target_radius, horn.target_length, horn.xs_scale,
    ))
    if (
        not all(isfinite(v) for v in scalars)
        or charge not in (-1., 1.) or horn.dt <= 0. or horn.m <= 0.
        or min(scalars[4:]) < 0.
        or (horn.skin_depth is not None and skin == 0.)
        or not np.isfinite(axes).all()
        or not isfinite(horn.tau) or horn.tau <= 0.
        or not isfinite(horn.horn_start) or not isfinite(horn.horn_end)
        or horn.horn_end < horn.horn_start
    ):
        raise ValueError("unsupported horn configuration")
    material = np.asarray([
        [entry[k] for k in _MATERIAL_KEYS] for entry in (BERYLLIUM, ALUMINUM)
    ], dtype=np.float64)
    xs = np.asarray([
        [PION_XS_PARAMS[name, sign, k] for k in ("ine", "qel")]
        for name in ("Be", "Al") for sign in (1, -1)
    ], dtype=np.float64)
    return _Config(
        *scalars[:7], bool(horn.sleeve), bool(horn.fins), absorption,
        scalars[7], axes, horn.tau, material, xs,
        horn.horn_start, horn.horn_end,
    )


def transport(
    horn: RKHorn, tracks: Array, workers: int = 1,
) -> Array:
    """Returns position, momentum, depth, status and steps."""
    tracks = np.asarray(tracks, dtype=np.float64, order="C")
    if tracks.ndim != 2 or tracks.shape[1] != 7:
        raise ValueError("tracks must have shape (n, 7)")
    profile = np.asarray(horn.horn_profile, dtype=np.float64, order="C")
    if (
        profile.ndim != 2 or profile.shape[1] != 5 or len(profile) < 2
        or not np.isfinite(profile).all()
        or np.any(profile[1:, 0] < profile[:-1, 0])
    ):
        raise ValueError("invalid horn profile")
    if (
        not np.isfinite(tracks[:, :6]).all()
        or not np.any(tracks[:, 3:6] != 0., axis=1).all()
        or not np.all(tracks[:, 6] >= 0.)
    ):
        raise ValueError("invalid track state")
    workers = index(workers)
    if not 1 <= workers <= 256:
        raise ValueError("worker count must be between 1 and 256")
    h = _config(horn)
    if not len(tracks):
        return np.empty((0, 9))
    if min(workers, len(tracks)) > config.NUMBA_NUM_THREADS:
        raise ValueError("requested workers exceed NUMBA_NUM_THREADS")
    previous = get_num_threads()
    set_num_threads(min(workers, len(tracks)))
    try:
        return _batch(tracks, profile, h)
    finally:
        set_num_threads(previous)
