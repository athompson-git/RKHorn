# Runge-Kutta method for time evolving a charged particle through a magnetic field

try:
    from .constants import *
    from .meson_physics import *
    from .bethe_bloch import *
    from .kinematics import *
except ImportError:
    from constants import *
    from meson_physics import *
    from bethe_bloch import *
    from kinematics import *

import numpy as np
from numpy import log, exp, pi, sqrt, power, sin, cos, arccos, heaviside
from scipy.stats import norm, expon

from tqdm import tqdm
from bisect import bisect_right
import math
import os

# All units converted internally to:
# seconds
# MeV
# meters


# Inspiration:
# https://www.geeksforgeeks.org/runge-kutta-4th-order-method-solve-differential-equation/
# https://math.stackexchange.com/questions/14942/runge-kutta-method-for-newton-law
# https://primer-computational-mathematics.github.io/book/c_mathematics/numerical_methods/5_Runge_Kutta_method.html




def runge_kutta_coupled(t, x, y, z, dt, dxdt, dydt, dzdt):
    k1 = dt*dydt(x, y, z)
    h1 = dt*dzdt(x, y, z)
    i1 = dt*dxdt(x, y, z)

    k2 = dt*dydt(x+i1/2., y+k1/2., z+h1/2.)
    h2 = dt*dzdt(x+i1/2., y+k1/2., z+h1/2.)
    i2 = dt*dxdt(x+i1/2., y+k1/2., z+h1/2.)

    k3 = dt*dydt(x+i2/2., y+k2/2., z+h2/2.)
    h3 = dt*dzdt(x+i2/2., y+k2/2., z+h2/2.)
    i3 = dt*dxdt(x+i2/2., y+k2/2., z+h2/2.)

    k4 = dt*dydt(x+i3, y+k3, z+h3)
    h4 = dt*dzdt(x+i3, y+k3, z+h3)
    i4 = dt*dxdt(x+i3, y+k3, z+h3)

    x = x + 1./6.*(i1 + 2*i2 + 2*i3 + i4)
    y = y + 1./6.*(k1 + 2*k2 + 2*k3 + k4)
    z = z + 1./6.*(h1 + 2*h2 + 2*h3 + h4)
    t = t + dt
    
    return t, x, y, z




class ChargedPionFluxMiniBooNE:
    def __init__(self, proton_energy=8938.0, meson_charge=1.0, solid_angle_cut=0.00924,
                 n_samples=10000, n_pot=18.75e20, horn_current=174.0, meson_species="pi_plus",
                 step_size_ns=0.1, verbose=False, absorption="reaction",
                 skin_depth=1.4e-3, air=True, geometry="g4bnb",
                 sleeve=None, fins=None, transport_backend="python",
                 transport_workers=1):
        if transport_backend not in ("python", "numba"):
            raise ValueError(f"unknown transport backend: {transport_backend}")
        self.transport_backend = transport_backend
        self.transport_workers = transport_workers
        self.n_samples = n_samples
        self.air = air
        self.geometry = geometry
        if geometry == "g4bnb":
            horn_file, target_radius, target_length = "data/bnb_horn_g4bnb.txt", 0.0047625, 0.7112
            self.collimator = (3.0351, 5.1687, 0.30, 0.355)
            self.beam_stop_z = 50.2787
        elif geometry == "digitized":
            horn_file, target_radius, target_length = "data/mb_horn_radius_by_z.txt", 0.0048, 0.711
            self.collimator = (2.59, 4.73, 0.30, 0.355)
            self.beam_stop_z = 50.0
        else:
            raise ValueError(f"unknown geometry: {geometry}")
        sleeve = (geometry == "g4bnb") if sleeve is None else sleeve
        fins = (geometry == "g4bnb") if fins is None else fins
        self.kaon_sw_only = False
        self.solid_angle_cut = solid_angle_cut
        self.charge = meson_charge
        self.meson_type = meson_species
        self.n_pot = n_pot

        if meson_species == "pi_plus":
            self.charge = 1.0
            self.meson_mass = M_PI
            self.meson_lifetime = PION_LIFETIME
        if meson_species == "pi_minus":
            self.charge = -1.0
            self.meson_mass = M_PI
            self.meson_lifetime = PION_LIFETIME
        if meson_species == "k_plus":
            self.charge = 1.0
            self.meson_mass = M_K
            self.meson_lifetime = KAON_LIFETIME
        if meson_species == "k_minus":
            self.charge = -1.0
            self.meson_mass = M_K
            self.meson_lifetime = KAON_LIFETIME
        
        self.ep = proton_energy
        self.p_proton = np.sqrt(proton_energy**2 - M_P**2)

        # sigma (mb->cm2) * number density cm^-3 --> 1/meters
        self.sigma_reaction = proton_be_xs(self.p_proton/1.0e3, "prod")  # mb
        self.sigma_times_n = 1e2 * self.sigma_reaction * 1e-27 * AVOGADRO * DENSITY_BERYLLIUM / 9.012

        self.x0 = np.array([])
        self.y0 = np.array([])
        self.z0 = np.array([])
        self.px0 = np.array([])
        self.py0 = np.array([])
        self.pz0 = np.array([])

        self.pip_p_post_horn = []
        self.pip_theta_post_horn = []
        self.pip_wgt_post_horn = []
        self.acceptance_wgt = []

        self.rksolver = RKHorn(horn_current=horn_current, particle_mass=self.meson_mass,
                               particle_charge=self.charge, step_size_ns=step_size_ns,
                               particle_lifetime=self.meson_lifetime, absorption=absorption,
                               skin_depth=skin_depth, horn_geometry_file=horn_file,
                               target_radius=target_radius, target_length=target_length,
                               sleeve=sleeve, fins=fins)
        if self.meson_mass == M_K:
            self.rksolver.xs_scale = KAON_TO_PION_XS
        self.meson_flux_pre_horn = None

    def sigmap(self, p):
        a = 307.8
        b = 0.897
        c = -2.598
        d = -4.973
        n = 0.003
        return a + b*power(p/1.0e3,n) + c*log(p/1.0e3)*log(p/1.0e3) + d*log(p/1.0e3)

    def interaction_probability(self):
        return 1.0 - exp(-self.sigma_times_n * self.rksolver.target_length)

    def simulate_beam_spot(self):
        r1 = norm.rvs(size=self.n_samples)
        r2 = norm.rvs(size=self.n_samples)
        r3 = norm.rvs(size=self.n_samples)
        r4 = norm.rvs(size=self.n_samples)

        sigma_x = 1e-2 * 1.51e-1  # cm --> m
        sigma_y = 1e-2 * 0.75e-1  # cm --> m
        sigma_theta_x = 0.66e-3  # mrad
        sigma_theta_y = 0.40e-3  # mrad

        self.x0 = r1*sigma_x
        self.y0 = r2*sigma_y
        u = np.random.uniform(0.0, 1.0, self.n_samples)
        self.z0 = -log(1.0 - u*self.interaction_probability()) / self.sigma_times_n

        self.px0 = sqrt(self.ep**2 - M_P**2)*r3*sigma_theta_x
        self.py0 = sqrt(self.ep**2 - M_P**2)*r4*sigma_theta_y
        self.pz0 = sqrt(self.ep**2 - M_P**2 - self.px0**2 - self.py0**2)
    
    def charged_meson_flux_mc(self, p_min, p_max, theta_min, theta_max):
        # Charged meson monte carlo flux simulation
        # Based on the Sanford-Wang and Feynman scaling parameterized proton prodution cross sections
        # momentum from [p_min, p_max] in GeV

        if self.meson_type not in ["pi_plus", "pi_minus", "k_plus"]:
            raise Exception("meson_type not in list of available fluxes: pi_plus, pi_minus, k_plus")
        
        meson_mass=M_PI
        meson_lifetime = PION_LIFETIME
        if self.meson_type == "k_plus" or self.meson_type == "K0S":
            meson_mass = M_K
            meson_lifetime = KAON_LIFETIME
        
        p_list = np.random.uniform(p_min, p_max, self.n_samples)
        theta_list = np.random.uniform(theta_min, theta_max, self.n_samples)

        xs_wgt = meson_production_d2SdpdOmega(p_list, theta_list, self.p_proton/1.0e3, meson_type=self.meson_type, sw_only=self.kaon_sw_only) * sin(theta_list)
        #probability_decay = p_decay(p_list*1.0e3, meson_mass, meson_lifetime, 50)
        pi_plus_wgts = (2*pi*(theta_max-theta_min) * (p_max-p_min)) * self.n_pot * xs_wgt / self.n_samples \
                        * self.interaction_probability() / self.sigma_reaction
        return np.array([p_list*1000.0, theta_list, pi_plus_wgts]).transpose()

    def in_decay_volume(self, decay_pos, start_pos=None, direction=None):
        beam_stop, pipe_radius = self.beam_stop_z, 0.9144
        coll_z1, coll_z2, coll_r1, coll_r2 = self.collimator
        z = decay_pos[2]
        if z < 0.0 or z > beam_stop or sqrt(decay_pos[0]**2 + decay_pos[1]**2) > pipe_radius:
            return 0.0
        if start_pos is not None and z > coll_z1 and direction[2] > 0.0:
            for z_check in [coll_z1, min(z, coll_z2)]:
                point = start_pos + direction * (z_check - start_pos[2]) / direction[2]
                aperture = coll_r1 + (coll_r2 - coll_r1) * (z_check - coll_z1) / (coll_z2 - coll_z1)
                if sqrt(point[0]**2 + point[1]**2) > aperture:
                    return 0.0
        return 1.0

    def air_optical_depth(self, p: float, length: float) -> float:
        """Optical depth of air for hadronic absorption.

        Args:
            p: Meson momentum in MeV.
            length: Path length in meters.
        """
        absorption = self.rksolver.absorption
        if not self.air or absorption is None:
            return 0.0
        kind = "prod" if absorption == "reaction" else "ine"
        sigma_mb = self.rksolver.xs_scale * pion_air_xs(p/1.0e3, self.charge, kind)
        return float(AIR_NUCLEI_PER_CM3 * sigma_mb*1e-27 * 100.0*length)

    def focus_pions(self, discard_zeros=False, verbose=False):
        self.pip_p_post_horn = []
        self.pip_theta_post_horn = []
        self.pip_wgt_post_horn = []
        self.acceptance_wgt = []
        self.decay_positions = []
        self.decay_in_pipe_wgt = []
        self.pip_phi_post_horn = []
        self.kept_rows = []
        phis = np.random.uniform(0.0, 2*pi, self.n_samples)
        self.phi0 = phis
        proper_times = self.meson_lifetime * np.random.exponential(1.0, self.n_samples)
        decay_draws = np.random.exponential(1.0, self.n_samples)
        endpoints = None
        if self.transport_backend == "numba":
            try:
                if __package__:
                    from .numba_transport import transport
                else:
                    from numba_transport import transport
            except ModuleNotFoundError as exc:
                if exc.name != "numba":
                    raise
                raise ImportError(
                    "Install the optional requirements-numba.txt first."
                ) from exc
            p, theta, _ = self.meson_flux_pre_horn.T
            tracks = np.column_stack((
                self.x0, self.y0, self.z0, p*cos(phis)*sin(theta),
                p*sin(phis)*sin(theta), p*cos(theta), proper_times,
            ))
            solver = self.rksolver
            if solver.q != self.charge * CHARGE_COULOMBS:
                from copy import copy

                solver = copy(solver)
                solver.q = self.charge * CHARGE_COULOMBS
            endpoints = transport(solver, tracks, self.transport_workers)
        for i, (p, theta, wgt) in enumerate(tqdm(self.meson_flux_pre_horn)):
            if endpoints is None:
                self.rksolver.set_new_particle(
                    r0=[self.x0[i], self.y0[i], self.z0[i]],
                    p0=[p*cos(phis[i])*sin(theta), p*sin(phis[i])*sin(theta),
                        p*cos(theta)], charge=self.charge,
                    proper_time=proper_times[i],
                )
                self.rksolver.simulate(discard_history=True)
                horn = self.rksolver
                px, py, pz = horn.px[-1], horn.py[-1], horn.pz[-1]
                x, y, z = horn.x[-1], horn.y[-1], horn.z[-1]
                decay_pos, captured = horn.decay_pos, horn.captured
                depth = horn.optical_depth
            else:
                x, y, z, px, py, pz, depth, status, _ = endpoints[i]
                decay_pos = [x, y, z] if status in (1, 2, 3) else None
                captured = status == 2

            p_final = sqrt(px**2 + py**2 + pz**2)
            theta_final = arccos(pz / p_final) if p_final > 0.0 else 0.0
            phi_final = np.arctan2(py, px)
            wgt = wgt * exp(-depth)

            if decay_pos is not None:
                decay_in_vol = 0.0 if captured else self.in_decay_volume(
                    decay_pos
                )

                if discard_zeros:
                    if decay_in_vol < 1.0:
                        continue
                
                self.decay_positions.append(decay_pos)
                self.decay_in_pipe_wgt.append(decay_in_vol)
                self.kept_rows.append(i)
                self.pip_p_post_horn.append(p_final)
                self.pip_theta_post_horn.append(theta_final)
                self.pip_phi_post_horn.append(phi_final)
                self.pip_wgt_post_horn.append(wgt)
                self.acceptance_wgt.append(wgt*(theta_final < self.solid_angle_cut))

            else:
                # project out current vector to the MC decay position
                decay_length = decay_draws[i] * (p_final*self.meson_lifetime*0.01*C_LIGHT/self.meson_mass)

                # get unit vector of current direction
                pvec = np.array([px, py, pz])
                uvec = pvec / p_final
                rvec = np.array([x, y, z])

                path_to_stop = max((self.beam_stop_z - rvec[2])/uvec[2], 0.0) if uvec[2] > 0.0 else self.beam_stop_z
                wgt = wgt * exp(-self.air_optical_depth(p_final, min(decay_length, path_to_stop)))

                projected_decay_pos = rvec + decay_length * uvec
                
                decay_in_vol = self.in_decay_volume(projected_decay_pos, rvec, uvec)

                if discard_zeros:
                    if decay_in_vol < 1.0:
                        continue
                
                self.decay_positions.append(projected_decay_pos)
                self.decay_in_pipe_wgt.append(decay_in_vol)
                self.kept_rows.append(i)
                self.pip_p_post_horn.append(p_final)
                self.pip_theta_post_horn.append(theta_final)
                self.pip_phi_post_horn.append(phi_final)
                self.pip_wgt_post_horn.append(wgt)
                self.acceptance_wgt.append(wgt*(theta_final < self.solid_angle_cut))

    def simulate(self, discard_zeros=False, p_min=0.01, p_max=7.5, theta_min=0.0, theta_max=np.pi/2):
        self.simulate_beam_spot()
        self.sample_range = (p_min, p_max, theta_min, theta_max)
        self.meson_flux_pre_horn = self.charged_meson_flux_mc(p_min=p_min, p_max=p_max,
                                        theta_min=theta_min, theta_max=theta_max)

        self.focus_pions(discard_zeros)

    def decayed_flux_array(self):
        pos = np.array(self.decay_positions).reshape(-1, 3)
        return np.column_stack([self.pip_p_post_horn, self.pip_theta_post_horn,
                                pos[:,0], pos[:,1], pos[:,2], self.decay_in_pipe_wgt,
                                self.pip_wgt_post_horn, self.pip_phi_post_horn])
    
    def meson_record(self) -> dict:
        """Returns production and decay data of each tracked meson.

        Returns:
            Arrays keyed by quantity, plus a "meta" dict.
        """
        rows = np.array(self.kept_rows, dtype=int)
        pos = np.array(self.decay_positions).reshape(-1, 3)
        columns = {
            "p0": self.meson_flux_pre_horn[rows, 0],
            "theta0": self.meson_flux_pre_horn[rows, 1],
            "phi0": self.phi0[rows],
            "x0": self.x0[rows],
            "y0": self.y0[rows],
            "z0": self.z0[rows],
            "weight0": self.meson_flux_pre_horn[rows, 2],
            "p": self.pip_p_post_horn,
            "theta": self.pip_theta_post_horn,
            "phi": self.pip_phi_post_horn,
            "decay_x": pos[:, 0],
            "decay_y": pos[:, 1],
            "decay_z": pos[:, 2],
            "decay_in_volume": self.decay_in_pipe_wgt,
            "weight": self.pip_wgt_post_horn,
        }
        record = {k: np.asarray(v, dtype=np.float32)
                  for k, v in columns.items()}
        p_min, p_max, theta_min, theta_max = self.sample_range
        record["meta"] = {
            "species": self.meson_type,
            "horn_current_ka": self.rksolver.current/1000.0,
            "n_samples": self.n_samples,
            "n_pot": self.n_pot,
            "p_proton_mev": float(self.p_proton),
            "p_range_gev": (p_min, p_max),
            "theta_range_rad": (theta_min, theta_max),
            "absorption": self.rksolver.absorption,
            "step_ns": self.rksolver.dt*1.0e9,
            "skin_depth_m": self.rksolver.skin_depth,
            "air": self.air,
            "geometry": self.geometry,
            "sleeve": self.rksolver.sleeve,
            "fins": self.rksolver.fins,
        }
        return record

    def focus_pions_with_histories(self):
        self.pip_p_post_horn = []
        self.pip_theta_post_horn = []
        self.pip_wgt_post_horn = []
        self.acceptance_wgt = []
        phis = np.random.uniform(0.0, 2*pi, self.n_samples)

        x_histories = []
        y_histories = []
        z_histories = []

        for i, pflux in enumerate(self.meson_flux_pre_horn):
            p = pflux[0]
            theta = pflux[1]
            wgt = pflux[2]
            
            self.rksolver.set_new_particle(r0=[self.x0[i], self.y0[i], self.z0[i]],
                                           p0=[p*cos(phis[i])*sin(theta), p*sin(phis[i])*sin(theta), p*cos(theta)],
                                           charge=self.charge)
            self.rksolver.simulate(discard_history=False)

            p_final = sqrt(self.rksolver.px[-1]**2 + self.rksolver.py[-1]**2 + self.rksolver.pz[-1]**2)
            theta_final = arccos(self.rksolver.pz[-1] / p_final) if p_final > 0.0 else 0.0

            self.pip_p_post_horn.append(p_final)
            self.pip_theta_post_horn.append(theta_final)
            self.pip_wgt_post_horn.append(wgt)
            self.acceptance_wgt.append(wgt)

            x_histories.append(self.rksolver.x)
            y_histories.append(self.rksolver.y)
            z_histories.append(self.rksolver.z)
        
        return x_histories, y_histories, z_histories
    
    def simulate_with_histories(self):
        self.simulate_beam_spot()
        self.meson_flux_pre_horn = self.charged_meson_flux_mc(p_min=0.01, p_max=6.5,
                                        theta_min=0.0, theta_max=np.pi/2)
        
        x_hist, y_hist, z_hist = self.focus_pions_with_histories()

        return x_hist, y_hist, z_hist
    
    def del_zero_weights(self):
        pass



        


class RKHorn:
    """
    Takes in horn parameters
    step size in nanoseconds
    Horn Current in kiloamps
    Elementary charge of particle
    dat file of horn geometry (z in cm, r in cm)
    """
    def __init__(self, particle_mass=M_PI, particle_charge=1.0, horn_current=170.0,
                 horn_geometry_file="data/bnb_horn_g4bnb.txt", horn_outer_radius=0.3,
                 step_size_ns=0.1, target_radius=0.0047625, target_length=0.7112,
                 particle_lifetime=PION_LIFETIME, inner_conductor_thickness=0.003,
                 absorption="reaction", skin_depth=1.4e-3, sleeve=True, fins=True):
        self.target_radius = target_radius
        self.target_length = target_length
        self.sleeve = sleeve
        self.fins = fins
        self.fin_axes = [(math.cos(math.radians(a)), math.sin(math.radians(a))) for a in FIN_AZIMUTHS_DEG]

        self.conductor_thickness = inner_conductor_thickness
        self.skin_depth = skin_depth
        self.captured = False

        self.absorption = absorption
        self.xs_scale = 1.0
        self.optical_depth = 0.0
        self.n_steps = 0
        self.proper_time_left = np.inf

        # initial conditions
        r0=[0.0, 0.0, 0.0]
        p0=[0.0, 0.0, 0.0]
        self.t = [0.0]
        self.x = [r0[0]]
        self.y = [r0[1]]
        self.z = [r0[2]]
        e0 = sqrt(p0[0]**2 + p0[1]**2 + p0[2]**2 + particle_mass**2)
        self.px = [p0[0]*C_LIGHT*1e-2 / e0]  # convert velocities to m / s
        self.py = [p0[1]*C_LIGHT*1e-2 / e0]
        self.pz = [p0[2]*C_LIGHT*1e-2 / e0]
        self.local_b = np.array([0.0, 0.0, 0.0])

        self.is_alive = True
        self.decay_pos = None

        # solve params
        self.dt = step_size_ns * 1e-9  # convert ns to s
        self.q = particle_charge * CHARGE_COULOMBS  # convert to coulombs
        self.m = particle_mass
        self.m_kg = particle_mass / MEV_PER_KG  # convert to kg
        self.tau = particle_lifetime
        self.current = horn_current * 1000.0  # convert to Amps

        fpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), horn_geometry_file)
        self.horn_radius_by_z = np.genfromtxt(fpath)
        table = 1e-2*self.horn_radius_by_z
        if table.shape[1] >= 5:
            self.horn_profile = table[:,:5]
        else:
            outer = np.full(table.shape[0], horn_outer_radius)
            self.horn_profile = np.column_stack([table[:,0], table[:,1] - inner_conductor_thickness,
                                                 table[:,1], outer, outer])
        self.horn_z = self.horn_profile[:,0].tolist()
        self.horn_r = self.horn_profile[:,2].tolist()
        self.horn_rows = self.horn_profile[:,1:].tolist()
        self.profile_z = None
        self.profile_radii = None
        self.horn_start = 0.0  # meters
        self.horn_end = max(self.horn_z)  # meters
        self.horn_max_radius = float(np.max(self.horn_profile[:,3]))
    
    def inner_radius(self, z):
        return np.interp(z, self.horn_profile[:,0], self.horn_profile[:,2])

    def bore_radius(self, z: np.ndarray) -> np.ndarray:
        """Inner surface of the inner conductor.

        Args:
            z: Positions along the beam in meters.
        """
        return np.interp(z, self.horn_profile[:,0], self.horn_profile[:,1])

    def outer_radius(self, z: np.ndarray) -> np.ndarray:
        """Inner surface of the outer conductor.

        Args:
            z: Positions along the beam in meters.
        """
        return np.interp(z, self.horn_profile[:,0], self.horn_profile[:,3])

    def body_radius(self, z: np.ndarray) -> np.ndarray:
        """Outer surface of the outer conductor.

        Args:
            z: Positions along the beam in meters.
        """
        return np.interp(z, self.horn_profile[:,0], self.horn_profile[:,4])

    def profile_scalar(self, z: float) -> list:
        """The four horn radii at one position.

        Args:
            z: Position along the beam in meters.

        Returns:
            Bore, cavity inner, cavity outer and body radius.
        """
        if z == self.profile_z:
            return self.profile_radii
        zs, rows = self.horn_z, self.horn_rows
        if z <= zs[0]:
            radii = rows[0]
        elif z >= zs[-1]:
            radii = rows[-1]
        else:
            i = bisect_right(zs, z)
            lower, upper = rows[i-1], rows[i]
            fraction = (z - zs[i-1])/(zs[i] - zs[i-1])
            radii = [(b - a)*fraction + a for a, b in zip(lower, upper)]
        self.profile_z, self.profile_radii = z, radii
        return radii

    def in_fin(self, x: float, y: float, z: float) -> bool:
        """Tells whether a point lies inside a target fin.

        Args:
            x: Horizontal position in meters.
            y: Vertical position in meters.
            z: Position along the beam in meters.
        """
        station, offset = divmod(z - FIN_FIRST_Z_M, FIN_PITCH_M)
        if station < 0 or station >= FIN_STATIONS or offset > FIN_LENGTH_M:
            return False
        for cosine, sine in self.fin_axes:
            along = x*cosine + y*sine
            if (FIN_INNER_RADIUS_M <= along <= FIN_OUTER_RADIUS_M
                    and abs(y*cosine - x*sine) <= 0.5*FIN_THICKNESS_M):
                return True
        return False

    def inner_radius_scalar(self, z: float) -> float:
        """Conductor radius at one position, as inner_radius.

        Args:
            z: Position along the beam in meters.
        """
        zs, rs = self.horn_z, self.horn_r
        if z <= zs[0]:
            return rs[0]
        if z >= zs[-1]:
            return rs[-1]
        i = bisect_right(zs, z)
        return (rs[i] - rs[i-1])/(zs[i] - zs[i-1])*(z - zs[i-1]) + rs[i-1]

    def material_at(self, r, z, x=None, y=None):
        if (r < self.target_radius) and (0.0 <= z <= self.target_length):
            return BERYLLIUM
        if self.sleeve and SLEEVE_INNER_RADIUS_M <= r <= SLEEVE_OUTER_RADIUS_M and SLEEVE_Z_MIN_M <= z <= SLEEVE_Z_MAX_M:
            return BERYLLIUM
        if self.fins and x is not None and FIN_INNER_RADIUS_M <= r <= SLEEVE_INNER_RADIUS_M and self.in_fin(x, y, z):
            return BERYLLIUM
        if self.horn_start <= z <= self.horn_end:
            r_bore, r_cavity_in, r_cavity_out, r_body = self.profile_scalar(z)
            if r_bore <= r <= r_cavity_in or r_cavity_out <= r <= r_body:
                return ALUMINUM
        return None

    def enclosed_current_fraction(self, r: float, r_outer: float,
                                  r_inner: float = None) -> float:
        """Fraction of the horn current inside radius r.

        Args:
            r: Radius in meters.
            r_outer: Outer radius of the inner conductor in meters.
            r_inner: Its inner radius; default is a 3 mm wall.
        """
        if r_inner is None:
            r_inner = r_outer - self.conductor_thickness
        if r > r_outer:
            return 1.0
        if self.skin_depth is None or r <= r_inner:
            return 0.0
        depth = self.skin_depth
        at_r = exp((r - r_outer)/depth) * (r - depth)
        at_inner = exp((r_inner - r_outer)/depth) * (r_inner - depth)
        return (at_r - at_inner) / (r_outer - depth - at_inner)

    def bfield(self, x, y, z):
        # takes in x, y, z in meters, returns in T
        if z > self.horn_end:
            return np.array([0.0, 0.0, 0.0])
        if z < self.horn_start:
            return np.array([0.0, 0.0, 0.0])
        r = math.sqrt(x**2 + y**2)
        r_bore, r_outer, r_cavity_out, r_body = self.profile_scalar(z)
        if (r <= r_bore) or (r > r_cavity_out) or (r_cavity_out <= r_outer):  # minimum radius of horn
            return np.array([0.0, 0.0, 0.0])
        current = self.current * self.enclosed_current_fraction(r, r_outer, r_bore)
        strength = MU0 * current / (2 * pi * r)
        return np.array([-strength*y/r, strength*x/r, 0.0])

    # Momentum definitions, returning in units of MeV/s
    def dpxdtau(self, px, py, pz):
        return (MEV_PER_KG*self.q/sqrt(px**2 + py**2 + pz**2 + self.m**2)) * (self.local_b[2] * py - self.local_b[1] * pz)
    
    def dpydtau(self, px, py, pz):
        return (MEV_PER_KG*self.q/sqrt(px**2 + py**2 + pz**2 + self.m**2)) * (-self.local_b[2] * px + self.local_b[0] * pz)
    
    def dpzdtau(self, px, py, pz):
        return (MEV_PER_KG*self.q/sqrt(px**2 + py**2 + pz**2 + self.m**2)) * (self.local_b[1] * px - self.local_b[0] * py)

    def runge_kutta_step(self, px: float, py: float, pz: float,
                         b_x: float, b_y: float, b_z: float) -> tuple:
        """Fourth-order step of the momentum in a fixed field.

        Args:
            px: Momentum component in MeV.
            py: Momentum component in MeV.
            pz: Momentum component in MeV.
            b_x: Field component in tesla.
            b_y: Field component in tesla.
            b_z: Field component in tesla.

        Returns:
            The three momentum components after one time step.
        """
        dt, mass_sq, charge = self.dt, self.m**2, MEV_PER_KG*self.q
        steps = []
        qx, qy, qz = px, py, pz
        for fraction in (0.5, 0.5, 1.0, 0.0):
            k = charge/math.sqrt(qx**2 + qy**2 + qz**2 + mass_sq)
            step = (dt*(k*(b_z*qy - b_y*qz)), dt*(k*(-b_z*qx + b_x*qz)),
                    dt*(k*(b_y*qx - b_x*qy)))
            steps.append(step)
            qx, qy, qz = (px + fraction*step[0], py + fraction*step[1],
                          pz + fraction*step[2])
        (i1, k1, h1), (i2, k2, h2), (i3, k3, h3), (i4, k4, h4) = steps
        return (px + 1./6.*(i1 + 2*i2 + 2*i3 + i4),
                py + 1./6.*(k1 + 2*k2 + 2*k3 + k4),
                pz + 1./6.*(h1 + 2*h2 + 2*h3 + h4))

    def update(self):
        px, py, pz = self.px[-1], self.py[-1], self.pz[-1]
        energy = math.sqrt(px**2 + py**2 + pz**2 + self.m**2)
        half_step = 0.5 * self.dt * C_LIGHT*1e-2
        x_mid = self.x[-1] + half_step * px / energy
        y_mid = self.y[-1] + half_step * py / energy
        z_mid = self.z[-1] + half_step * pz / energy

        # Update B field
        self.local_b = self.bfield(x_mid, y_mid, z_mid)
        b_x, b_y, b_z = float(self.local_b[0]), float(self.local_b[1]), float(self.local_b[2])

        # Update momentum
        t_new = self.t[-1] + self.dt
        if (b_x == 0.0) and (b_y == 0.0) and (b_z == 0.0):
            px_new, py_new, pz_new = px, py, pz
        else:
            px_new, py_new, pz_new = self.runge_kutta_step(px, py, pz, b_x, b_y, b_z)

        # Check if in material and apply Bethe-Bloch energy loss to the kinetic energy (KE)
        energy = math.sqrt(px_new**2 + py_new**2 + pz_new**2 + self.m**2)
        r = math.sqrt(x_mid**2 + y_mid**2)

        material = self.material_at(r, z_mid, x_mid, y_mid)
        if material is not None:
            p_new = math.sqrt(px_new**2 + py_new**2 + pz_new**2)
            step_cm = (p_new/energy)*C_LIGHT*self.dt  # (cm/s) * seconds

            if self.absorption is not None and p_new > 0.0:
                kind = "prod" if self.absorption == "reaction" else "ine"
                sigma_mb = self.xs_scale * pion_nucleus_xs(p_new/1.0e3, np.sign(self.q), material["name"], kind)
                self.optical_depth += (AVOGADRO * material["rho"] / material["A"]) * sigma_mb*1e-27 * step_cm

            # Bethe-Bloch energy loss
            delta_e = abs(dEdx(beta=p_new/energy, gamma=energy/self.m, M=self.m, Z=material["Z"], A=material["A"],
                              rho=material["rho"], Imin=material["I"],
                              delta=density_effect(p_new/self.m, material))*step_cm)  # (MeV/cm) * cm

            p_after_loss = math.sqrt(max(float(energy - delta_e), self.m)**2 - self.m**2)

            px_new = (p_after_loss/p_new) * px_new
            py_new = (p_after_loss/p_new) * py_new
            pz_new = (p_after_loss/p_new) * pz_new
            energy = math.sqrt(p_after_loss**2 + self.m**2)

        self.px.append(px_new)
        self.py.append(py_new)
        self.pz.append(pz_new)
        self.t.append(t_new)

        self.x.append(x_mid + half_step * px_new / energy)
        self.y.append(y_mid + half_step * py_new / energy)
        self.z.append(z_mid + half_step * pz_new / energy)

    def set_new_particle(self, r0=[0.0, 0.0, 0.0], p0 =[0.0, 0.0, 10.0],
                         particle_mass=None, charge=1.0, particle_lifetime=None,
                         proper_time=None):
        # reset initial conditions
        if particle_mass is None:
            particle_mass = self.m
        if particle_lifetime is not None:
            self.tau = particle_lifetime
        self.is_alive = True
        self.decay_pos = None
        self.captured = False
        self.optical_depth = 0.0
        self.n_steps = 0
        self.proper_time_left = np.random.exponential(self.tau) if proper_time is None else proper_time
        self.t = [0.0]
        self.x = [float(r0[0])]
        self.y = [float(r0[1])]
        self.z = [float(r0[2])]
        e0 = sqrt(p0[0]**2 + p0[1]**2 + p0[2]**2 + particle_mass**2)
        self.px = [float(p0[0])]
        self.py = [float(p0[1])]
        self.pz = [float(p0[2])]
        self.local_b = np.array([0.0, 0.0, 0.0])

        self.q = charge * CHARGE_COULOMBS  # convert to coulombs
        self.m_kg = particle_mass / MEV_PER_KG  # convert to kg
        self.m = particle_mass

    def simulate(self, discard_history=False):
        self.is_alive = True
        while self.is_alive:
            self.update()
            
            self.n_steps += 1
            if discard_history and len(self.t) > 2:
                del self.t[0]
                del self.x[0]
                del self.y[0]
                del self.z[0]
                del self.px[0]
                del self.py[0]
                del self.pz[0]
            
            if self.n_steps > 10000:
                # check time limit
                self.is_alive = False
            
            if self.z[-1] > self.horn_end:
                # if we reach end of horn
                self.is_alive = False
            
            if self.z[-1] < 0.0:
                # if we go backwards
                self.is_alive = False
            
            if self.px[-1]**2 + self.py[-1]**2 + self.pz[-1]**2 <= 0.0:
                self.is_alive = False
                self.decay_pos = [self.x[-1], self.y[-1], self.z[-1]]
                self.captured = self.q < 0.0

            p_now = math.sqrt(self.px[-1]**2 + self.py[-1]**2 + self.pz[-1]**2)
            self.proper_time_left -= self.dt * self.tau / lab_lifetime(p_now, self.m, self.tau)
            if self.proper_time_left < 0.0:
                self.is_alive = False
                self.decay_pos = [self.x[-1], self.y[-1], self.z[-1]]




def forced_detector_flux(meson_flux, m_meson=M_PI, m_lepton=M_MU, br=1.0, det_pos=(0.0, 0.0, 541.0)):
    """
    Neutrino flux at a point from two-body decays M -> lepton + nu, with no rejection sampling.

    Every decayed meson contributes exactly one weighted neutrino, the one that points at det_pos.
    In the meson rest frame the decay is isotropic, dN/dOmega* = 1/(4 pi), and E* = (M^2 - m_l^2)/(2M).
    For a meson with velocity beta, Lorentz factor gamma, at lab angle alpha to the line of sight:
        E_nu          = E* / (gamma (1 - beta cos(alpha)))
        dOmega*/dOmega = 1 / (gamma (1 - beta cos(alpha)))^2
    so the flux per unit area at distance L is  wgt * br / (4 pi L^2) * dOmega*/dOmega.

    meson_flux: array with the columns of ChargedPionFluxMiniBooNE.decayed_flux_array()
                (p [MeV], theta, x, y, z [m], decay wgt, wgt, phi). If the phi column is missing
                the azimuth is drawn at random.
    det_pos:    detector position in meters, same frame as the decay positions
    returns:    E_nu [MeV], flux weights [nu / cm^2 / (unit of wgt, e.g. POT)]
    """
    p, theta = meson_flux[:,0], meson_flux[:,1]
    r_decay = meson_flux[:,2:5]
    wgt = meson_flux[:,5]*meson_flux[:,6]
    phi = meson_flux[:,7] if meson_flux.shape[1] > 7 else np.random.uniform(0.0, 2*pi, p.shape[0])

    energy = sqrt(p**2 + m_meson**2)
    gamma = energy / m_meson
    beta = p / energy

    line_of_sight = np.asarray(det_pos) - r_decay
    dist = sqrt(np.sum(line_of_sight**2, axis=1))  # meters
    u_meson = np.array([sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta)]).transpose()
    cos_alpha = np.sum(u_meson*line_of_sight, axis=1) / dist

    doppler = 1.0 / (gamma * (1.0 - beta*cos_alpha))
    e_nu_rest = (m_meson**2 - m_lepton**2) / (2*m_meson)

    return e_nu_rest*doppler, wgt * br * doppler**2 / (4*pi*power(100.0*dist, 2))


def disc_averaged_flux(meson_flux: np.ndarray, m_meson: float = M_PI,
                       m_lepton: float = M_MU, br: float = 1.0,
                       radius: float = 6.106,
                       center: tuple = (0.0, 1.9, 541.0),
                       n_points: int = 32) -> tuple:
    """Neutrino flux averaged over a disc facing the beam.

    Args:
        meson_flux: Table of decayed mesons, as forced_detector_flux.
        m_meson: Mass of the meson in MeV.
        m_lepton: Mass of the charged lepton in MeV.
        br: Branching ratio of the decay.
        radius: Radius of the disc in meters.
        center: Position of the disc center in meters.
        n_points: Number of points that sample the disc.

    Returns:
        E_nu [MeV] and flux, one block of rows per disc point.
    """
    index = np.arange(n_points) + 0.5
    rho = radius * sqrt(index/n_points)
    angle = pi * (3.0 - sqrt(5.0)) * index
    energies, weights = [], []
    for dx, dy in zip(rho*cos(angle), rho*sin(angle)):
        det_pos = (center[0] + dx, center[1] + dy, center[2])
        e_nu, flux = forced_detector_flux(meson_flux, m_meson, m_lepton, br,
                                          det_pos)
        energies.append(e_nu)
        weights.append(flux/n_points)
    return np.concatenate(energies), np.concatenate(weights)




class ChargedMesonNeutrinoFlux:
    """
    Simulates the neutrino flux from charged mesons produced in the RKHorn.
    """
    def __init__(self, meson_flux, meson_type="pion", m_lepton=M_MU, energy_cut=140.0, n_samples=1):
        self.meson_flux = meson_flux
        if meson_type == "pion":
            self.mm = M_PI
            self.ckm = V_UD
            self.f_m = F_PI
            self.total_width = PION_WIDTH
        elif meson_type == "kaon":
            self.mm = M_K
            self.ckm = V_US
            self.f_m = F_K
            self.total_width = KAON_WIDTH
        else:
            raise Exception("Meson type not understood!", meson_type)
        self.m_lepton = m_lepton
        self.det_dist = 541
        self.det_radius = 6.106
        self.energy_cut = energy_cut
        self.nsamples = n_samples
        self.energies = []
        self.cosines = []
        self.decay_pos = []
        self.weights = []
    
    def partial_width(self):
        return np.clip((G_F*self.f_m*self.m_lepton*self.ckm)**2 * self.mm * (1-(self.m_lepton/self.mm)**2)**2 / (8*pi), a_min=0.0, a_max=np.inf)
    
    def br(self):
        if self.m_lepton == M_MU:
            return BR_PI_MUNU if self.mm == M_PI else BR_K_MUNU
        return self.partial_width()/self.total_width

    def flux_at_detector(self):
        return forced_detector_flux(self.meson_flux, m_meson=self.mm, m_lepton=self.m_lepton, br=self.br(),
                                    det_pos=(0.0, 0.0, self.det_dist))

    def simulate_neutrinos_from_decayed_flux(self):
        self.energies = []
        self.cosines = []
        self.decay_pos = []
        self.weights = []

        det_vector = np.array([0,0,self.det_dist])

        meson_p4 = LorentzVector(self.mm, 0.0, 0.0, 0.0)
        mc = Decay2Body(p_parent=LorentzVector(self.mm, 0.0, 0.0, 0.0), m1=0.0, m2=self.m_lepton, n_samples=self.nsamples)
        if self.meson_flux.shape[1] > 7:
            phis = self.meson_flux[:,7]
        else:
            phis = np.random.uniform(0.0, 2*pi, self.meson_flux.shape[0])

        for i, m in tqdm(enumerate(self.meson_flux)):
            p_m = m[0]
            theta_m = m[1]
            x = m[2]
            y = m[3]
            z = m[4]

            flux_wgt = m[5]*m[6]

            meson_p4.set_p4(sqrt(p_m**2 + self.mm**2), p_m*sin(theta_m)*cos(phis[i]),
                                                        p_m*sin(theta_m)*sin(phis[i]),
                                                        p_m*cos(theta_m))
            mc.set_new_decay(meson_p4, 0.0, self.m_lepton)
            mc.decay()

            nu_p4s = mc.p1_lab_4vectors

            for nu_p4 in nu_p4s:
                # determine the dot product between the neutrino production position vector and the detector vector
                lnu = det_vector - np.array([x,y,z])
                dist_to_det = np.sqrt(np.sum(lnu*lnu))
                pnu = np.array([nu_p4.p1, nu_p4.p2, nu_p4.p3])
                theta_nu_det = arccos(np.dot(lnu, pnu)/(nu_p4.momentum()*dist_to_det))

                self.energies.append(nu_p4.energy())
                self.cosines.append(nu_p4.cosine())
                self.weights.append(self.br()*flux_wgt*heaviside(self.det_radius/dist_to_det - theta_nu_det, 0.0)/self.nsamples)

            
        
        return np.array(self.energies), np.array(self.weights)