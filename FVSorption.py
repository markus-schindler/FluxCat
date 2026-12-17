#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
FVSorption.py: Simulation of poisoning / degradation for catalytic fixed beds
Estimation of end of bed life
"""

__author__ = "Markus Schindler"
__copyright__ = "Copyright 2026"

__license__ = "MIT License"
__version__ = "0.1.1"
__maintainer__ = "Markus Schindler"
__email__ = "schindlerdrmarkus@gmail.com"
__status__ = "Development"

# -------------------------- #
# Built-in / Generic Imports #
# -------------------------- #

import numpy as np
import logging
import sys

from math import exp, log, pi
from pydantic import BaseModel, Field, computed_field, ConfigDict
from typing import Literal
from numpy.typing import NDArray

# --------------------- #
# Logging configuration #
# --------------------- #

log = logging.getLogger(__name__)
handler = logging.StreamHandler(sys.stdout)
formatter = logging.Formatter(
    fmt = "%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    datefmt = "%Y-%m-%d %H:%M:%S"
)
handler.setFormatter(formatter)
log.addHandler(handler)
log.setLevel(logging.INFO)

# --------------- #
# Pydantic Models #
# --------------- #

LimiterType = Literal[
        "minmod",
        "superbee",
        "monotonized central",
        "UMIST",
        "van Leer",
        "upwind"
]

class FluidProperties(BaseModel):
    temperature: float = Field(..., gt = 0, description = "Temperature in Kelvin")
    fluid_density: float = Field(..., gt = 0, description = "Density in kg per cubic meter")
    C_i: float = Field(..., ge = 0, description = "Catalyst poison in ppm")
    outlet_ppm: float = Field(..., ge = 0, description = "Max. tolerable outlet in ppm")
    bodenstein_number: float = Field(..., gt = 0, description = "Dimensionless Bodenstein number")
    gas_constant: float = Field(default = 8.314462, frozen = True, description = "Joules per (mol * K)")

    @computed_field
    @property
    def concentration(self) -> float:
        return self.C_i * 1E-6 * self.fluid_density

class ReactorBed(BaseModel):
    feed_flow: float = Field(..., gt = 0, description = "Volumetric flow in cubic meter per second")
    film_diffusion_parameter: float = Field(..., gt = 0, description = "Dimensionless film parameter")
    diameter: float = Field(..., gt = 0, description = "Reactor diameter in meters")
    length: float = Field(..., gt = 0, description = "Reactor length in meters")
    bed_density: float = Field(..., gt = 0, description = "Bulk density in kg per cubic meter")
    void_fraction: float = Field(..., gt = 0, lt = 1, description = "Compacted bed void fraction")
    total_capacity: float = Field(..., gt = 0, description = "Chemisorption capacity in mg per mg of sorbent")
    langmuir_affinity: float = Field(default = 700.0, gt = 0)

    @computed_field
    @property
    def cross_sectional_area(self) -> float:
        return (pi / 4.0) * (self.diameter**2)
    
    @computed_field
    @property
    def superficial_velocity(self) -> float:
        return self.feed_flow / self.cross_sectional_area
    
    @computed_field
    @property
    def volume(self) -> float:
        return self.cross_sectional_area * self.length
    
    @computed_field
    @property
    def mass(self) -> float:
        return self.bed_density * self.volume

class SimulationConfig(BaseModel):
    limiter_function: LimiterType = "UMIST"
    cfl: float = Field(default = 0.7, gt = 0, le = 1.0, description = "Courant-Friedrichs-Lewy number")
    interstitial_velocity: float = Field(default = 2.0, description = "Interstitial Velocity u")

class SimulationResult(BaseModel):
    """
    Encapsulates solver outputs cleanly without polluting the solver state.
    """
    model_config = ConfigDict(arbitrary_types_allowed=True)
    concentration_matrix: np.ndarray
    dx: float
    dt: float
    time_shift: float
    time_multiplicator: float

# ---------------- #
# Numerical Solver #
# ---------------- #

class ChemiSorptionSimulator:
    def __init__(self, 
                 fluid: FluidProperties,
                 bed: ReactorBed,
                 config: SimulationConfig = SimulationConfig(),
    ) -> None:
        self.fluid = fluid
        self.bed = bed
        self.config = config
        self.d_ax = self.bed.superficial_velocity / (
            self.fluid.bodenstein_number * self.bed.length
        )
        log.info(f"Initialized Chemisorption Simulator")

    def film_diffusion(self) -> tuple[float, float]:
        param = self.bed.film_diffusion_parameter
        z = 2.0 * (exp(param) / (1.0 + exp(param)) - 0.5)
        if z > 0:
            return (1.0 - z) / 2.0, 1.0 / z
        return 0.0, 1.0

    def langmuir_derivative(self, concentration: float) -> float:
        k = self.bed.langmuir_affinity
        return k / (1.0 + k * concentration)**2

    def advection_velocity(self, concentration: float) -> float:
        eps = self.bed.void_fraction
        retardation = 1.0 + ((1.0 - eps) / eps) * self.langmuir_derivative(concentration)
        return self.config.interstitial_velocity / retardation

    def wind(self, Q0: float, Q1: float, Q2: float, CFL: float, u: float) -> float:
        if u > 0:
            return Q1 - CFL * (Q1 - Q0)
        return Q1 + CFL * (Q2 - Q1)

    def flux(self, Q0: float, Q1: float, Q2: float, Q3: float, u: float) -> float:
        if Q2 - Q1 == 0:
            return 10.0
        if u > 0:
            return (Q1 - Q0) / (Q2 - Q1)
        return (Q3 - Q2) / (Q2 - Q1)

    def limiter(self, theta: float) -> float:
        l_type = self.config.limiter_function
        if l_type == "minmod":
            return max(0.0, min(1.0, theta))
        elif l_type == "superbee":
            return max(0.0, min(1.0, 2.0 * theta), min(2.0, theta))
        elif l_type == "monotonized central":
            return max(0.0, min((1.0 + theta) / 2.0, 2.0, 2.0 * theta))
        elif l_type == "UMIST":
            return max(0.0, min(2.0 * theta, 0.25 + 0.75 * theta, 0.75 + 0.25 * theta, 2.0))
        elif l_type == "van Leer":
            return (theta + abs(theta)) / (1.0 + abs(theta))
        return 0.0 # upwind

    def flux_lim(self, Q0: float, Q1: float, Q2: float, Q3: float, Q4: float, CFL: float, u: float) -> float:
        if u > 0:
            return Q2 - CFL * (Q2 - Q1) - 0.5 * CFL * (1 - CFL) * \
                   (self.limiter(self.flux(Q1, Q2, Q3, Q4, u)) * (Q3 - Q2) - self.limiter(self.flux(Q0, Q1, Q2, Q3, u)) * (Q2 - Q1))
        else:
            return Q2 + CFL * (Q3 - Q2) + 0.5 * CFL * (CFL - 1) * \
                   (self.limiter(self.flux(Q1, Q2, Q3, Q4, u)) * (Q3 - Q2) - self.limiter(self.flux(Q0, Q1, Q2, Q3, u)) * (Q2 - Q1))

    def dispersion(self, Q0: float, Q1: float, Q2: float, dt: float, dx: float, d_ax: float) -> float:
        return -d_ax * dt / (2 * dx**2) * (Q2 - 2 * Q1 + Q0)

# ---------------------------------------------- #
# Class for simulation the Chemisorption Process #
# ---------------------------------------------- #

class ChemiSorption:
    def __init__(self, 
                 temperature: float, 
                 fluid_density: float, 
                 contaminant: float, 
                 outlet: float, 
                 feed_flow: float, 
                 diameter: float, 
                 length: float, 
                 bed_density: float, 
                 void_fraction: float, 
                 bodenstein: float, 
                 film: float, 
                 total_capacity: float) -> None:

        self.fluid = FluidProperties(
            temperature = temperature,
            fluid_density = fluid_density,
            C_i = contaminant,
            outlet_ppm = outlet,
            bodenstein_number = bodenstein
        )
        
        self.bed = ReactorBed(
            feed_flow = feed_flow,
            film_diffusion_parameter = film,
            diameter = diameter,
            length = length,
            bed_density = bed_density,
            void_fraction = void_fraction,
            total_capacity = total_capacity
        )
        
        self.config = SimulationConfig()
        self.simulator = ChemiSorptionSimulator(self.fluid, self.bed, self.config)

        # Solver state (required for simulation results)
        self.C = None
        self.dx = 0.0
        self.dt = 0.0
        self.mdx = 0
        self.ndt = 0
        self.shift = 0.0
        self.multiplicator = 1.0
        self.level = None
        self.time = None
        self.stoichiometric_time = 0.0

        log.info(f"Initialized ChemiSorption simulation via Simulator")

    def simulation(self) -> None:
        sim = self.simulator
        u = self.config.interstitial_velocity
        cfl = self.config.cfl
        
        # Discretization
        self.dx = max(sim.d_ax / u, 0.005)
        self.dt = cfl * self.dx / abs(u)
        self.mdx = int(1 / self.dx)
        self.ndt = int(2 / (u * self.dt))
        self.C = np.zeros((self.mdx, self.ndt), dtype=float)

        # Boundary conditions
        for itervar in range(1, self.ndt):
            self.C[0, itervar], self.C[1, itervar] = 1.0, 1.0

        # FVM loop
        for i in range(1, self.ndt):
            for j in range(4, self.mdx):
                self.C[j-2][i] = sim.flux_lim(
                    self.C[j-4][i-1], self.C[j-3][i-1], self.C[j-2][i-1], 
                    self.C[j-1][i-1], self.C[j][i-1], cfl, 
                    sim.advection_velocity(self.C[j-2][i-1])
                ) - sim.dispersion(
                    self.C[j-4][i-1], self.C[j-3][i-1], self.C[j-2][i-1], 
                    self.dt, self.dx, sim.d_ax
                )

        # Boundary calculation
        for k in range(1, self.ndt):
            for l in range(self.mdx - 2, self.mdx):
                self.C[l][k] = sim.wind(
                    self.C[l-2][k-1], self.C[l-1][k-1], self.C[l][k-1], cfl, 
                    sim.advection_velocity(self.C[l][k-1])
                ) - sim.dispersion(
                    self.C[l-2][k-1], self.C[l-1][k-1], self.C[l][k-1], 
                    self.dt, self.dx, sim.d_ax
                )
            self.C[1][k] = sim.wind(
                self.C[4][k-1], self.C[3][k-1], self.C[2][k-1], cfl, 
                sim.advection_velocity(self.C[1][k-1])
            ) - sim.dispersion(
                self.C[4][k-1], self.C[3][k-1], self.C[2][k-1], 
                self.dt, self.dx, sim.d_ax
            )
            self.C[0][k] = sim.wind(
                self.C[3][k-1], self.C[2][k-1], self.C[1][k-1], cfl, 
                sim.advection_velocity(self.C[0][k-1])
            ) - sim.dispersion(
                self.C[3][k-1], self.C[2][k-1], self.C[1][k-1], 
                self.dt, self.dx, sim.d_ax
            )

        # Time transformation
        self.shift, self.multiplicator = sim.film_diffusion()
        self.level = self.fluid.C_i * self.C[self.mdx-1]
        self.time = np.zeros(self.ndt, dtype=float)
        
        # Time is calculated in hours
        self.stoichiometric_time = 2 * self.bed.total_capacity * self.bed.mass / (self.fluid.concentration * self.bed.feed_flow * 3600)
        for itervar in range(self.ndt):
            self.time[itervar] = (itervar * self.dt - self.shift) * self.multiplicator * self.stoichiometric_time
    
        log.info(f"Simulation was performed")

    def outlet_time(self) -> float:
        for itervar in range(self.ndt):
            if self.level[itervar] >= self.fluid.outlet_ppm and self.time[itervar] >= 0:
                return float(self.time[itervar])
