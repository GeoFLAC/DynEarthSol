"""Exact solutions of compaction flow: the compaction length, and the solitary wave of porosity at any porosity.

A creeping rock without elasticity and a fluid in its pores, both incompressible, in a column that moves up and down
only. z points up, phi is the porosity and zeta the compaction viscosity.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid


class Rock:
    """A creeping rock and the fluid in it. With the force balance of the mixture, Darcy's law becomes, for the upward
    flux q,
        q/mobility = (1-phi)*excess + d/dz(R dq/dz),    R = (1-phi)*(zeta + 2*(1-1/NDIMS)*eta),
    so at a uniform porosity a disturbance of the flux decays over the compaction length (McKenzie, 1984,
    doi:10.1093/petrology/25.3.713), sqrt(mobility*R)."""
    viscosity, fluid_viscosity, permeability_exponent, excess = 1e19, 10., 3., 6e3

    def __init__(self, ndims, reference, length, ratio=0.1, exponent=1.):
        """length: the compaction length at the porosity REFERENCE. zeta is ratio*viscosity/phi^exponent."""
        self.ndims, self.reference, self.ratio, self.exponent = ndims, reference, ratio, exponent
        self.permeability = length**2 * self.fluid_viscosity / self.resistance(reference)

    def resistance(self, phi):
        zeta = self.ratio * self.viscosity / phi**self.exponent
        return (1 - phi) * (zeta + 2 * (1 - 1 / self.ndims) * self.viscosity)

    def mobility(self, phi):
        return self.permeability / self.fluid_viscosity * (phi / self.reference)**self.permeability_exponent

    def free_flux(self, phi):
        """Through a solid that does not compact."""
        return (1 - phi) * self.excess * self.mobility(phi)

    def compaction_length(self, phi):
        return np.sqrt(self.mobility(phi) * self.resistance(phi))


class Wave(Rock):
    """The solitary wave of incompressible solid and fluid, both of them moving, with peak AMPLITUDE*BACKGROUND.
    At small porosities and a constant zeta its speed is 2*AMPLITUDE + 1 times that of the fluid in the background
    (Barcilon and Richter, 1986, doi:10.1017/S0022112086002628). The form at any porosity is derived here.

    The upward flux through the resting solid far away is q0. In the frame of the wave, which rises at speed c, the
    solid passes a constant flux, so the solid moves at c*(phi0-phi)/(1-phi) and the Darcy flux is q0 minus
    that. The equation of Rock, multiplied by R dq/dz and integrated from the background, where dq/dz = 0, to the peak,
    where it is 0 again, gives c; integrated to any porosity, the slope there.
    """

    def __init__(self, ndims, background=0.03, amplitude=3., length=100.):
        """length: the compaction length of the background."""
        super().__init__(ndims, background, length)
        self.background, self.amplitude, self.length = background, amplitude, length
        self.flux = self.free_flux(background)
        s = np.linspace(0, 1, 20001)
        phi = background + background * (amplitude - 1) * np.sin(np.pi * s / 2)**2
        mobility = self.mobility(phi)
        change = (phi - background) / (1 - phi)                                 # of the Darcy flux, over c
        weight = self.resistance(phi) * np.gradient(change, s, edge_order=2)
        load = (1 - phi) * self.excess - self.flux / mobility
        drive, drag = (cumulative_trapezoid(weight * f, s, initial=0) for f in (load, change / mobility))
        self.speed = drive[-1] / drag[-1]
        square = 2 * self.speed * (self.speed * drag - drive)
        inner = slice(1, -1)
        step = np.zeros_like(s)                                                 # dz/ds
        step[inner] = self.speed * weight[inner] / np.sqrt(square[inner])
        step[-1] = 2 * step[-2] - step[-3]
        distance = -cumulative_trapezoid(step[::-1], s[::-1], initial=0)[::-1]   # from the peak
        self.distance, self.phi = distance[:39:-1], phi[:39:-1]                 # the background is infinitely far

    def porosity(self, distance):
        return np.interp(np.abs(distance), self.distance, self.phi, right=self.background)
