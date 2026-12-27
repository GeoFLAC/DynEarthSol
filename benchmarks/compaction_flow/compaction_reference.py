"""Exact solutions of compaction flow: the compaction length, and solitary waves of porosity.

A creeping rock without elasticity and a fluid in its pores, both incompressible. z points up, phi is the porosity and
zeta the compaction viscosity. The planar wave (Wave) holds at any porosity, the round one (RoundWave) at small ones.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_bvp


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
    """The planar solitary wave of incompressible solid and fluid, both of them moving, with peak AMPLITUDE*BACKGROUND.
    At small porosities and a constant zeta its speed is 2*AMPLITUDE + 1 times that of the fluid in the background
    (Barcilon and Richter, 1986, doi:10.1017/S0022112086002628). The form at any porosity is derived here.

    The upward flux through the resting solid far away is q0. In the frame of the wave, which rises at speed c, the
    solid passes a constant flux, so the solid moves at c*(phi0-phi)/(1-phi) and the Darcy flux is q0 minus
    that. The equation of Rock, multiplied by R dq/dz and integrated from the background, where dq/dz = 0, to the peak,
    where it is 0 again, gives c; integrated to any porosity, the slope there.
    """

    def __init__(self, ndims, background=0.03, amplitude=3., length=100., ratio=0.1, exponent=1.):
        """length: the compaction length of the background."""
        super().__init__(ndims, background, length, ratio, exponent)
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


class RoundWave(Rock):
    """The solitary wave that is a circle in 2D and a sphere in 3D, with peak AMPLITUDE*BACKGROUND, for small porosities
    and a constant zeta (Simpson and Spiegelman, 2011, doi:10.1007/s10915-011-9461-y).

    Take lengths in compaction lengths, the speed c over that of the fluid in the background and f = phi/BACKGROUND.
    Then -c df/dz + d(f^n)/dz + c div(f^n grad df/dz) = 0. If f depends on the distance r only, df/dz = z*h with
    h = f'/r, and each term is z times a function of r:
        (c - n f^(n-1))*h = c*((f^n h)'/r + (f^n h')' + NDIMS*f^n h'/r).
    solve() integrates f, h and f^n h' from the center to the background. c makes the peak fit.
    """
    def __init__(self, ndims, background, amplitude, length=100., ratio=2.):
        super().__init__(ndims, background, length, ratio, exponent=0.)
        self.background, self.amplitude, self.length = background, amplitude, length
        self.flux = self.free_flux(background)
        self.solution = self.solve()
        self.speed = self.solution.p[0] * self.flux / background

    def solve(self):
        n, far = self.permeability_exponent, 30.

        def slopes(r, y, c, dimensions):
            f, h, q = y
            regular = (1 - n * f**(n - 1) / c) * h - n * f**(n - 1) * h**2
            away = r > 0
            dq = np.where(away, regular - (dimensions + 1) * q / np.where(away, r, 1), regular / (dimensions + 2))
            return np.array([r * h, q / f**n, dq])

        def ends(center, edge, c):
            return np.array([center[0] - self.amplitude, center[2], edge[0] - 1, edge[1]])

        # From the planar wave to the round one in small steps of the dimension.
        r = np.linspace(0, far, 400)
        bell = (self.amplitude - 1) * np.exp(-(r / 4)**2 / 2)
        guess = r, np.array([1 + bell, -bell / 16, (1 + bell)**n * r / 256 * bell]), [2 * self.amplitude + 1.]
        for dimensions in np.linspace(1, self.ndims, 4 * self.ndims - 3):
            solution = solve_bvp(lambda r, y, c: slopes(r, y, c[0], dimensions), ends, *guess, tol=1e-6)
            assert solution.success, solution.message
            guess = solution.x, solution.y, solution.p
        return solution

    def porosity(self, distance):
        return self.background * np.interp(distance / self.length, self.solution.x, self.solution.y[0])

    def overpressure(self, distance, height):
        """Of the fluid over fluid and rock together. height: above the center. Ahead of the wave it opens the pores."""
        rate = -self.speed * self.background * height / self.length**2 * np.interp(
            distance / self.length, self.solution.x, self.solution.y[1])                    # of the porosity
        return self.ratio * self.viscosity * rate
