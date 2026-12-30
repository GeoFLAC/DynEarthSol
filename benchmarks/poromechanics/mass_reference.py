#!/usr/bin/env python3
"""Independent saturated finite-grain mass and sensible-heat cell references.

These references describe a constant-compressibility fluid and the Eulerian
Biot porosity law, with tension-positive logarithmic bulk strain. Pressure
work and thermoelastic caloric effects are outside this sensible-heat model.
"""
from dataclasses import dataclass
import json
import math

from functools import cached_property
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
import numpy as np


def saturated_volumes(volume, phi, rho_s, rho_l, melted_mass, liquid_out):
    """Final bulk and liquid volumes (m³) at constant phase densities (kg/m³).

    The boundary follows the solid. Melting transfers kg from solid to liquid.
    Net liquid discharge is positive outward in m³.
    """
    solid = (1-phi)*volume - melted_mass/rho_s
    liquid = phi*volume + melted_mass/rho_l - liquid_out
    return solid+liquid, liquid


def spherical_factors(k, g):
    r = k/g
    return 1+.75*r, 5*(3*r+4)/(9*r+8)


def spherical_mixture(fractions, bulk, shear, biot):
    """Independent two-variable fixed point for the 3D spherical SC equations."""
    w = np.atleast_2d(np.asarray(fractions, dtype=float))
    k, g, a = (np.broadcast_to(v, (w.shape[1],)) for v in (bulk, shear, biot))
    bulk, shear = w@k, w@g
    for _ in range(256):
        z = shear*(9*bulk+8*shear)/(6*(bulk+2*shear))
        l = 4*shear/3
        kn = 1/np.sum(w/(k+l[:, None]), axis=1)-l
        gn = 1/np.sum(w/(g+z[:, None]), axis=1)-z
        if np.allclose(kn,bulk,rtol=5e-15,atol=0) and np.allclose(gn,shear,rtol=5e-15,atol=0):
            vol = w/(k+l[:, None])
            return kn, gn, (vol@a)/vol.sum(axis=1)
        bulk, shear = kn, gn
    raise ArithmeticError('Spherical mixture reference did not converge')


class Transport:
    """Independent semidiscrete saturated transport on an accepted strain path.

    Shape gradients come from inverse vertex matrices. An antisymmetric face
    matrix transports mass and upwind sensible heat, and an independent Radau
    integrator supplies the temporal reference. Mechanical strain is an input
    to this transport-stage check, not an independently solved equilibrium.
    """
    def __init__(self, model, permeability):
        self.cell = Cell()
        self.x = model.read_field(0,'coordinate')
        self.conn = model.read_field(0,'connectivity')
        dim = self.x.shape[1]
        self.nn, self.ne = len(self.x), len(self.conn)
        vertices = np.concatenate((np.ones((*self.conn.shape,1)),self.x[self.conn]),axis=2)
        self.gradient = np.linalg.inv(vertices)[:,1:,:].swapaxes(1,2)
        self.volume = np.abs(np.linalg.det(self.x[self.conn][:,1:]-self.x[self.conn][:,:1]))/math.factorial(dim)
        eps0 = model.read_field(0,'strain')[:,:dim].sum(axis=1)
        eps1 = model.read_field(model.frames[-1],'strain')[:,:dim].sum(axis=1)
        self.v0 = self.volume*np.exp(eps0)
        self.de = eps1-eps0
        self.p0 = model.read_field(0,'pore pressure')
        self.t0 = model.read_field(0,'temperature')
        self.phi0 = model.read_field(0,'porosity')
        self.cs = model.read_field(0,'solid heat capacity')
        self.fixed = np.isclose(self.x[:,0],0)|np.isclose(self.x[:,0],1)
        self.mobility = permeability/1e-3
        self.duration = model.time[-1]
        self.lag = self.scatter(self.v0[:,None]/self.conn.shape[1]*
            self.density(self.p0,self.t0)[self.conn]*self.cell.alpha**2/(2e7+(1e7/3 if dim==2 else 0)))
        self.sources = []
        for xyz, rate, window in (([.25]*(dim-1)+[-.25],.001,(.13,.47)),
                                   ([.75]*(dim-1)+[-.75],-.0005,(0.,1.))):
            for e, matrix in enumerate(vertices):
                weights = np.linalg.solve(matrix.T,np.r_[1.,xyz])
                if weights.min() >= -1e-12:
                    nodal = np.zeros(self.nn)
                    np.add.at(nodal,self.conn[e],weights*rate)
                    self.sources.append((nodal,window))
                    break
            else:raise AssertionError('Reference point lies outside the mesh')

    def scatter(self, values):
        result = np.zeros(self.nn)
        np.add.at(result,self.conn,np.broadcast_to(values,self.conn.shape))
        return result

    def density(self, p, t):
        return self.cell.rho0*np.exp(p/self.cell.fluid_bulk-self.cell.fluid_expansion*(t-273.))

    def state(self, p, t, fraction):
        c = self.cell
        phi, k, _ = c.frame(fraction*self.de[:,None]+
            (p[self.conn]-self.p0[self.conn].mean(axis=1)[:,None])/c.grain_bulk)
        alpha = 1-k/c.grain_bulk
        rho = self.density(p,t)[self.conn]
        weight = self.v0[:,None]*np.exp(fraction*self.de[:,None])/self.conn.shape[1]
        mass = self.scatter(weight*rho*phi)
        mp = self.scatter(weight*rho*(phi/c.fluid_bulk+(alpha-phi)/c.grain_bulk))
        mt = self.scatter(-weight*rho*phi*c.fluid_expansion)
        moving = self.scatter(weight*rho*alpha*self.de[:,None])/self.duration
        return mass,mp,mt,moving

    def darcy_fluxes(self, p, t, retention=None, gravity=0.):
        local_p = p[self.conn]
        gradient_p = np.einsum('ejd,ej->ed',self.gradient,local_p)
        rho = self.density(p,t)[self.conn]
        gradient_p[:,-1] += gravity*rho.mean(axis=1)
        q = -self.mobility*gradient_p
        if retention is not None:
            q *= retention.kr(local_p).mean(axis=1)[:,None]
        delta = self.gradient[:,:,None,:]-self.gradient[:,None,:,:]
        volume_flux = -self.volume[:,None,None]/self.conn.shape[1]*np.einsum('eijd,ed->eij',delta,q)
        upwind_rho = np.where(volume_flux>=0,rho[:,:,None],rho[:,None,:])
        return volume_flux, volume_flux*upwind_rho

    def rates(self, p, t, start, stop, hot=False):
        local_t = t[self.conn]
        volume_flux, mass_flux = self.darcy_fluxes(p,t)
        upwind_t = np.where(volume_flux>=0,local_t[:,:,None],local_t[:,None,:])
        mrate = self.scatter(-mass_flux.sum(axis=2))
        conduction = 2*self.volume[:,None,None]*np.einsum('eid,ejd->eij',self.gradient,self.gradient)
        erate = self.scatter(-(self.cell.fluid_heat*mass_flux*upwind_t).sum(axis=2)-
                             np.einsum('eij,ej->ei',conduction,local_t))
        for i,(source,window) in enumerate(self.sources):
            a,b = np.array(window)*self.duration
            ratio = float(a<=start<b) if start==stop else max(0.,min(stop,b)-max(start,a))/(stop-start)
            source_t = np.full(self.nn,333.) if hot and i==0 else t
            flow = ratio*source*self.density(p,source_t)
            mrate += flow
            erate += self.cell.fluid_heat*source_t*flow
        return mrate,erate

    def solve(self):
        from scipy.integrate import solve_ivp
        def derivative(time,y):
            p,t = y[:self.nn],y[self.nn:]
            mass,mp,mt,moving = self.state(p,t,time/self.duration)
            rm,re = self.rates(p,t,phase,phase)
            cf = self.cell.fluid_heat
            split = np.where(self.fixed,0.,self.lag*(p-self.p0))
            capacity = self.cs+cf*(mass+split)
            # Differentiate E=(Cs+cf(M+R))*T and eliminate d(M+R)/dt
            # using the independently assembled mass flux.
            tdot = (re-cf*t*rm)/capacity
            pdot = (rm-moving-mt*tdot)/(mp+self.lag)
            pdot[self.fixed] = 0
            return np.r_[pdot,tdot]
        y = np.r_[self.p0,self.t0]
        for a,b in zip((0.,.13,.47),(.13,.47,1.)):
            phase = .5*(a+b)*self.duration
            solution = solve_ivp(derivative,(a*self.duration,b*self.duration),y,method='Radau',
                                 rtol=2e-10,atol=np.r_[np.full(self.nn,1e-5),np.full(self.nn,1e-10)])
            assert solution.success,solution.message
            y = solution.y[:,-1]
        return y[:self.nn],y[self.nn:]


@dataclass(frozen=True)
class Cell:
    alpha: float = .98
    phi0: float = .25
    grain_bulk: float = 1e9
    fluid_bulk: float = 1e8
    rho0: float = 1000.
    fluid_expansion: float = 2e-4
    solid_expansion: float = 0.
    reference_temperature: float = 273.
    reference_volume: float = 1.
    solid_density: float = 2650.
    solid_heat: float = 1000.
    fluid_heat: float = 4180.
    shear: float = 1e7

    @cached_property
    def path(self):
        """Independently integrate spherical DEM in log bulk modulus and
        then the three coupled incremental equations in volume strain."""
        k0 = self.grain_bulk*(1-self.alpha)
        def backward(u, y):
            p, q = spherical_factors(k0*math.exp(u),y[0])
            return y[0]*q/p, 1/p
        def solve(f, x, y):
            sol = solve_ivp(f,(0,x),y,method='DOP853',rtol=3e-14,atol=1e-17,dense_output=True)
            assert sol.success, sol.message
            return sol.sol
        u = -math.log1p(-self.alpha)
        _, t = solve(backward,u,[self.shear,0])(u)
        limit = self.phi0/(-math.expm1(-t))
        if limit > 1+1e-12:
            return None
        def rate(x, state):
            phi,k,g = state
            p,q = spherical_factors(k,g)
            slope = 1-k/self.grain_bulk-phi
            return slope, -k*p*slope/(limit-phi), -g*q*slope/(limit-phi)
        start = [self.phi0,k0,self.shear]
        return solve(rate,-.1,start), solve(rate,min(.05,.8*(limit-self.phi0)),start), limit

    def frame(self, x):
        if self.path is None:
            return (self.alpha-(self.alpha-self.phi0)*np.exp(-x),
                    (1-self.alpha)*self.grain_bulk, self.shear)
        if np.min(x) < self.path[0].t_min or np.max(x) > self.path[1].t_max:
            raise ValueError('Reference strain outside the integrated path')
        if np.ndim(x) == 0:
            return self.path[int(x>0)](x)
        values = np.asarray(x).ravel()
        result = np.empty((3,len(values)))
        for sol, mask in zip(self.path, (values <= 0, values > 0)):
            if mask.any():
                result[:,mask] = sol(values[mask])
        return result.reshape((3,)+x.shape)

    def lag(self, dim, x):
        _, k, g = self.frame(x)
        return (1-k/self.grain_bulk)**2/(k+(g/3 if dim==2 else 0))

    def shear_slope(self, y):
        phi,k,g = self.frame(y)
        return -g*spherical_factors(k,g)[1]/(self.path[2]-phi) if self.path is not None else 0.

    def axial_shear(self, y, eps):
        """Derivative of the uniaxial shear energy G(phi) * 2 eps² / 3."""
        phi,k,g = self.frame(y)
        if self.path is None:
            return 0., 4*g*eps/3
        q = (2/3)*eps**2
        slope = self.shear_slope(y)
        return slope*q, (g+(1-phi)*slope)*q + 4*g*eps/3

    def coordinate(self, target, norm):
        if self.path is None:
            return target
        def residual(z):
            return z+self.shear_slope(z)*norm/self.grain_bulk-target
        return brentq(residual,self.path[0].t_min,self.path[1].t_max,xtol=1e-17)

    def axial_coordinate(self, eps, pressure_change=0.):
        """Solve directly from the undeformed state, independent of solver history."""
        return self.coordinate(eps+pressure_change/self.grain_bulk,(2/3)*eps**2)

    def axial_stress(self, y, eps, pressure):
        """Total stress from the integrated bulk law and shear energy."""
        bulk = quad(lambda z: self.frame(z)[1],0,y,epsabs=1e-9,epsrel=2e-13)[0]
        return bulk-pressure+self.axial_shear(y,eps)[1]

    def axial(self, strain, steps, start=0., sealed=True):
        """Start drained, then advance under prescribed strain at constant temperature."""
        y = self.axial_coordinate(start)
        p = 0.
        initial = math.exp(start)*self.frame(y)[0]
        for e in np.linspace(start,strain,steps+1)[1:]:
            z = self.axial_coordinate(e,p)
            if sealed:
                def mass_error(dp):
                    phi = self.frame(z+dp/self.grain_bulk)[0]
                    return math.exp(e+(p+dp)/self.fluid_bulk)*phi-initial
                span = min(.01*self.grain_bulk,.2*self.fluid_bulk)
                dp = brentq(mass_error,-span,span,xtol=1e-10)
                p += dp
                z += dp/self.grain_bulk
            y = z
        return p,self.axial_stress(y,strain,p),y


    @property
    def initial_mass(self):
        return self.rho0*self.phi0*self.reference_volume

    @property
    def solid_capacity(self):
        return (1-self.phi0)*self.solid_density*self.solid_heat*self.reference_volume

    def porosity(self, pressure, temperature, strain=0., closure=0.):
        theta = temperature-self.reference_temperature
        return self.frame(strain+pressure/self.grain_bulk-self.solid_expansion*theta-closure)[0]

    def density(self, pressure, temperature):
        return self.rho0*math.exp(pressure/self.fluid_bulk-
            self.fluid_expansion*(temperature-self.reference_temperature))

    def mass(self, pressure, temperature, strain=0., closure=0.):
        return self.reference_volume*math.exp(strain)*self.porosity(
            pressure, temperature, strain, closure)*self.density(pressure, temperature)

    def energy(self, pressure, temperature, strain=0., closure=0.):
        return (self.solid_capacity+self.fluid_heat*self.mass(
            pressure, temperature, strain, closure))*temperature

    def sealed_pressure(self, temperature, strain=0., closure=0.):
        lower = -min(.02*self.grain_bulk,.1*self.fluid_bulk)
        upper = -lower
        while self.mass(lower, temperature, strain, closure) > self.initial_mass:
            lower *= 2
        while self.mass(upper, temperature, strain, closure) < self.initial_mass:
            upper = lower+2*(upper-lower)
        return brentq(lambda p: self.mass(p, temperature, strain, closure)-self.initial_mass,
                       lower, upper, xtol=1e-7)

    def drained_heat(self, temperature):
        """Supplied heat at p=0, fixed volume and zero solid expansion."""
        assert self.solid_expansion == 0
        theta, a = temperature-self.reference_temperature, self.fluid_expansion
        integral = -math.expm1(-a*theta)/a if a else theta
        return self.solid_capacity*theta+self.fluid_heat*self.initial_mass*integral

    def drained_outflow_heat(self, temperature):
        assert self.solid_expansion == 0
        theta, a = temperature-self.reference_temperature, self.fluid_expansion
        if not a:
            return 0.
        lost = -math.expm1(-a*theta)
        integral = (lost-a*theta*math.exp(-a*theta))/a
        return self.fluid_heat*self.initial_mass*(self.reference_temperature*lost+integral)

    def injection_time(self, temperature, inlet_temperature, volume_rate):
        """Well-mixed drained cell; natural outflow is at cell temperature."""
        inflow_mass = self.density(0., inlet_temperature)*volume_rate
        span = inlet_temperature-self.reference_temperature
        upper = -math.log1p(-(temperature-self.reference_temperature)/span)
        # Logarithmic distance from Tin cancels the endpoint pole. The
        # quadrature stays smooth even when a root bracket approaches Tin.
        return quad(lambda s: (self.solid_capacity+self.fluid_heat*self.mass(0.,
            inlet_temperature-span*math.exp(-s)))/(self.fluid_heat*inflow_mass),
            0., upper, epsabs=1e-10, epsrel=1e-12)[0]


def checks():
    cell = Cell()
    worst = dict(sealed_mass=0., mass_tangent=0., energy_identity=0.)
    for strain in (0., -.01, .01):
        for temperature in (273., 283., 323.):
            p = cell.sealed_pressure(temperature, strain)
            worst['sealed_mass'] = max(worst['sealed_mass'], abs(
                cell.mass(p, temperature, strain)/cell.initial_mass-1))
            phi = cell.porosity(p, temperature, strain)
            alpha = 1-cell.frame(strain+p/cell.grain_bulk)[1]/cell.grain_bulk
            tangent = cell.reference_volume*math.exp(strain)*cell.density(p, temperature)*(
                phi/cell.fluid_bulk+(alpha-phi)/cell.grain_bulk)
            numeric = (cell.mass(p+10., temperature, strain)-cell.mass(p-10., temperature, strain))/20
            worst['mass_tangent'] = max(worst['mass_tangent'], abs(numeric/tangent-1))
    for theta in (1., 10., 50.):
        t = cell.reference_temperature+theta
        residual = cell.energy(0., t)-cell.energy(0., cell.reference_temperature)+\
                   cell.drained_outflow_heat(t)-cell.drained_heat(t)
        worst['energy_identity'] = max(worst['energy_identity'], abs(residual)/cell.drained_heat(t))
    equal = Cell(grain_bulk=1e8, shear=1e6)
    for eps in (-.01, 0., .01):
        p = equal.sealed_pressure(equal.reference_temperature, eps)
        assert abs(p+equal.fluid_bulk*eps) < 3e-8
    # The incompressible, non-expanding mixing limit has a closed exponential.
    mixing = Cell(fluid_expansion=0.)
    inlet, rate, time = 323., .001, 50.
    capacity = mixing.solid_capacity+mixing.fluid_heat*mixing.initial_mass
    target = inlet-(inlet-mixing.reference_temperature)*math.exp(
        -mixing.fluid_heat*mixing.rho0*rate*time/capacity)
    mixing_error = abs(mixing.injection_time(target, inlet, rate)/time-1)
    assert worst['sealed_mass'] < 2e-14 and worst['mass_tangent'] < 2e-8
    assert worst['energy_identity'] < 1e-12 and mixing_error < 1e-12
    return dict(reference_only=True, passed=True, errors=worst, mixing_time_error=mixing_error)


if __name__ == '__main__':
    print(json.dumps(checks(), indent=2))
