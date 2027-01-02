"""The exchange with DES's surface when GoSPL runs on several ranks.

gospl_extensions reads GoSPL's elevation vector as if it held the whole mesh in the order of the mesh
file, which is so on one rank. On several ranks each holds the vertices that it owns (glbIDs) and those
with the ghosts (locIDs). Only the exchange is replaced here: GoSPL's processes and the arithmetic of
the interpolation stay those of gospl_extensions.
"""
import types

import numpy as np
from mpi4py import MPI
from scipy.spatial import cKDTree

EPS = 1e-20     # m: a closer point coincides, as in gospl_extensions


def weights(tree, points, k, power):
    """The k nearest points of the tree to each of points, and their inverse distance weights."""
    distance, index = tree.query(points, k=max(1, min(int(k), tree.n)))
    if distance.ndim == 1:
        distance, index = distance[:, None], index[:, None]
    weight = 1/np.maximum(distance, EPS)**power
    same = distance[:, 0] < EPS
    weight[same] = 0
    weight[same, 0] = 1
    return index, weight/weight.sum(axis=1, keepdims=True)


class Exchange:
    def __init__(self, model, comm):
        self.comm = comm
        self.tree = cKDTree(model.mCoords, leafsize=10)
        self.owned = np.concatenate(comm.allgather(np.asarray(model.glbIDs)))
        self.counts = comm.allgather(len(model.glbIDs))
        if not np.array_equal(np.sort(self.owned), np.arange(len(model.mCoords))):
            raise RuntimeError("GoSPL's ranks do not own each vertex of the mesh once")

    def whole(self, owned):
        """The values of the whole mesh from those that each rank owns, on all ranks."""
        gathered = np.empty(len(self.owned))
        self.comm.Allgatherv(np.ascontiguousarray(owned), [gathered, self.counts, None, MPI.DOUBLE])
        values = np.empty_like(gathered)
        values[self.owned] = gathered
        return values

    def at(self, values, points, k, power):
        index, weight = weights(self.tree, points, k, power)
        return (weight*values[index]).sum(axis=1)


def apply_elevation_data(self, elevdata, k=3, power=1.0):
    index, weight = weights(cKDTree(elevdata['coords'], leafsize=10), self.mCoords, k, power)
    elevation = (weight*elevdata['elev'][index]).sum(axis=1)
    self.hGlobal.getArray()[:] = elevation[self.glbIDs]
    self.hLocal.getArray()[:] = elevation[self.locIDs]


def advect(self, dt, k, power):
    """Moves the elevation with the horizontal velocity of DES, as run_and_get_erosion() does."""
    if self.advscheme > 0:
        from gospl._fortran import getfacevelocity
        velocity = np.zeros((self.lpoints, 3))
        velocity[:, 0] = self._vx_override[self.locIDs]
        velocity[:, 1] = self._vy_override[self.locIDs]
        self.hdisp = velocity
        getfacevelocity(self.lpoints, velocity)
        self._advRebuild = True     # else GoSPL keeps the matrix of the last velocity if dt is the same
        self.dt, own_dt = dt, self.dt
        self._varAdvector()
        self.dt = own_dt
        self.hdisp = None
    else:
        start = self.mCoords.copy()
        start[:, 0] -= self._vx_override*dt
        start[:, 1] -= self._vy_override*dt
        exchange = self._des_exchange
        elevation = exchange.at(exchange.whole(self.hGlobal.getArray()), start, k, power)
        self.hGlobal.getArray()[:] = elevation[self.glbIDs]
        self.hLocal.getArray()[:] = elevation[self.locIDs]


def run_and_get_erosion(self, dt, query_pts, k=3, power=1.0):
    uplift = getattr(self, '_upsub_override', None)
    own_uplift, own_tectonics = getattr(self, 'upsub', None), self.tecdata
    if uplift is not None:
        if getattr(self, '_vx_override', None) is not None:
            advect(self, dt, k, power)
            self._vx_override = self._vy_override = None
        # Without tecdata GoSPL applies upsub, but not the tectonics of its own configuration.
        self.upsub, self.tecdata = uplift[self.locIDs], None
    before = self.hGlobal.getArray().copy()
    self.runProcessesForDt(dt, verbose=False, skip_tectonics=False)
    change = self.hGlobal.getArray() - before
    if uplift is not None:
        change -= uplift[self.glbIDs]*dt    # DES has moved its surface by the uplift already
        self.upsub, self.tecdata, self._upsub_override = own_uplift, own_tectonics, None
    return self._des_exchange.at(self._des_exchange.whole(change), query_pts, k, power)


def use_all_ranks(model, comm):
    """Replaces the exchange of the model, unless this rank holds the mesh in the order of its file."""
    ordered = np.array_equal(model.glbIDs, np.arange(len(model.mCoords)))
    if comm.allreduce(ordered, MPI.LAND):
        return
    model._des_exchange = Exchange(model, comm)
    for function in (apply_elevation_data, run_and_get_erosion):
        setattr(model, function.__name__, types.MethodType(function, model))
