"""GoSPL's whole state in a folder beside a frame of DES, so that a restart continues it exactly.

Each rank keeps the attributes of its model that changed since GoSPL's setup: PETSc vectors, matrices
and solver settings as numbers, the rest pickled. A restart sets GoSPL up again, which gives the others,
so it needs the configuration, the versions and the number of GoSPL ranks of the run.
"""
from collections.abc import Mapping
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import pickle
import shutil
import types
import zlib

import numpy as np
from petsc4py import PETSc

FORMAT = 1
MANIFEST = 'manifest.json'
MESH = 'mesh.npz'
# Attributes that belong to the process or to the output folder of this run.
NOT_KEPT = ('profiler', 'vtkMesh', 'modelRunTime', 'outputDir', '_des_exchange', '_des_setup', '_mesh_kdtree')


class StateError(Exception):
    """A state that cannot be saved or restored. All ranks raise it together."""


def together(comm, action):
    """The result of the action on this rank. If it fails on any rank, all raise a StateError."""
    result = error = None
    try:
        result = action()
    except Exception as caught:     # an error of one rank must reach the others
        error = f'{type(caught).__name__}: {caught}'
    error = next((e for e in comm.allgather(error) if e), None)
    if error:
        raise StateError(error)
    return result


def configuration(model):
    """A checksum of GoSPL's configuration but for the output and the end time, which may change."""
    def plain(value):
        if isinstance(value, Mapping):
            return {str(k): plain(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return [plain(v) for v in value]
        return value.item() if isinstance(value, np.generic) else value

    settings = plain(model.input)
    settings.pop('output', None)
    settings.get('time', {}).pop('end', None)
    return hashlib.sha256(json.dumps(settings, sort_keys=True, default=str).encode()).hexdigest()


def identity(model, comm):
    """What the saved model and the one that a restart sets up must have in common."""
    return dict(format=FORMAT, ranks=comm.size, gospl=version('gospl'),
                petsc='.'.join(map(str, PETSc.Sys.getVersion())), configuration=configuration(model))


def capture(model):
    kept = dict(data={}, vectors={}, matrices={}, solvers={})
    names = {v.handle: k for k, v in vars(model).items() if isinstance(v, PETSc.Mat) and v}
    for name, value in vars(model).items():
        if name in NOT_KEPT or name.startswith('_soluteBudget') or isinstance(value, types.MethodType):
            continue
        if isinstance(value, PETSc.Vec):
            kept['vectors'][name] = (value.getSizes(), value.getComm().size, value.getArray().copy()) if value else None
        elif isinstance(value, PETSc.Mat):
            if value and value.getType() not in ('seqaij', 'mpiaij'):
                raise TypeError(f'{name} is a matrix of type {value.getType()}')
            kept['matrices'][name] = (value.getSizes(), value.getComm().size, value.getValuesCSR()) if value else None
        elif isinstance(value, PETSc.KSP):
            kept['solvers'][name] = dict(
                type=value.getType(), pc=value.getPC().getType(), prefix=value.getOptionsPrefix(),
                tolerances=value.getTolerances(), nonzero=value.getInitialGuessNonzero(),
                operators=[names.get(m.handle) for m in value.getOperators()]) if value else None
        elif not isinstance(value, PETSc.Object):
            kept['data'][name] = value
    return kept


def digests(kept):
    return {(kind, name): hashlib.sha256(pickle.dumps(value, protocol=5)).digest()
            for kind, values in kept.items() for name, value in values.items()}


def remember_setup(model):
    """Call this once GoSPL is set up, before its first step."""
    model._des_setup = digests(capture(model))


def changed(model):
    """The attributes that a new setup does not give."""
    kept = capture(model)
    now = digests(kept)
    return {kind: {name: value for name, value in values.items()
                   if now[kind, name] != model._des_setup.get((kind, name))}
            for kind, values in kept.items()}


def save(model, comm, path):
    """Saves the state in the folder path and returns its number, which the frame of DES keeps."""
    path = Path(path)
    new = Path(f'{path}.new')

    def make_folder():
        if comm.rank == 0:
            shutil.rmtree(new, ignore_errors=True)
            new.mkdir(parents=True)

    def write_rank():
        data = pickle.dumps(dict(changed(model), ids=(model.glbIDs, model.locIDs)), protocol=5)
        (new/f'rank-{comm.rank:04d}.pkl').write_bytes(data)
        surface = zlib.crc32(np.float64(model.tNow).tobytes(), zlib.crc32(model.hGlobal.getArray().tobytes()))
        return hashlib.sha256(data).hexdigest(), surface

    together(comm, make_folder)
    checksum, surface = zip(*comm.allgather(together(comm, write_rank)))
    # The number follows from GoSPL's surface and time, so equal runs have equal frames.
    number = zlib.crc32(np.array(surface, dtype=np.uint32).tobytes()) & 0x7fffffff or 1
    same = identity(model, comm)

    def finish():
        if comm.rank == 0:
            shutil.copyfile(model.meshFile, new/MESH)
            (new/MANIFEST).write_text(json.dumps(dict(same, state=number, time_yr=float(model.tNow),
                                                      sha256=checksum), indent=2) + '\n')
            shutil.rmtree(path, ignore_errors=True)
            os.rename(new, path)

    together(comm, finish)
    return number


def read_manifest(comm, path, number):
    def read():
        manifest = json.loads((Path(path)/MANIFEST).read_text())
        if manifest['state'] != number:
            raise ValueError(f'{path} is not of this frame')
        if manifest['ranks'] != comm.size:
            raise ValueError(f'{path} is of {manifest["ranks"]} GoSPL ranks, and this run has {comm.size}')
        return manifest
    return together(comm, read)


def load_mesh(comm, path, number, mesh_file):
    read_manifest(comm, path, number)
    together(comm, lambda: comm.rank == 0 and shutil.copyfile(Path(path)/MESH, mesh_file))


def load(model, comm, path, number):
    manifest = read_manifest(comm, path, number)
    same = identity(model, comm)

    def read_rank():
        for key, value in same.items():
            if manifest[key] != value:
                raise ValueError(f'{path} has another {key} than this run: {manifest[key]}, not {value}')
        data = (Path(path)/f'rank-{comm.rank:04d}.pkl').read_bytes()
        if hashlib.sha256(data).hexdigest() != manifest['sha256'][comm.rank]:
            raise ValueError(f'{path} is damaged: rank-{comm.rank:04d}.pkl')
        kept = pickle.loads(data)
        if not all(map(np.array_equal, kept['ids'], (model.glbIDs, model.locIDs))):
            raise ValueError(f'GoSPL divides its mesh in another way than in {path}')
        return kept

    kept = together(comm, read_rank)
    vars(model).update(kept['data'])
    restore_vectors(model, comm, kept['vectors'])
    restore_matrices(model, comm, kept['matrices'])
    restore_solvers(model, comm, kept['solvers'])


def discard(model, name):
    value = getattr(model, name, None)
    if value:
        value.destroy()


def restore_vectors(model, comm, vectors):
    for name, kept in vectors.items():
        if kept is None:
            discard(model, name)
            setattr(model, name, PETSc.Vec())
            continue
        sizes, ranks, values = kept
        vector = getattr(model, name, None)
        if not vector:
            vector = PETSc.Vec().createMPI(sizes, comm=comm) if ranks > 1 else \
                PETSc.Vec().createSeq(sizes[1], comm=PETSc.COMM_SELF)
            setattr(model, name, vector)
        vector.getArray()[:] = values


def restore_matrices(model, comm, matrices):
    for name, kept in matrices.items():
        discard(model, name)
        if kept is None:
            setattr(model, name, None)
            continue
        sizes, ranks, csr = kept
        matrix = PETSc.Mat().createAIJ(size=sizes, csr=csr, comm=comm if ranks == comm.size else PETSc.COMM_SELF)
        if ranks == comm.size:
            matrix.setLGMap(model.lgmap_row, model.lgmap_col)
        setattr(model, name, matrix)


def restore_solvers(model, comm, solvers):
    for name, kept in solvers.items():
        discard(model, name)
        if kept is None:
            setattr(model, name, None)
            continue
        solver = PETSc.KSP().create(comm)
        solver.setType(kept['type'])
        solver.getPC().setType(kept['pc'])
        if kept['prefix'] is not None:
            solver.setOptionsPrefix(kept['prefix'])
        solver.setTolerances(*kept['tolerances'])
        solver.setInitialGuessNonzero(kept['nonzero'])
        solver.setFromOptions()
        if all(kept['operators']):
            solver.setOperators(*(getattr(model, matrix) for matrix in kept['operators']))
        setattr(model, name, solver)
