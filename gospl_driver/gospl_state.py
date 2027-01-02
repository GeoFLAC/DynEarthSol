"""GoSPL's whole state in a folder beside a frame of DES, so that a restart continues it exactly.

Each rank keeps the attributes of its model that changed since GoSPL's setup: PETSc vectors, matrices
and solver settings as numbers, the rest pickled. A restart sets GoSPL up again, which gives the others,
so it needs the configuration, the versions and the number of GoSPL ranks of the run.

PETSc makes and destroys a distributed object on all ranks together. So if an attribute changed on one
rank, all ranks keep it, and they restore their attributes in the same order.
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

import numpy as np
from petsc4py import PETSc

FORMAT = 2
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


def plain_hash(value, into=None):
    """A SHA-256 hash of what the value holds. Equal values have equal hashes, unlike their pickles, which
    also depend on which parts are the same object."""
    top = into is None
    into = hashlib.sha256() if top else into

    def add(text, data=b''):
        into.update(f'{text}:{len(data)}:'.encode() + data)

    if isinstance(value, np.ndarray) and value.dtype.hasobject:
        add(f'objects {value.shape}')
        plain_hash(value.ravel().tolist(), into)
    elif isinstance(value, (np.ndarray, np.generic)):
        add(f'{value.dtype} {value.shape}', value.tobytes())
    elif isinstance(value, Mapping):
        add(f'mapping {len(value)}')
        for key in sorted(value, key=repr):
            plain_hash(key, into)
            plain_hash(value[key], into)
    elif isinstance(value, (list, tuple)):
        add(f'{type(value).__name__} {len(value)}')
        for item in value:
            plain_hash(item, into)
    elif value is None or isinstance(value, (bool, int, float, complex, str, bytes)):
        add(type(value).__name__, repr(value).encode())
    else:
        add('pickle', pickle.dumps(value, protocol=5))
    return into.hexdigest() if top else None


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
                ranks=value.getComm().size, type=value.getType(), pc=value.getPC().getType(),
                prefix=value.getOptionsPrefix(),
                tolerances=value.getTolerances(), nonzero=value.getInitialGuessNonzero(),
                operators=[names.get(m.handle) for m in value.getOperators()]) if value else None
        elif not isinstance(value, PETSc.Object):
            kept['data'][name] = value
    return kept


def digests(kept):
    return {(kind, name): plain_hash(value)
            for kind, values in kept.items() for name, value in values.items()}


def remember_setup(model):
    """Call this once GoSPL is set up, before its first step."""
    model._des_setup = digests(capture(model))


def changed(model, comm):
    """The attributes that a new setup does not give on some rank, and their hashes. A solver goes with its
    matrices: a restart replaces those, and the solver of the setup would keep the old ones."""
    def compare():
        kept = capture(model)
        now = digests(kept)
        return kept, now, [key for key in now if now[key] != model._des_setup.get(key)]

    kept, now, here = together(comm, compare)
    names = set().union(*comm.allgather(here))
    matrices = {name for kind, name in names if kind == 'matrices'}
    names |= {('solvers', name) for name, solver in kept['solvers'].items()
              if solver and matrices.intersection(solver['operators'])}
    return ({kind: {name: values[name] for name in sorted(values) if (kind, name) in names}
             for kind, values in kept.items()},
            {key: now[key] for key in now if key in names})


def save(model, comm, path):
    """Saves the state in the folder path and returns its number, which the frame of DES keeps."""
    path = Path(path)
    new = Path(f'{path}.new')

    def make_folder():
        if comm.rank == 0:
            shutil.rmtree(new, ignore_errors=True)
            new.mkdir(parents=True)

    def write_rank():
        ids = (model.glbIDs, model.locIDs)
        data = pickle.dumps(dict(kept, ids=ids), protocol=5)
        (new/f'rank-{comm.rank:04d}.pkl').write_bytes(data)
        return hashlib.sha256(data).hexdigest(), plain_hash(dict(hashes, ids=ids))

    def copy_mesh():
        if comm.rank == 0:
            shutil.copyfile(model.meshFile, new/MESH)
            return mesh_hash(new/MESH)

    together(comm, make_folder)
    kept, hashes = changed(model, comm)
    files, contents = zip(*comm.allgather(together(comm, write_rank)))
    manifest = dict(identity(model, comm), time_yr=float(model.tNow), sha256=files, contents=contents,
                    mesh=comm.bcast(together(comm, copy_mesh)))
    number = state_number(manifest)

    def finish():
        if comm.rank == 0:
            (new/MANIFEST).write_text(json.dumps(dict(manifest, state=number), indent=2) + '\n')
            shutil.rmtree(path, ignore_errors=True)
            os.rename(new, path)

    together(comm, finish)
    return number


def mesh_hash(path):
    with np.load(path) as mesh:
        return plain_hash({name: mesh[name] for name in mesh.files})


def state_number(manifest):
    """The number of a state, from what all ranks keep and from the mesh, so equal runs have equal frames."""
    everything = plain_hash([manifest['time_yr'], list(manifest['contents']), manifest['mesh']])
    return int(everything[:8], 16) & 0x7fffffff or 1


def read_manifest(comm, path, number):
    def read():
        manifest = json.loads((Path(path)/MANIFEST).read_text())
        if manifest['state'] != number or state_number(manifest) != number:
            raise ValueError(f'{path} is not of this frame')
        if manifest['ranks'] != comm.size:
            raise ValueError(f'{path} is of {manifest["ranks"]} GoSPL ranks, and this run has {comm.size}')
        return manifest
    return together(comm, read)


def load_mesh(comm, path, number, mesh_file):
    manifest = read_manifest(comm, path, number)

    def copy():
        if comm.rank == 0:
            if mesh_hash(Path(path)/MESH) != manifest['mesh']:
                raise ValueError(f'{path} is damaged: {MESH}')
            shutil.copyfile(Path(path)/MESH, mesh_file)

    together(comm, copy)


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
        solver = PETSc.KSP().create(comm if kept['ranks'] == comm.size else PETSc.COMM_SELF)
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
