#!/usr/bin/env python3
"""Check how gospl_driver/gospl_state.py saves and restores a state, on two MPI ranks and without GoSPL's steps.

    mpiexec -n 2 python check_gospl_state.py OUT

Activate the gospl environment first. A small model with PETSc objects stands in for GoSPL.

- A matrix that changed in the rows of one rank only is restored, and a solver whose settings did not
  change solves with it, not with the matrix of the setup.
- A frame does not accept the state of another run with the same surface and time but another sediment.
- Another mesh in the folder is refused.
"""
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace

from mpi4py import MPI
import numpy as np
from petsc4py import PETSc

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'gospl_driver'))
import gospl_state

COMM = MPI.COMM_WORLD
N = 4       # rows of each rank


class Model(SimpleNamespace):
    def matrix(self, diagonal):
        first = COMM.rank*N
        matrix = PETSc.Mat().createAIJ(size=((N, None), (N, None)), comm=COMM, csr=(
            np.arange(N + 1, dtype=PETSc.IntType), np.arange(first, first + N, dtype=PETSc.IntType), diagonal))
        matrix.setLGMap(self.lgmap_row, self.lgmap_col)
        return matrix


def set_up(mesh):
    """The model after its setup, which a restart repeats."""
    ids = np.arange(COMM.rank*N, (COMM.rank + 1)*N, dtype=PETSc.IntType)
    rows = PETSc.LGMap().create(ids, comm=COMM)
    model = Model(input={'time': {'start': 0., 'end': 1.}}, meshFile=str(mesh), tNow=0., glbIDs=ids, locIDs=ids,
                  lgmap_row=rows, lgmap_col=rows, sediment=np.zeros(N))
    model.hGlobal = PETSc.Vec().createMPI((N, None), comm=COMM)
    model.A = model.matrix(np.full(N, 2.))
    model.B = model.matrix(np.full(N, 3.))
    model.solver = PETSc.KSP().create(COMM)
    model.solver.setType('preonly')
    model.solver.getPC().setType('jacobi')
    model.solver.setOperators(model.A, model.A)
    gospl_state.remember_setup(model)
    return model


def step(model, sediment):
    """A step that changes A in the rows of rank 1 only and B in those of rank 0 only."""
    model.tNow = 10.
    model.sediment = np.full(N, sediment)
    for name, rank, value in (('A', 1, 5.), ('B', 0, 7.)):
        getattr(model, name).destroy()
        setattr(model, name, model.matrix(np.full(N, value if COMM.rank == rank else {'A': 2., 'B': 3.}[name])))
    model.solver.setOperators(model.A, model.A)
    return model


def solve(model):
    right, solution = model.A.createVecs()
    right.set(10.)
    model.solver.solve(right, solution)
    return solution.getArray().copy()


def refused(action, text):
    try:
        action()
    except gospl_state.StateError as error:
        assert text in str(error), error
    else:
        raise AssertionError(f'not refused: {text}')


def main():
    out = Path(sys.argv[1])
    if COMM.rank == 0:
        out.mkdir(parents=True)
        np.savez(out/'mesh.npz', v=np.arange(6.))
        np.savez(out/'other.npz', v=np.arange(6.) + 1)
    COMM.Barrier()

    model = step(set_up(out/'mesh.npz'), 1.)
    number = gospl_state.save(model, COMM, out/'one')
    restored = set_up(out/'mesh.npz')
    gospl_state.load(restored, COMM, out/'one', number)
    expected = np.full(N, 10/(5. if COMM.rank == 1 else 2.))
    for name, result in (('run', solve(model)), ('restart', solve(restored))):
        assert np.array_equal(result, expected), (name, result, expected)
    assert np.array_equal(restored.B.getValuesCSR()[2], model.B.getValuesCSR()[2])
    assert np.array_equal(restored.sediment, model.sediment) and restored.tNow == model.tNow

    assert gospl_state.save(step(set_up(out/'mesh.npz'), 1.), COMM, out/'equal') == number
    assert gospl_state.save(restored, COMM, out/'again') == number
    assert gospl_state.save(step(set_up(out/'mesh.npz'), 2.), COMM, out/'two') != number
    refused(lambda: gospl_state.load(set_up(out/'mesh.npz'), COMM, out/'two', number), 'is not of this frame')

    gospl_state.load_mesh(COMM, out/'one', number, out/'copy.npz')
    COMM.Barrier()
    if COMM.rank == 0:
        shutil.copyfile(out/'other.npz', out/'one'/gospl_state.MESH)
    COMM.Barrier()
    refused(lambda: gospl_state.load_mesh(COMM, out/'one', number, out/'copy.npz'), 'is damaged')
    if COMM.rank == 0:
        print('a state is restored on all ranks; those of another run or mesh are refused')


if __name__ == '__main__':
    try:
        main()
    except BaseException:       # the other rank may wait for this one
        import traceback
        traceback.print_exc()
        sys.stderr.flush()
        COMM.Abort(1)
