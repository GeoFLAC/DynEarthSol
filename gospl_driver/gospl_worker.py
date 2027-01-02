#!/usr/bin/env python3
"""GoSPL's side of a coupled run of an MPI build of DES. run_coupled.py starts it on GoSPL's ranks.

Rank 0 answers the calls of gospl-remote.cxx, which describes the messages, and all ranks run each
call together. An error that all ranks see alike goes back to DES. Any other one ends GoSPL's
processes, since the other ranks may wait for the failing one, and DES stops when the socket closes.
"""
import os
import socket
import struct
import sys
import time
import traceback

import numpy as np
from mpi4py import MPI

import gospl_python_interface as bridge

import gospl_state
from gospl_surface import use_all_ranks

COMM = MPI.COMM_WORLD
HEADER = struct.Struct('=3q')   # status, bytes of text, number of doubles
POLL = 1e-3                     # s, between two looks of an idle rank


class CallError(Exception):
    """An error of a call that all ranks raise together."""


def receive(connection, size):
    data = bytearray(size)
    view = memoryview(data)
    while view:
        got = connection.recv_into(view)
        if not got:
            raise EOFError
        view = view[got:]
    return data


def next_call(connection):
    """The operation, text and numbers that rank 0 gets, on all ranks; None after DES has gone."""
    length = np.zeros(2, dtype=np.int64)
    if COMM.rank == 0:
        try:
            length[:] = HEADER.unpack(receive(connection, HEADER.size))[1:]
            text = np.frombuffer(receive(connection, length[0]), dtype=np.uint8)
            values = np.frombuffer(receive(connection, 8*length[1]))
        except (EOFError, ConnectionError):
            length[0] = -1
    # DES may compute for long between two calls. An MPI library waits at full load, so sleep.
    request = COMM.Ibcast(length)
    while not request.Test():
        time.sleep(POLL)
    if length[0] < 0:
        return None
    if COMM.rank:
        text, values = np.empty(length[0], dtype=np.uint8), np.empty(length[1])
    COMM.Bcast(text)
    COMM.Bcast(values)
    operation, _, text = text.tobytes().decode().partition('\n')
    return operation, text, values


def points(values):
    """Splits the arguments of a call: keywords, coordinates, and what follows them."""
    n, k, power = int(values[0]), int(values[1]), values[2]
    return dict(k=k, power=power), values[3:3 + 3*n].reshape(n, 3), values[3 + 3*n:]


class Worker:
    model = None

    def create(self, text, values):
        handle = bridge.create_enhanced_model(text)
        if COMM.allreduce(handle, MPI.MIN) < 0:
            raise CallError(f'cannot set up GoSPL from {text}; see gospl-worker.log')
        self.model = bridge._models[handle]
        use_all_ranks(self.model, COMM)
        gospl_state.remember_setup(self.model)
        return [handle]

    def destroy(self, text, values):
        for handle in list(bridge._models):
            bridge.destroy_model(handle)
        self.model = None

    def clock(self, text, values):
        return [self.model.tNow, self.model.dt]

    def elevation(self, text, values):
        how, coords, elevation = points(values)
        self.model.apply_elevation_data(dict(coords=coords, elev=elevation), **how)

    def velocity(self, text, values):
        how, coords, velocity = points(values)
        self.model.set_surface_velocity(coords, *velocity.reshape(3, -1), **how)

    def erosion(self, text, values):
        how, coords, (dt,) = points(values)
        change = self.model.run_and_get_erosion(dt, coords, **how)
        if not np.isfinite(change).all():
            raise CallError("GoSPL's change of the surface is not finite")
        return change

    def python(self, text, values):
        exec(text, {})

    def python_on_rank_0(self, text, values):
        if COMM.rank == 0:
            exec(text, {})
        COMM.Barrier()

    def save(self, text, values):
        return [gospl_state.save(self.model, COMM, text)]

    def load_mesh(self, text, values):
        path, state, mesh_file = text.split('\n')
        gospl_state.load_mesh(COMM, path, int(state), mesh_file)

    def load(self, text, values):
        path, state = text.split('\n')
        gospl_state.load(self.model, COMM, path, int(state))


def serve(connection):
    worker = Worker()
    while (call := next_call(connection)) is not None:
        operation, text, values = call
        status, message, result = 0, b'', None
        try:
            result = getattr(worker, operation.replace(' ', '_'))(text, values)
        except (CallError, gospl_state.StateError) as error:
            status, message = 1, str(error).encode()
        if COMM.rank == 0:
            result = np.asarray([] if result is None else result, dtype=np.float64)
            connection.sendall(HEADER.pack(status, len(message), len(result)) + message + result.tobytes())
    worker.destroy('', None)


def main():
    connection = None
    if COMM.rank == 0:
        path = os.environ['DES_GOSPL_SOCKET']
        listener = socket.socket(socket.AF_UNIX)
        listener.bind(path + '.new')
        listener.listen(1)
        os.rename(path + '.new', path)      # run_coupled.py waits for this name
        connection, _ = listener.accept()
    serve(connection)


if __name__ == '__main__':
    try:
        main()
    except BaseException:    # SystemExit too: a rank that ends alone leaves the others and DES waiting
        traceback.print_exc()
        sys.stderr.flush()
        COMM.Abort(53)      # EXIT_RUNTIME_GOSPL
