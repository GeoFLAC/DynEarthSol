"""Shared configuration, solver invocation, output and mesh helpers for functional checks."""
import configparser
import hashlib
import itertools
import math
import os
from pathlib import Path
import re
import subprocess

# Records of a save or checkpoint that differ between a fresh and a restarted run of the same physics.
RUNTIME_RECORDS = ('walltime_sec', 'frame id', 'provenance')


SIDES = ('x0', 'x1', 'y0', 'y1', 'z0', 'z1')


def reset_boundaries(bc, **values):
    for side in SIDES:
        for name, value in values.items():
            bc[f'{name}_{side}'] = value


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def checkpoint_file(path):
    """The .vtkhdf file of a save or checkpoint path; None if it does not exist."""
    hdf = Path(str(path) + '.vtkhdf')
    return hdf if hdf.is_file() else None


def fields(path):
    """Payload bytes of a save or checkpoint by dataset path, plus '@<path>.layout' with each
    dataset's shape and dtype."""
    import h5py
    import numpy as np
    found = checkpoint_file(path)
    assert found is not None, path
    result = {}
    with h5py.File(found, 'r') as stream:
        def read_dataset(name, obj):
            if isinstance(obj, h5py.Dataset):
                value = obj[...]
                if np.issubdtype(value.dtype, np.number):
                    assert np.isfinite(value).all(), (found, name)
                result[name] = value.tobytes()
                result['@' + name + '.layout'] = str((value.shape, value.dtype.str)).encode()
        stream.visititems(read_dataset)
    return result


def checkpoint_array(path, name):
    """Flat array of a named field in a save or checkpoint."""
    return checkpoint_arrays(path, (name,))[name]


def checkpoint_arrays(path, names):
    """Read selected named fields as flat arrays from a single save or checkpoint."""
    import h5py
    import numpy as np
    found = checkpoint_file(path)
    assert found is not None, path
    with h5py.File(found, 'r') as stream:
        data = {name: stream[name][...].ravel() for name in names}
    for name, value in data.items():
        if np.issubdtype(value.dtype, np.number):
            assert np.isfinite(value).all(), (found, name)
    return data


def edit_checkpoint(path, replace=None, rename=None, add=None, *, drop=()):
    """Edit a save or checkpoint in place: set the datasets in replace
    (name -> value, or a function of the current array), move those in rename (name -> new
    name), and create the root datasets in add (name -> array) that the file does not hold, such
    as the material volume fractions of a frame before the first remesh. Delete datasets
    named in drop. A file whose coordinate is replaced also loses its reference volumes, which
    belong to the old mesh. A virtual dataset is written through to the part of its source it maps,
    such as the first two columns of a 2D vector stored with three components."""
    import h5py
    import numpy as np
    found = checkpoint_file(path)
    assert found is not None, path
    with h5py.File(found, 'r+') as stream:
        for name, value in (replace or {}).items():
            dataset = stream[name]
            if callable(value):
                value = value(np.asarray(dataset[...]).copy())
            elif dataset.is_virtual and dataset.ndim > 1 and np.isscalar(value):
                # Write a virtual field in one selection so the fill reaches every row.
                value = np.full(dataset.shape, value, dtype=dataset.dtype)
            dataset[...] = value
        for name, new in (rename or {}).items():
            stream.move(name, new)
        for name, value in (add or {}).items():
            assert name not in stream, name
            stream.create_dataset(name, data=np.asarray(value))
        for name in drop:
            del stream[name]
        if 'coordinate' in (replace or {}):
            for key in ('volume_ref', 'Checkpoint/volume_ref'):
                if key in stream:
                    del stream[key]


def volume_drift(volume, reference, conn):
    """The drift of volume_drift() in geometry.hpp, with nodal averages of these volumes."""
    import numpy as np
    z = (volume - reference)/(volume + reference)
    growth = 2*z*(1 + z**2*(1/3 + z**2/5))   # the series of log_ratio(), for ln(volume/reference)
    weight = np.repeat(volume, conn.shape[1])
    nodal = (np.bincount(conn.ravel(), np.repeat(growth, conn.shape[1])*weight) /
             np.bincount(conn.ravel(), weight))
    return growth - nodal[conn].mean(axis=1)


def drift_penalty_law():
    """The soft and dilating shares, knee and exponent of volume_drift_stress(), as geometry.hpp states them."""
    text = (Path(__file__).resolve().parents[2]/'geometry.hpp').read_text()
    return [float(re.search(rf'constexpr double drift_penalty_{name} = ([0-9.e+-]+);', text)[1])
            for name in ('soft', 'dilating', 'knee', 'exponent')]


def volume_drift_stress(bulk, drift, dilation=0):
    """The penalty of volume_drift_stress() in geometry.hpp; the dilation angle is in degrees."""
    import numpy as np
    soft, stiff, knee, exponent = drift_penalty_law()
    return bulk*drift*(soft + stiff*np.sin(np.radians(dilation))/(1 + np.abs(drift)/knee)**exponent)


def record_name(key):
    """Field name of a fields() key, without its HDF5 group path or layout marker."""
    name = key.rsplit('/', 1)[-1].lstrip('@')
    return name[:-len('.layout')] if name.endswith('.layout') else name


def runtime_key(key):
    """True for runtime metadata, which differ between fresh and restarted runs: the cfg record of
    /provenance differs too."""
    return record_name(key) in RUNTIME_RECORDS or key.lstrip('@').split('/')[0] == 'provenance'


def physical_differences(a, b, rtol=None):
    """Sorted non-runtime keys whose fields() payloads differ; rtol: record name -> float64 tolerance."""
    rtol = rtol or {}
    def same(key):
        if a.get(key) == b.get(key):
            return True
        if record_name(key) not in rtol or key not in a or key not in b:
            return False
        import numpy as np
        return np.allclose(np.frombuffer(a[key]), np.frombuffer(b[key]), rtol=rtol[record_name(key)], atol=0)
    return sorted(key for key in a.keys() | b.keys() if not runtime_key(key) and not same(key))


def compare_continuation(folder, original, resumed):
    """Assert resumed's later saves/checkpoints match original's physics; return the payload count."""
    payloads = 0
    for frame in resumed.frames[1:]:
        a = fields(Path(folder)/f'{original}.save.{frame:06d}')
        b = fields(Path(folder)/f'resumed.save.{frame:06d}')
        different = physical_differences(a, b)
        assert not different, different
        payloads += sum(not runtime_key(key) for key in a)
    return payloads


def simplex_volumes(x, conn):
    """Area (2D) or volume (3D) of each simplex conn over the node coordinates x."""
    import numpy as np
    cells = x[conn]
    return np.abs(np.linalg.det(cells[:, 1:]-cells[:, :1]))/math.factorial(conn.shape[1]-1)


def lumped_volumes(x, conn, volumes=None):
    """Nodal sum of an equal vertex share of each cell's volume (default simplex_volumes)."""
    import numpy as np
    if volumes is None:
        volumes = simplex_volumes(x, conn)
    lumped = np.zeros(len(x))
    np.add.at(lumped, conn, np.broadcast_to((volumes/conn.shape[1])[:, None], conn.shape))
    return lumped


def simplex_gradients(x, conn):
    """Constant P1 shape-function gradients of each simplex, shaped (cells, vertices, dimensions)."""
    import numpy as np
    vertices = np.concatenate((np.ones((*conn.shape, 1)), x[conn]), axis=2)
    return np.linalg.inv(vertices)[:, 1:, :].swapaxes(1, 2)


def probe_interpolation(coord, conn, probes):
    """Locate each probe in the source simplex mesh and return its P1 weights."""
    import numpy as np
    cells = coord[conn]
    lower, upper = cells.min(axis=1), cells.max(axis=1)
    nodes, weights = [], []
    for point in probes:
        # Allow roundoff at shared faces.
        candidates = np.flatnonzero(np.all((lower - 1e-12 <= point) & (point <= upper + 1e-12), axis=1))
        if not candidates.size:
            raise ValueError(f'No simplex bounds include probe {point}')
        corners = cells[candidates]
        edges = (corners[:, 1:] - corners[:, :1]).transpose(0, 2, 1)
        bary = np.linalg.solve(edges, (point - corners[:, 0])[..., None])[..., 0]
        bary = np.column_stack((1 - bary.sum(axis=1), bary))
        inside = np.flatnonzero(np.min(bary, axis=1) >= -1e-11)
        if not inside.size:
            raise ValueError(f'No simplex contains probe {point}')
        j = inside[0]
        nodes.append(conn[candidates[j]])
        weights.append(bary[j])
    return np.asarray(nodes), np.asarray(weights)


def facet_areas(points):
    """Length (2D) or area (3D) of facets given by their vertices, points shaped (..., dimension, dimension)."""
    import numpy as np
    edge = points[..., 1, :]-points[..., 0, :]
    if points.shape[-1] == 2:
        return np.linalg.norm(edge, axis=-1)
    return np.linalg.norm(np.cross(edge, points[..., 2, :]-points[..., 0, :]), axis=-1)/2


def simplex_heights(x, conn, volumes=None):
    """Smallest altitude of each simplex: dimension times its volume over its largest facet."""
    import numpy as np
    if volumes is None:
        volumes = simplex_volumes(x, conn)
    cells = x[conn]
    dim = conn.shape[1]-1
    facets = [facet_areas(cells[:, ids]) for ids in itertools.combinations(range(dim+1), dim)]
    return dim*volumes/np.max(facets, axis=0)


def roller_free(x):
    """Velocity components free of the rollers of a unit-width column: sides x_d = 0 and 1, base z = -1."""
    import numpy as np
    free = np.ones_like(x, dtype=bool)
    for d in range(x.shape[1]-1):
        free[:, d] = ~(np.isclose(x[:, d], 0) | np.isclose(x[:, d], 1))
    free[:, -1] = ~np.isclose(x[:, -1], -1)
    return free


def mesh_measures(model):
    """Coordinates, smallest element height and lumped nodal volumes of a model's first frame."""
    x = model.read_field(model.frames[0], 'coordinate')
    conn = model.read_field(model.frames[0], 'connectivity')
    volumes = simplex_volumes(x, conn)
    return x, float(simplex_heights(x, conn, volumes).min()), lumped_volumes(x, conn, volumes)


def read_config(source=None, **kwargs):
    cfg = configparser.ConfigParser(**kwargs)
    cfg.optionxform = str
    if source is not None:
        with Path(source).open() as stream:
            cfg.read_file(stream)
    return cfg


def write_config(path, cfg):
    with Path(path).open('w') as stream:
        if isinstance(cfg, str):
            stream.write(cfg)
        else:
            cfg.write(stream)


def write_surface_poly(path, x, z, depth, max_area):
    """Write the .poly of a 2D box from z = -depth up to the surface through (x, z), x ascending."""
    points = [(x[0], -depth), (x[-1], -depth), *zip(x[::-1], z[::-1])]
    n = len(points)
    flags = [16, 2, *[32]*(n-3), 1]      # bottom, right, top, left
    Path(path).write_text('\n'.join([
        f'{n} 2 0 0', *(f'{i} {px:.17g} {pz:.17g}' for i, (px, pz) in enumerate(points)),
        f'{n} 1', *(f'{i} {i} {(i+1) % n} {flag}' for i, flag in enumerate(flags)),
        '0', '1', f'0 {(x[0]+x[-1])/2} {-depth/2} 0 {max_area}', '']))


def run_des(exe, folder, name, cfg, timeout=120, *, threads=1, check=True):
    """Run folder/name.cfg, written from cfg unless it is None, logging to name.log.

    threads=None keeps the caller's OMP_NUM_THREADS."""
    folder = Path(folder).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    if cfg is not None:
        write_config(folder/f'{name}.cfg', cfg)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    if threads is not None:
        env['OMP_NUM_THREADS'] = str(threads)
    log = folder/f'{name}.log'
    with log.open('w') as stream:
        result = subprocess.run([str(Path(exe).resolve()), f'{name}.cfg'], cwd=folder,
                                env=env, stdout=stream, stderr=subprocess.STDOUT, timeout=timeout)
    result.stdout = log.read_text()
    if check:
        result.check_returncode()
    return result


def field_names(path):
    """The names of every dataset of an HDF5 file, second names of one object (hard links)
    included, which h5py's visititems() visits once."""
    import h5py
    names = set()
    with h5py.File(path, 'r') as stream:
        def walk(group, prefix):
            for key in group:
                item = group[key]
                if isinstance(item, h5py.Group):
                    walk(item, prefix + key + '/')
                else:
                    names.add(prefix + key)
        walk(stream, '')
    return names


def check_same_fields(folder, name):
    """Every frame of the run name in folder holds the same dataset names: the first frame,
    the regular frames, the frames of a remesh and the last frame of a run, and the first
    frame of a restart."""
    paths = sorted(Path(folder).glob(name + '.save.*.vtkhdf'))
    assert paths, f'{name}: no frame in {folder}'
    names = {path.name: field_names(path) for path in paths}
    every = set().union(*names.values())
    missing = {frame: sorted(every - held)[:6] for frame, held in names.items() if held != every}
    assert not missing, f'{name}: frames lack names that other frames of the run hold: {missing}'

def clip_plane(vertices, axis, limit, sign):
    import numpy as np
    from scipy.spatial import ConvexHull

    distance = sign * (vertices[:, axis] - limit)
    if np.all(distance >= 0.):
        return vertices
    if not np.any(distance > 0.):
        return vertices[:0]
    kept = list(vertices[distance >= 0.])
    for i, j in itertools.combinations(range(len(vertices)), 2):
        if min(distance[i], distance[j]) < 0. < max(distance[i], distance[j]):
            weight = distance[i] / (distance[i] - distance[j])
            crossing = vertices[i] + weight*(vertices[j] - vertices[i])
            crossing[axis] = limit
            kept.append(crossing)
    vertices = np.unique(kept, axis=0)
    return vertices[ConvexHull(vertices).vertices]


def region_budget(record, planes, inlet_density=None):
    """Independently integrate a P1 nodal field with cell weights over plane cuts."""
    import numpy as np
    from scipy.spatial import ConvexHull

    x, cells, density, velocity = record
    density = density if inlet_density is None else np.broadcast_to(inlet_density, density.shape)
    total_mass = 0.
    total_volume = 0.
    momentum = np.zeros(x.shape[1])
    for cell, rho in zip(cells, density):
        points = x[cell]
        vertices = points
        for plane in planes:
            vertices = clip_plane(vertices, *plane)
            if not len(vertices):
                break
        if not len(vertices):
            continue
        if vertices is points:
            volume = float(simplex_volumes(x, cell[None, :])[0])
            integral = volume*velocity[cell].mean(axis=0)
        else:
            hull = ConvexHull(vertices)
            center = vertices[hull.vertices].mean(axis=0)
            gradient = np.linalg.solve(points[1:] - points[0], velocity[cell[1:]] - velocity[cell[0]])
            volume = 0.
            integral = np.zeros(x.shape[1])
            for facet in hull.simplices:
                simplex = np.vstack((vertices[facet], center))
                part = float(simplex_volumes(simplex, np.arange(len(cell))[None, :])[0])
                volume += part
                integral += part*(velocity[cell[0]] + (simplex.mean(axis=0) - points[0]) @ gradient)
        total_volume += volume
        total_mass += rho*volume
        momentum += rho*integral
    return total_volume, total_mass, momentum


def intersection_simplices(a, b):
    """Simplices filling the intersection of two simplices.

    The intersection's vertices are the vertices of each simplex inside the other
    and the crossings of each simplex's edges with the other's facets. A flat or
    empty intersection has no volume and returns no simplices.
    """
    import numpy as np
    from scipy.spatial import ConvexHull, QhullError

    dim = a.shape[1]
    lo, hi = np.maximum(a.min(axis=0), b.min(axis=0)), np.minimum(a.max(axis=0), b.max(axis=0))
    if np.any(hi - lo <= 0.):
        return []
    planes = {0: ConvexHull(a).equations, 1: ConvexHull(b).equations}
    tolerance = 1e-12*max(np.ptp(a, axis=0).max(), np.ptp(b, axis=0).max())

    def inside(points, which):
        eq = planes[which]
        return np.all(points @ eq[:, :dim].T + eq[:, dim] <= tolerance, axis=-1)

    found = [a[inside(a, 1)], b[inside(b, 0)]]
    for own, other, simplex in ((0, 1, a), (1, 0, b)):
        eq = planes[other]
        for i, j in itertools.combinations(range(dim + 1), 2):
            p, q = simplex[i], simplex[j]
            dp, dq = eq[:, :dim] @ p + eq[:, dim], eq[:, :dim] @ q + eq[:, dim]
            cross = dp*dq < 0.
            if not cross.any():
                continue
            t = dp[cross]/(dp[cross] - dq[cross])
            points = p + t[:, None]*(q - p)
            found.append(points[inside(points, other)])
    vertices = np.unique(np.vstack(found), axis=0)
    if len(vertices) <= dim:
        return []
    try:
        hull = ConvexHull(vertices)
    except QhullError:
        return []
    middle = vertices[hull.vertices].mean(axis=0)
    return [np.vstack((vertices[facet], middle)) for facet in hull.simplices]
