#!/usr/bin/env python

from __future__ import print_function, unicode_literals
import sys, os
import numpy as np

# must match constants.hpp
YEAR2SEC = 365.2422 * 86400


def _compaction_records():
    '''The compaction-flow records renamed at restart revision 3, old: new, from their one place,
    utils/convert_checkpoint.py; phi went from "melt fraction" to "liquid porosity".'''
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'utils', 'convert_checkpoint.py')
    spec = importlib.util.spec_from_file_location('_des_convert_checkpoint', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    renamed = dict(module.COMPACTION_RECORDS, **{'melt fraction': 'liquid porosity'})
    return dict(renamed, **{new: old for old, new in renamed.items()})


_RECORD_ALIAS = None


def record_name(f, name):
    '''NAME, or its other name when only that one is in the open file F: a reader asks for a
    compaction-flow record by either name, in a frame of either restart revision (scripts that
    open a frame with h5py use it too). "porosity" has no other name: in a compaction-flow frame
    of revision 3 it is phi plus the void; one of an earlier revision held the hydraulic porosity,
    which that solver did not evolve.'''
    global _RECORD_ALIAS
    if name in f:
        return name
    if _RECORD_ALIAS is None:
        _RECORD_ALIAS = _compaction_records()
    other = _RECORD_ALIAS.get(name)
    return other if other is not None and other in f else name


def _scan_frame(fname):
    import h5py
    with h5py.File(fname, 'r') as f:
        # HDF5Output links every dataset to the root under its plain name, so
        # the .info columns are read the same way as any field.
        try:
            return dict(
                steps=int(f['steps'][0]),
                time=float(f['time_sec'][0]),
                dt=float(f['dt_sec'][0]),
                walltime=float(f['walltime_sec'][0]),
                nnode=int(f['nnode'][0]),
                nelem=int(f['nelem'][0]),
                nseg=int(f['nseg'][0]),
            )
        except KeyError as e:
            raise KeyError('%s missing in %s' % (e, fname))


def frames_on_disk(modelname):
    '''(frame, file name) of each <modelname>.save.NNNNNN.vtkhdf file, by frame number.'''
    import glob, re
    pat = re.compile(re.escape(os.path.basename(modelname))
                     + r'\.save\.(\d+)\.vtkhdf$')
    found = []
    for fname in glob.glob(modelname + '.save.*'):
        m = pat.search(os.path.basename(fname))
        if m:
            found.append((int(m.group(1)), fname))
    return sorted(found)


def scan_frames(modelname):
    '''Read the per-frame .info metadata (frame, steps, time, dt, walltime,
    nnode, nelem, nseg) directly from <modelname>.save.NNNNNN.vtkhdf frame
    files, sorted by frame number.'''
    rows = []
    for frame, fname in frames_on_disk(modelname):
        d = _scan_frame(fname)
        d['frame'] = frame
        rows.append(d)
    return rows


def marker_filename(modelname, frame):
    '''The name of the marker file of a frame of a run with sim.has_separate_marker_file.'''
    return '{0}.marker.{1:0=6}.vtkhdf'.format(modelname, frame)


class _PerFrame:
    """One value of each frame of des.frames, read from the frame when first asked for:
    des.steps[i] is the step of frame des.frames[i]."""

    def __init__(self, des, key):
        self.des, self.key = des, key

    def __len__(self):
        return len(self.des.frames)

    def __getitem__(self, i):
        if isinstance(i, slice):
            return [self[j] for j in range(*i.indices(len(self)))]
        return self.des.meta(self.des.frames[i])[self.key]

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def __eq__(self, other):
        try:
            return list(self) == list(other)
        except TypeError:
            return NotImplemented

    def __array__(self, dtype=None, copy=None):
        return np.array(list(self), dtype=dtype)


class Dynearthsol:
    '''Read output file of 2D/3D DynEarthSol'''

    def __init__(self, modelname):
        self.suffix = 'save'
        self.modelname = modelname
        self.read_info()
        self.read_header(self.frames[0])
        return


    def read_info(self):
        # The frames are the rows of .info, in the run's order, also for a missing or stale file;
        # without .info, the frames on disk. meta() reads each frame's step, time and mesh sizes.
        info = self.modelname + '.info'
        self._info_rows = {}
        if os.path.isfile(info):
            with open(info) as f:
                rows = [line.split() for line in f if line.strip()]
            self.frames = [int(r[0]) for r in rows]
            # columns as Output::write_info() in output.cxx
            self._info_rows = {int(r[0]): dict(steps=int(r[1]), time=float(r[2]), dt=float(r[3]),
                                               walltime=float(r[4]), nnode=int(r[5]),
                                               nelem=int(r[6]), nseg=int(r[7])) for r in rows}
        else:
            print('Warning: cannot open info file {0}; the frames are the {1}.save.* frames '
                  'on disk.'.format(info, self.modelname), file=sys.stderr)
            self.frames = [frame for frame, _ in frames_on_disk(self.modelname)]
            if not self.frames:
                import glob
                if glob.glob(self.modelname + '.save.[0-9][0-9][0-9][0-9][0-9][0-9]'):
                    raise IOError('{0}.save.NNNNNN are des-binary frames, which '
                                  '2vtk-legacy.py converts'.format(self.modelname))
                raise IOError('neither {0}.save.* frame files nor {0}.info '
                              'found'.format(self.modelname))
        self._meta = {}
        self.steps = _PerFrame(self, 'steps')
        self.time = _PerFrame(self, 'time')
        self.nnode_list = _PerFrame(self, 'nnode')
        self.nelem_list = _PerFrame(self, 'nelem')


    def meta(self, frame):
        '''The step, time (s), dt (s), walltime (s), nnode, nelem and nseg of a frame, as the
        frame holds them. A frame written before the frames held them, or whose file is gone,
        takes them from its row in .info.'''
        if frame not in self._meta:
            try:
                self._meta[frame] = _scan_frame(self.get_fn(frame))
            except (KeyError, OSError):
                if frame not in self._info_rows:
                    raise
                self._meta[frame] = self._info_rows[frame]
        return self._meta[frame]


    def get_fn(self, frame):
        return '{0}.{1}.{2:0=6}.vtkhdf'.format(self.modelname, self.suffix, frame)

    def marker_file(self, frame):
        '''This frame's marker file (sim.has_separate_marker_file), as a restart takes it: the
        frame holds no markers, and the file holds its frame id. None otherwise.'''
        import h5py
        fn = marker_filename(self.modelname, frame)
        if not os.path.exists(fn):
            return None
        with h5py.File(self.get_fn(frame), 'r') as f, h5py.File(fn, 'r') as m:
            if ('markerset.nmarkers' in f or 'frame id' not in f or 'frame id' not in m
                    or m['frame id'][0] != f['frame id'][0]):
                return None
        return fn

    def get_marker_fn(self, frame):
        "The file with this frame's markers: its marker file, else the frame itself."
        return self.marker_file(frame) or self.get_fn(frame)

    def read_header(self, frame):
        self._header_frame = frame
        fn = self.get_fn(frame)
        if not os.path.isfile(fn) and os.path.isfile(fn[:-len('.vtkhdf')]):
            raise IOError('{0} is a des-binary frame, which 2vtk-legacy.py '
                          'converts'.format(fn[:-len('.vtkhdf')]))
        import h5py
        with h5py.File(fn, 'r') as f:
            self.ndims = f.attrs['ndims']
            self.revision = f.attrs['revision']

            if self.ndims == 2:
                self.nstr = 3
                self.component_names = ('XX', 'ZZ', 'XZ')
            else:
                self.nstr = 6
                self.component_names = ('XX', 'YY', 'ZZ', 'XY', 'XZ', 'YZ')
        return


    def read_field(self, frame, name):
        if frame != self._header_frame: self.read_header(frame)
        import h5py
        with h5py.File(self.get_fn(frame), 'r') as f:
            field = f[record_name(f, name)][:]
        return field
    
    def load_calculation(self, frame, name):
        def second_invariant(t):
            '''The second invariant of the deviatoric part of a symmetric tensor t,
            where t[:,0:ndims] are the diagonal components;
            and t[:,ndims:] are the off-diagonal components.'''
            nstr = t.shape[1]

            # sqrt(0.5 * s_ij s_ij), with s the deviatoric part of t
            if nstr == 3:  # 2D
                return np.sqrt(0.25 * (t[:,0] - t[:,1])**2 + t[:,2]**2)
            else:  # 3D
                a = (t[:,0] + t[:,1] + t[:,2]) / 3
                return np.sqrt( 0.5 * ((t[:,0] - a)**2 + (t[:,1] - a)**2 + (t[:,2] - a)**2) +
                                t[:,3]**2 + t[:,4]**2 + t[:,5]**2)

        if name == 'heat flux':
            conductivity = 3.3
            coord = self.read_field(frame, 'coordinate')
            temperature = self.read_field(frame, 'temperature')
            connectivity = self.read_field(frame, 'connectivity')
            
            p = np.transpose(coord[connectivity], (1,2,0))
            t = np.transpose(temperature[connectivity], (1,0))

            v_arr = np.zeros((self.ndims,self.ndims+1,connectivity.shape[0]))                
            v_arr[:,:-1] = p[:-1] - p[-1]
            v_arr[:,-1] = t[:-1] - t[-1]

            nv = np.cross(v_arr[0].T,v_arr[1].T)
            v_slope = np.cross(nv, np.cross(nv, [0,0,1])).T
            
            norm = np.linalg.norm(v_slope[:-1], axis=0)
            
            flux_val = -1.e3 * conductivity * v_slope[-1] / norm

            flux = v_slope[:-1] * flux_val / norm
            return flux, flux_val
        
        elif name == 'strain II':
            strain = self.read_field(frame, 'strain')
            sII = second_invariant(strain)
            return sII
        elif name == 'ecoordinate':
            coord = self.read_field(frame, 'coordinate')
            connectivity = self.read_field(frame, 'connectivity')
            ecoord = coord[connectivity]
            return ecoord
        else:
            raise NameError('uknown field name: ' + name)
        


    def marker_sets(self, frame=None):
        '''Names of the marker sets in this frame.'''
        if frame is None: frame = self._header_frame
        if frame != self._header_frame: self.read_header(frame)
        import h5py
        with h5py.File(self.get_marker_fn(frame), 'r') as f:
            return sorted(k[:-len('.nmarkers')] for k in f.keys()
                          if k.endswith('.nmarkers'))


    def read_markers(self, frame, markername):
        'Read and return marker data'
        if frame != self._header_frame: self.read_header(frame)
        import h5py
        with h5py.File(self.get_marker_fn(frame), 'r') as f:
            marker_data = {}
            for var in f.keys():
                if var.startswith(markername):
                    marker_data[var] = f[var][:]
            marker_data['size'] = marker_data[markername+'.elem'].shape[0]
        return marker_data




class DynearthsolCheckpoint(Dynearthsol):
    '''Read the checkpoint data of 2D/3D DynEarthSol. Every frame file holds it, except the frame
    written at a fatal error, in its /Checkpoint group with root names; that frame's
    /Checkpoint holds at most the marker ids. read_field() and read_markers() return it like any
    other frame data.'''

    def __init__(self, modelname, frame):
        self.suffix = 'save'
        self.modelname = modelname
        self.read_info()
        self.read_header(frame)
        if self.revision < 5:
            raise IOError('{0} has layout revision {1}: its checkpoint is in a separate file. '
                          'Convert the pair with utils/convert_checkpoint.py'.format(
                              self.get_fn(frame), self.revision))
        return


    def read_markers(self, frame, markername):
        'Read and return marker data; last_id and reserved_space as int.'
        marker_data = super().read_markers(frame, markername)
        for key in ('last_id', 'reserved_space'):
            marker_data[markername+'.'+key] = int(marker_data[markername+'.'+key][0])
        return marker_data
