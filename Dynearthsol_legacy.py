#!/usr/bin/env python
# The reader of des-binary and .vtkhdf frames that 2vtk-legacy.py uses. Keep this file as it
# is: new features go to Dynearthsol.py. Only how it lists the frames and reads their step,
# time and mesh sizes mirrors Dynearthsol.py, so that both readers agree.

from __future__ import print_function, unicode_literals
import sys, os
import numpy as np

# must match constants.hpp
YEAR2SEC = 365.2422 * 86400

# must match binaryio.cxx
HEADERLEN = 4096


def _scan_frame_hdf5(fname):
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


def _scan_frame_binary(fname):
    import struct
    with open(fname, 'rb') as f:
        header = f.read(HEADERLEN).splitlines()
        if not header[0].startswith(b'# DynEarthSol'):
            raise KeyError(fname + ' is not a DynEarthSol binary frame')
        pos = {}
        for line in header[1:]:
            if not line or line[0] in (0, b'\x00'[0]):
                break
            name, p = line.split(b'\t')
            pos[name.decode('ascii')] = int(p)

        def get(name, fmt, default=None):
            if name not in pos:
                return default
            f.seek(pos[name])
            return struct.unpack(fmt, f.read(struct.calcsize(fmt)))[0]

        if 'steps' not in pos or 'time_sec' not in pos:
            raise KeyError('steps/time_sec scalars missing in ' + fname +
                           ' (frame predates the .info metadata in binary '
                           'output; a .info file is required)')
        return dict(
            steps=get('steps', '<i'),
            time=get('time_sec', '<d'),
            dt=get('dt_sec', '<d'),
            walltime=get('walltime_sec', '<d', 0.0),
            nnode=get('nnode', '<i'),
            nelem=get('nelem', '<i'),
            nseg=get('nseg', '<i'),
        )


def frames_on_disk(modelname):
    '''(frame, file name, is .vtkhdf) of each <modelname>.save.NNNNNN[.vtkhdf] file, by frame
    number.'''
    import glob, re
    pat = re.compile(re.escape(os.path.basename(modelname))
                     + r'\.save\.(\d+)(\.vtkhdf)?$')
    found = []
    for fname in glob.glob(modelname + '.save.*'):
        m = pat.search(os.path.basename(fname))
        if m:
            found.append((int(m.group(1)), fname, bool(m.group(2))))
    return sorted(found)


def scan_frames(modelname):
    '''Read the per-frame .info metadata (frame, steps, time, dt, walltime,
    nnode, nelem, nseg) directly from <modelname>.save.NNNNNN[.vtkhdf] frame
    files, sorted by frame number. dt/nseg are None for frames written
    before they were added to the frame metadata.'''
    rows = []
    for frame, fname, is_hdf5 in frames_on_disk(modelname):
        d = _scan_frame_hdf5(fname) if is_hdf5 else _scan_frame_binary(fname)
        d['frame'] = frame
        rows.append(d)
    return rows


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


class Dynearthsol:
    '''Read output file of 2D/3D DynEarthSol'''

    def __init__(self, modelname):
        self.suffix = 'save'
        self.modelname = modelname
        self.format = ''
        self.read_info()
        self.read_header(self.frames[0])
        return


    def read_info(self):
        # The frames are the rows of .info: the frames the run wrote, in order, also when a file
        # is gone or a stale one of an earlier run is still there. Without .info, the frames on
        # disk. Each frame's step, time and mesh sizes are read from the frame (meta()).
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
            self.frames = [frame for frame, _, _ in frames_on_disk(self.modelname)]
            if not self.frames:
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
            self.get_fn(frame)  # sets self.format
            # The save frame: a checkpoint file holds none of these values.
            fn = '{0}.save.{1:0=6}'.format(self.modelname, frame) + \
                ('.vtkhdf' if self.format == 'hdf5' else '')
            try:
                self._meta[frame] = (_scan_frame_hdf5(fn) if self.format == 'hdf5'
                                     else _scan_frame_binary(fn))
            except (KeyError, OSError):
                if frame not in self._info_rows:
                    raise
                self._meta[frame] = self._info_rows[frame]
        return self._meta[frame]


    def get_fn(self, frame):
        filename = '{0}.{1}.{2:0=6}'.format(self.modelname, self.suffix, frame)
        if self.format == '':
            # Take the format from a file that exists: a checkpoint is written
            # only every sim.checkpoint_frame_interval frames.
            if os.path.isfile(filename):
                self.format = 'binary'
            elif os.path.isfile(filename + '.vtkhdf'):
                filename += '.vtkhdf'
                self.format = 'hdf5'
            else:
                raise IOError('frame {0} has no {1} file: neither {2} nor '
                              '{2}.vtkhdf exists'.format(frame, self.suffix,
                                                         filename))
            return filename
        elif self.format == 'binary':
            return filename
        elif self.format == 'hdf5':
            return filename + '.vtkhdf'

    def read_header(self, frame):
        self._header_frame = frame
        headerlen = 4096
        fname = self.get_fn(frame)
        self.field_pos = {}

        if self.format == 'hdf5':
            import h5py
            with h5py.File(fname, 'r') as f:
                self.ndims = f.attrs['ndims']
                self.revision = f.attrs['revision']
                
                if self.ndims == 2:
                    self.nstr = 3
                    self.component_names = ('XX', 'ZZ', 'XZ')
                else:
                    self.nstr = 6
                    self.component_names = ('XX', 'YY', 'ZZ', 'XY', 'XZ', 'YZ')
        else:
            with open(fname, 'rb') as f:
                header = f.read(headerlen).splitlines()
                #print(header)

            # parsing 1st line
            first = header[0].split(b' ')
            if (first[0] != b'#' or
                first[1] != b'DynEarthSol' or
                first[2].split(b'=')[0] != b'ndims' or
                first[3].split(b'=')[0] != b'revision'):
                print('Error:', fname, 'is not a valid DynEarthSol output file!')
                sys.exit(1)

            self.ndims = int(first[2].split(b'=')[1])
            self.revision = int(first[3].split(b'=')[1])
            if self.ndims == 2:
                self.nstr = 3
                self.component_names = ('XX', 'ZZ', 'XZ')
            else:
                self.nstr = 6
                self.component_names = ('XX', 'YY', 'ZZ', 'XY', 'XZ', 'YZ')

            # parsing other lines
            for line in header[1:]:
                # test for null in python3 bytes and python2 str
                if line[0] in (0, '\x00'): break  # end of record
                name, pos = line.split(b'\t')
                self.field_pos[name.decode('ascii')] = int(pos)

            #print(self.field_pos)
        return


    def _get_dtype_count_shape(self, frame, name):
        i = self.frames.index(frame)
        nnode = self.nnode_list[i]
        nelem = self.nelem_list[i]

        dtype = np.float64 if name not in ('connectivity', 'bcflag') else np.int32

        if name in set(['strain', 'strain-rate', 'stress', 'stress averaged']):
            count = self.nstr * nelem
            shape = (nelem, self.nstr)
        elif name in set(['density', 'material', 'mesh quality',
                          'plastic strain', 'plastic strain-rate',
                          'viscosity', 'edvoldt', 'volume', 'radiogenic source',
                          'dynamic friction coefficient', 'friction state variable']):
            count = nelem
            shape = (nelem, )
        elif name in set(['connectivity']):
            count = (self.ndims + 1) * nelem
            shape = (nelem, self.ndims+1)
        elif name in set(['coordinate', 'velocity', 'velocity averaged', 'force', 'PT residual force', 'coord0', 'displacement']):
            count = self.ndims * nnode
            shape = (nnode, self.ndims)
        elif name in set(['bcflag', 'temperature', 'pore pressure', 'mass', 'tmass', 'volume_n']):
            count = nnode
            shape = (nnode, )
        else:
            raise NameError('uknown field name: ' + name)
        return dtype, count, shape


    def read_field(self, frame, name):
        if frame != self._header_frame: self.read_header(frame)
        fname = self.get_fn(frame)

        if self.format == 'hdf5':
            import h5py
            with h5py.File(fname, 'r') as f:
                field = f[name][:]
        else:
            dtype, count, shape = self._get_dtype_count_shape(frame, name)

            pos = self.field_pos[name]
            with open(fname,'r') as f:
                f.seek(pos)
                field = np.fromfile(f, dtype=dtype, count=count).reshape(shape)
        return field
    
    def load_calculation(self, frame, name):
        def second_invariant(t):
            '''The second invariant of the deviatoric part of a symmetric tensor t,
            where t[:,0:ndims] are the diagonal components;
            and t[:,ndims:] are the off-diagonal components.'''
            nstr = t.shape[1]

            # second invariant: sqrt(0.5 * t_ij**2)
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
        


    def overwrite_field(self, frame, name, data):
        if frame != self._header_frame: self.read_header(frame)
        if frame != self._header_frame: read_header(frame)
        if name.startswith(('markerset.', 'hydrous-markerset.')):
            dtype = data.dtype
            count = len(data)
            shape = (count,)
        else:
            dtype, count, shape = self._get_dtype_count_shape(frame, name)
        if data.shape != shape:
            raise Error('Shape of {0} field is changed! Expecting {1}, got {2}.'.format(name, shape, data.shape))

        pos = self.field_pos[name]
        fname = self.get_fn(frame)
        with open(fname, 'r+') as f:
            f.seek(pos)
            f.write(data.tostring())
        return


    def marker_sets(self, frame=None):
        '''Names of the marker sets in this frame; "hydrous-markerset" is there
        only with control.has_hydration_processes.'''
        if frame is None: frame = self._header_frame
        if frame != self._header_frame: self.read_header(frame)
        if self.format == 'binary':
            return sorted(n[:-len(' size')] for n in self.field_pos
                          if n.endswith(' size'))
        import h5py
        with h5py.File(self.get_fn(frame), 'r') as f:
            return sorted(k[:-len('.nmarkers')] for k in f.keys()
                          if k.endswith('.nmarkers'))


    def read_markers(self, frame, markername):
        'Read and return marker data'
        if frame != self._header_frame: self.read_header(frame)
        fname = self.get_fn(frame)
        if self.format == 'hdf5':
            import h5py
            with h5py.File(fname, 'r') as f:
                marker_data = {}
                for var in f.keys():
                    if var.startswith(markername):
                        marker_data[var] = f[var][:]
                marker_data['size'] = marker_data[markername+'.elem'].shape[0]
        else:
            with open(fname) as f:

                pos = self.field_pos[markername+' size']
                f.seek(pos)
                nmarkers = np.fromfile(f, dtype=np.int32, count=1)[0]

                marker_data = {'size': nmarkers}

                # floating point
                for name in (markername+'.coord',):
                    pos = self.field_pos[name]
                    f.seek(pos)
                    tmp = np.fromfile(f, dtype=np.float64, count=nmarkers*self.ndims)
                    marker_data[name] = tmp.reshape(-1, self.ndims)
                    #print(marker_data[name].shape, marker_data[name])

                try:
                    for name in (markername+'.eta',):
                        pos = self.field_pos[name]
                        f.seek(pos)
                        tmp = np.fromfile(f, dtype=np.float64, count=nmarkers*(self.ndims+1))
                        marker_data[name] = tmp.reshape(-1, (self.ndims+1))
                except:
                    pass

                # int
                for name in (markername+'.elem', markername+'.mattype', markername+'.id'):
                    pos = self.field_pos[name]
                    f.seek(pos)
                    marker_data[name] = np.fromfile(f, dtype=np.int32, count=nmarkers)
                    #print(marker_data[name].shape, marker_data[name])

                # float
                for name in (markername+'.time',markername+'.z',markername+'.distance',markername+'.slope'):
                    try:
                        pos = self.field_pos[name]
                        f.seek(pos)
                        marker_data[name] = np.fromfile(f, dtype=np.float64, count=nmarkers)
                    except:
                        pass

        return marker_data




class DynearthsolCheckpoint(Dynearthsol):
    '''Read chkpt file of 2D/3D DynEarthSol'''

    def __init__(self, modelname, frame):
        self.suffix = 'chkpt'
        self.modelname = modelname
        self.format = ''
        self.read_info()
        self.read_header(frame)
        return


    def _get_dtype_count_shape(self, frame, name):
        i = self.frames.index(frame)
        nnode = self.nnode_list[i]
        nelem = self.nelem_list[i]

        dtype = np.float64 if name != 'connectivity' else np.int32

        if name in set(['volume_old', 'plstrain_remesh']):
            count = nelem
            shape = (nelem, )
        elif name in set(['init_elem_size_n', 'refined_elem_size_n',
                          'surface dh']):   # MMG builds only
            count = nnode
            shape = (nnode, )
        else:
            raise NameError('uknown field name: ' + name)
        return dtype, count, shape


    def read_markers(self, frame, markername):
        '''Read and return the marker data a checkpoint holds: last_id, reserved_space and
        genesis. Positions, element, mattype and time are in the save frame
        (Dynearthsol.read_markers).'''
        if frame != self._header_frame: self.read_header(frame)
        fname = self.get_fn(frame)
        if self.format == 'hdf5':
            import h5py
            with h5py.File(fname, 'r') as f:
                last_id = f[markername+'.last_id'][0]
                reserved_space = f[markername+'.reserved_space'][0]
                genesis = f[markername+'.genesis'][:]
        else:
            with open(fname, 'rb') as f:
                # "<markername> size" = (nmarkers, last_id, reserved_space)
                f.seek(self.field_pos[markername+' size'])
                nmarkers, last_id, reserved_space = np.fromfile(f, dtype=np.int32, count=3)
                f.seek(self.field_pos[markername+'.genesis'])
                genesis = np.fromfile(f, dtype=np.int32, count=nmarkers)
        return {'size': len(genesis), markername+'.last_id': int(last_id),
                markername+'.reserved_space': int(reserved_space), markername+'.genesis': genesis}
