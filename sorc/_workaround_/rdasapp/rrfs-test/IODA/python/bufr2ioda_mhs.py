#!/usr/bin/env python3
"""
Convert MHS regular (1bmhs) and EARS (esmhs) BUFR dumps into one IODA file per
satellite, handling the feeds the way GSI read_bufrtovs.f90 does with
ta2tb = .false. (the RRFS GSI setting):

  * regular feed (NC021027): TMBR is antenna temperature, written unchanged
  * EARS feed    (NC021036): TMBRST is brightness temperature; it is converted
    back to antenna temperature with CRTM Remove_AntCorr, using the CRTM
    antenna-correction coefficients (GSI accoeff_sets(1)):
        TA = (A_earth + A_platform) * TB + A_space * TSPACE

Each location gets MetaData/feedIndicator (1 = regular, 2 = EARS, GSI's llll),
so JEDI thinning can prefer the regular feed like GSI does.

Either feed may be missing; with only EARS data the output has the same layout.

Usage:
  bufr2ioda_mhs.py [--mhs 1bmhsbufr] [--esmhs 1bmhsbufrears] \
      --yaml-1b bufr_1bmhs_mapping.yaml --yaml-es bufr_esmhs_mapping.yaml \
      --accoeff-dir <dir with mhs_<sat>.ACCoeff.nc> --output 'ioda_mhs_{splits/satId}.nc'
"""
import argparse
import os
import sys
import time

import numpy as np
import netCDF4 as nc
import bufr
from bufr.encoders.netcdf import Encoder as netcdfEncoder

TSPACE = 2.7253          # CRTM AntCorr_Application.f90 / CRTM_Parameters.f90
TB_MISSING_ABOVE = 1000.0  # GSI read_bufrtovs: values > r1000 are treated as missing
FEED_REGULAR = 1
FEED_EARS = 2
DROP_FIELDS = ['antennaCorrectionVersion']   # parsed from EARS only for checking


def log(comm, msg):
    if comm.rank() == 0:
        print(f'bufr2ioda_mhs: {msg}', flush=True)


class ACCoeff:
    """CRTM antenna-correction coefficients for one MHS satellite."""

    def __init__(self, ac_dir, sat_id):
        path = os.path.join(ac_dir, f'mhs_{sat_id}.ACCoeff.nc')
        if not os.path.isfile(path):
            raise FileNotFoundError(f'antenna correction file not found: {path}')
        with nc.Dataset(path) as ds:
            self.channels = np.asarray(ds.variables['Sensor_Channel'][:], dtype=int)
            a_earth = np.asarray(ds.variables['A_earth'][:], dtype=np.float64)       # (n_Channels, n_FOVs)
            a_platform = np.asarray(ds.variables['A_platform'][:], dtype=np.float64)
            a_space = np.asarray(ds.variables['A_space'][:], dtype=np.float64)
        self.path = path
        self.n_fovs = a_earth.shape[1]
        self.a_ep = a_earth + a_platform
        self.a_sp = a_space * TSPACE

    def remove_antcorr(self, tb, fov, chan):
        """Brightness temperature -> antenna temperature (CRTM Remove_AntCorr).

        tb   : (nlocs, nchans) masked array
        fov  : (nlocs,) field of view number, 1-based
        chan : (nchans,) sensor channel numbers of the tb columns
        Values that are masked, > 1000 K, or have an invalid FOV stay/become masked.
        """
        tb = np.ma.masked_array(tb, copy=True)
        fov = np.asarray(fov, dtype=int)
        bad_fov = (fov < 1) | (fov > self.n_fovs)
        ifov = np.clip(fov - 1, 0, self.n_fovs - 1)
        ta = np.ma.masked_all(tb.shape, dtype=np.float64)
        for j, ch in enumerate(chan):
            k = np.where(self.channels == ch)[0]
            if k.size != 1:
                raise ValueError(f'channel {ch} not in {self.path}')
            k = k[0]
            t = tb[:, j].astype(np.float64)
            t = np.ma.masked_where(np.ma.getmaskarray(t) | (t.filled(0.0) > TB_MISSING_ABOVE) | bad_fov, t)
            ta[:, j] = self.a_ep[k, ifov] * t + self.a_sp[k, ifov]
        return ta.astype(tb.dtype), int(bad_fov.sum())


def parse(comm, path, yaml_path, label):
    if not path:
        return None
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        log(comm, f'{label}: {path} missing or empty, skipped')
        return None
    log(comm, f'{label}: parsing {path} with {yaml_path}')
    return bufr.Parser(path, yaml_path).parse()


def convert_ears(comm, container, ac_dir):
    """Convert EARS TMBRST to antenna temperature for every satellite in the container."""
    for sub in container.all_sub_categories():
        n = container.size(sub)
        if n == 0:
            continue
        sat = sub[0]
        tb = container.get('brightnessTemperature', sub)
        fov = container.get('fieldOfViewNumber', sub)
        chans = np.ma.getdata(container.get('sensorChannelNumber', sub))
        chan = chans[0, :]
        if not np.all(chans == chan):
            raise ValueError(f'EARS {sat}: channel order differs between locations')
        sacv = np.unique(np.ma.getdata(container.get('antennaCorrectionVersion', sub)))
        ac = ACCoeff(ac_dir, sat)
        ta, nbad = ac.remove_antcorr(tb, fov, chan)
        container.replace('brightnessTemperature', ta, sub)
        dif = (ta - tb).compressed()
        log(comm, f'EARS {sat}: {n} locs, SACV={sacv.tolist()}, bad FOV={nbad}, '
                  f'TA-TB min/mean/max = {dif.min():.3f}/{dif.mean():.3f}/{dif.max():.3f} K '
                  f'({os.path.basename(ac.path)})')


def merge(comm, feeds):
    """Concatenate the feeds per satellite into a new DataContainer and add feedIndicator.

    feeds: list of (feed_value, container). The first non-None container supplies
    the category map and the dimension paths (so the regular feed should be first).
    Written explicitly instead of DataContainer.append, which fails when a
    satellite has data in one feed but not in the other.
    """
    feeds = [(v, c) for v, c in feeds if c is not None]
    ref = feeds[0][1]
    out = bufr.DataContainer(ref.get_category_map())
    fields = [f for f in ref.list() if f not in DROP_FIELDS]
    ref_sub = ref.all_sub_categories()[0]
    # The encoder yaml (regular feed) defines the Channel dimension on */BRITCSTC;
    # when only EARS data exist, map its */ATNCHV channel path onto that.
    paths = {f: [p.replace('ATNCHV', 'BRITCSTC') for p in ref.get_paths(f, ref_sub)] for f in fields}

    for sub in ref.all_sub_categories():
        parts = {f: [] for f in fields}
        feed_ind = []
        counts = []
        for val, c in feeds:
            n = c.size(sub) if sub in c.all_sub_categories() else 0
            counts.append(n)
            if n == 0:
                continue
            for f in fields:
                a = c.get(f, sub)
                parts[f].append(np.ma.masked_array(a, dtype=ref.get(f, ref_sub).dtype))
            feed_ind.append(np.full(n, val, dtype=np.int32))
        if sum(counts) == 0:
            # The encoder needs every category to carry every field, even when empty.
            for f in fields:
                out.add(f, ref.get(f, sub), paths[f], sub)
            out.add('feedIndicator', np.zeros(0, dtype=np.int32), ['*'], sub)
            continue
        for f in fields:
            dtype = ref.get(f, ref_sub).dtype
            fill = ref.get(f, ref_sub).fill_value
            arr = np.ma.concatenate(parts[f]).astype(dtype)
            arr.set_fill_value(fill)
            out.add(f, arr, paths[f], sub)
        out.add('feedIndicator', np.concatenate(feed_ind), ['*'], sub)
        log(comm, f'{sub[0]}: ' + ', '.join(f'{"regular" if v == FEED_REGULAR else "EARS"}={n}'
                                            for (v, _), n in zip(feeds, counts))
                  + f', total={sum(counts)}')
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--mhs', default=None, help='regular feed BUFR (1bmhs), optional')
    parser.add_argument('--esmhs', default=None, help='EARS feed BUFR (esmhs), optional')
    parser.add_argument('--yaml-1b', required=True, help='mapping yaml for the regular feed (also the encoder)')
    parser.add_argument('--yaml-es', required=True, help='mapping yaml for the EARS feed')
    parser.add_argument('--accoeff-dir', required=True, help='directory with mhs_<sat>.ACCoeff.nc')
    parser.add_argument('--output', required=True, help="output path, e.g. 'ioda_mhs_{splits/satId}.nc'")
    args = parser.parse_args()

    start = time.time()
    bufr.mpi.App(sys.argv)
    comm = bufr.mpi.Comm('world')

    reg = parse(comm, args.mhs, args.yaml_1b, 'regular')
    ears = parse(comm, args.esmhs, args.yaml_es, 'EARS')
    if reg is None and ears is None:
        log(comm, 'no MHS input, nothing written')
        return
    if ears is not None:
        convert_ears(comm, ears, args.accoeff_dir)

    container = merge(comm, [(FEED_REGULAR, reg), (FEED_EARS, ears)])

    if comm.rank() == 0:
        description = bufr.encoders.Description(args.yaml_1b)
        netcdfEncoder(description).encode(container, args.output)
    log(comm, f'done in {time.time() - start:.1f} s')


if __name__ == '__main__':
    main()
