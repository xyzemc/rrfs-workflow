#!/usr/bin/env python3
"""
Convert the regular, EARS and/or direct-broadcast (DB) BUFR dumps of one
radiance sensor into one IODA file per satellite, the way GSI reads them
(read_cris.f90 / read_iasi.f90 ears_db_loop): all feeds go into the same obs
space and GSI thinning prefers the regular feed, then EARS, then DB.

Each location gets MetaData/feedIndicator = GSI's llll
(1 = regular, 2 = EARS, 3 = DB), so JEDI thinning can prefer the regular feed.
The values are written unchanged; use this only for feeds that need no
conversion (e.g. CrIS, IASI radiances). MHS EARS needs bufr2ioda_mhs.py.

All feeds are parsed with --yaml unless a feed-specific yaml is given; the
encoder section of --yaml is used for the output and must contain
MetaData/feedIndicator (source: variables/feedIndicator).
Any feed may be missing or empty; at least one is needed for output.

--channels FILE (optional) fixes the output channel list, for feeds that carry
different channel subsets (IASI: regular 616, EARS/DB 500). Every field on the
sensorChannelNumber dimension is put on that list: channels a feed lacks are
written as missing, channels not in the list are dropped (GSI read_iasi keeps
only satinfo channels and sets the ones missing in the BUFR to tbmin).

Usage:
  bufr2ioda_multifeed.py --yaml bufr2netcdf_cris-fsr.yaml \
      [--regular crisfsbufr] [--ears FILE] [--db crisfsbufr_db] \
      [--yaml-ears Y] [--yaml-db Y] [--channels FILE] --output 'ioda_crisf4_{splits/satId}.nc'
"""
import argparse
import os
import sys
import time

import numpy as np
import bufr
from bufr.encoders.netcdf import Encoder as netcdfEncoder

FEEDS = [('regular', 1), ('EARS', 2), ('DB', 3)]   # GSI llll
CHANNEL_FIELD = 'sensorChannelNumber'


def log(comm, msg):
    if comm.rank() == 0:
        print(f'bufr2ioda_multifeed: {msg}', flush=True)


def parse(comm, path, yaml_path, label):
    if not path:
        return None
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        log(comm, f'{label}: {path} missing or empty, skipped')
        return None
    log(comm, f'{label}: parsing {path} with {yaml_path}')
    return bufr.Parser(path, yaml_path).parse()


def c_order(a):
    """Row-major copy of a masked array: DataContainer.add reads the raw buffer in C order,
    and numpy may return Fortran-ordered results (e.g. astype of a broadcast array)."""
    a = np.ma.asarray(a)
    data = np.ascontiguousarray(np.ma.getdata(a))
    mask = np.ma.getmask(a)
    out = np.ma.masked_array(data, mask=np.ascontiguousarray(mask) if mask is not np.ma.nomask else np.ma.nomask)
    out.set_fill_value(a.fill_value)
    return out


def read_channels(path):
    """Channel numbers from a text file: whitespace separated, '#' starts a comment."""
    chans = []
    with open(path) as f:
        for line in f:
            chans += [int(x) for x in line.split('#')[0].split()]
    if not chans or len(set(chans)) != len(chans):
        raise ValueError(f'{path}: empty channel list or duplicate channels')
    return np.array(chans, dtype=np.int64)


def put_on_channels(comm, label, sub, arrays, chan_fields, target):
    """Put the channel-dimension fields of one feed/satellite on the target channel list."""
    ch = np.ma.getdata(arrays[CHANNEL_FIELD])
    src = ch[0]
    if not np.all(ch == src):
        raise ValueError(f'{label} {sub[0]}: channel list differs between locations')
    if np.array_equal(src, target):
        return arrays
    pos = {int(c): j for j, c in enumerate(src)}
    it = [i for i, c in enumerate(target) if int(c) in pos]
    js = [pos[int(target[i])] for i in it]
    n = ch.shape[0]
    out = dict(arrays)
    for f in chan_fields:
        a = arrays[f]
        if f == CHANNEL_FIELD:
            new = np.ma.masked_array(np.tile(target.astype(a.dtype), (n, 1)))
        else:
            new = np.ma.masked_all((n, target.size), dtype=a.dtype)
            new[:, it] = a[:, js]
        out[f] = new
    log(comm, f'{label} {sub[0]}: {src.size} channels -> {len(it)} kept, '
              f'{src.size - len(it)} not in list dropped, {target.size - len(it)} missing')
    return out


def merge(comm, feeds, channels=None):
    """Concatenate the feeds per satellite into a new DataContainer and add feedIndicator.

    feeds: list of (label, feed_value, container), regular first. The first
    container supplies the category map, field list and dimension paths.
    Written explicitly instead of DataContainer.append, which fails when a
    satellite has data in one feed but not in another.
    """
    ref = feeds[0][2]
    out = bufr.DataContainer(ref.get_category_map())
    fields = ref.list()
    ref_sub = ref.all_sub_categories()[0]
    paths = {f: ref.get_paths(f, ref_sub) for f in fields}
    chan_fields = []
    if channels is not None:
        if CHANNEL_FIELD not in fields:
            raise ValueError(f'--channels needs the {CHANNEL_FIELD} field in the mapping yaml')
        chan_fields = [f for f in fields if paths[f] == paths[CHANNEL_FIELD]]

    for sub in ref.all_sub_categories():
        parts = {f: [] for f in fields}
        feed_ind = []
        counts = []
        for label, val, c in feeds:
            n = c.size(sub) if sub in c.all_sub_categories() else 0
            counts.append(n)
            if n == 0:
                continue
            arrays = {f: np.ma.masked_array(c.get(f, sub), dtype=ref.get(f, ref_sub).dtype) for f in fields}
            if channels is not None:
                arrays = put_on_channels(comm, label, sub, arrays, chan_fields, channels)
            for f in fields:
                parts[f].append(arrays[f])
            feed_ind.append(np.full(n, val, dtype=np.int32))
        if sum(counts) == 0:
            # The encoder needs every category to carry every field, even when empty.
            for f in fields:
                a = ref.get(f, sub)
                if f in chan_fields:
                    a = np.ma.masked_all((0, channels.size), dtype=a.dtype)
                out.add(f, c_order(a), paths[f], sub)
            out.add('feedIndicator', np.zeros(0, dtype=np.int32), ['*'], sub)
            continue
        for f in fields:
            ref_arr = ref.get(f, ref_sub)
            arr = np.ma.concatenate(parts[f]).astype(ref_arr.dtype)
            arr.set_fill_value(ref_arr.fill_value)
            out.add(f, c_order(arr), paths[f], sub)
        out.add('feedIndicator', np.concatenate(feed_ind), ['*'], sub)
        log(comm, f'{sub[0]}: ' + ', '.join(f'{label}={n}' for (label, _, _), n in zip(feeds, counts))
                  + f', total={sum(counts)}')
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--yaml', required=True, help='mapping yaml (bufr + encoder sections)')
    parser.add_argument('--regular', default=None, help='regular feed BUFR, optional')
    parser.add_argument('--ears', default=None, help='EARS feed BUFR, optional')
    parser.add_argument('--db', default=None, help='direct broadcast feed BUFR, optional')
    parser.add_argument('--yaml-ears', default=None, help='mapping yaml for EARS (default --yaml)')
    parser.add_argument('--yaml-db', default=None, help='mapping yaml for DB (default --yaml)')
    parser.add_argument('--channels', default=None,
                        help='text file with the output channel list (feeds with different channel subsets)')
    parser.add_argument('--output', required=True, help="output path, e.g. 'ioda_crisf4_{splits/satId}.nc'")
    args = parser.parse_args()

    start = time.time()
    bufr.mpi.App(sys.argv)
    comm = bufr.mpi.Comm('world')

    inputs = {'regular': (args.regular, args.yaml),
              'EARS': (args.ears, args.yaml_ears or args.yaml),
              'DB': (args.db, args.yaml_db or args.yaml)}
    feeds = []
    for label, val in FEEDS:
        path, yml = inputs[label]
        c = parse(comm, path, yml, label)
        if c is not None:
            feeds.append((label, val, c))
    if not feeds:
        log(comm, 'no input, nothing written')
        return

    channels = read_channels(args.channels) if args.channels else None
    if channels is not None:
        log(comm, f'output channels: {channels.size} from {args.channels}')
    container = merge(comm, feeds, channels)

    if comm.rank() == 0:
        description = bufr.encoders.Description(args.yaml)
        netcdfEncoder(description).encode(container, args.output)
    log(comm, f'done in {time.time() - start:.1f} s')


if __name__ == '__main__':
    main()
