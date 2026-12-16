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

Usage:
  bufr2ioda_multifeed.py --yaml bufr2netcdf_cris-fsr.yaml \
      [--regular crisfsbufr] [--ears FILE] [--db crisfsbufr_db] \
      [--yaml-ears Y] [--yaml-db Y] --output 'ioda_crisf4_{splits/satId}.nc'
"""
import argparse
import os
import sys
import time

import numpy as np
import bufr
from bufr.encoders.netcdf import Encoder as netcdfEncoder

FEEDS = [('regular', 1), ('EARS', 2), ('DB', 3)]   # GSI llll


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


def merge(comm, feeds):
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

    for sub in ref.all_sub_categories():
        parts = {f: [] for f in fields}
        feed_ind = []
        counts = []
        for label, val, c in feeds:
            n = c.size(sub) if sub in c.all_sub_categories() else 0
            counts.append(n)
            if n == 0:
                continue
            for f in fields:
                parts[f].append(np.ma.masked_array(c.get(f, sub), dtype=ref.get(f, ref_sub).dtype))
            feed_ind.append(np.full(n, val, dtype=np.int32))
        if sum(counts) == 0:
            # The encoder needs every category to carry every field, even when empty.
            for f in fields:
                out.add(f, ref.get(f, sub), paths[f], sub)
            out.add('feedIndicator', np.zeros(0, dtype=np.int32), ['*'], sub)
            continue
        for f in fields:
            ref_arr = ref.get(f, ref_sub)
            arr = np.ma.concatenate(parts[f]).astype(ref_arr.dtype)
            arr.set_fill_value(ref_arr.fill_value)
            out.add(f, arr, paths[f], sub)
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

    container = merge(comm, feeds)

    if comm.rank() == 0:
        description = bufr.encoders.Description(args.yaml)
        netcdfEncoder(description).encode(container, args.output)
    log(comm, f'done in {time.time() - start:.1f} s')


if __name__ == '__main__':
    main()
