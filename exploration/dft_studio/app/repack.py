"""Finishes the installation of the programs: packs GPAW's tables of the atoms one by one, as GPAW ships them.

    python repack.py FOLDER_OF_THE_PROGRAMS

In the app they lie unpacked, because all of them together pack a quarter better than one by one. On the disk the plain files would take
100 MB more."""

import concurrent.futures
import glob
import gzip
import os
import sys


def pack(path):
    with open(path, 'rb') as f:
        data = f.read()
    with gzip.GzipFile(path + '.gz.part', 'wb', compresslevel=6, mtime=0) as f:
        f.write(data)
    os.replace(path + '.gz.part', path + '.gz')
    os.remove(path)


def setups(programs):
    """The plain files."""
    found = glob.glob(os.path.join(programs, 'lib', 'python3*', 'site-packages', 'gpaw_data', 'setups', '*'))
    return [p for p in found if p.rsplit('.', 1)[-1] in ('basis', 'LDA', 'PBE', 'RPBE', 'revPBE', 'GLLBSC')]


if __name__ == '__main__':
    with concurrent.futures.ThreadPoolExecutor() as pool:  # zlib works outside of Python's lock
        list(pool.map(pack, setups(sys.argv[1])))
