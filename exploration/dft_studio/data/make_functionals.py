"""Build data/libxc.json: every functional in libxc (name, kind, rung, literature references), read from the library itself.
    python data/make_functionals.py /path/to/libxc.so
libxc: S. Lehtola et al., SoftwareX 7, 1 (2018), https://libxc.gitlab.io (MPL 2.0). Only metadata is stored here."""

import ctypes as C
import json
import os
import sys
from collections import Counter


class Ref(C.Structure):
    _fields_ = [('ref', C.c_char_p), ('doi', C.c_char_p), ('bibtex', C.c_char_p), ('key', C.c_char_p)]


L = C.CDLL(sys.argv[1])
s = C.c_char_p
i = C.c_int
v = C.c_void_p
L.xc_functional_get_name.restype = v
L.xc_functional_get_name.argtypes = [i]
L.xc_func_alloc.restype = v
L.xc_func_init.argtypes = [v, i, i]
L.xc_func_end.argtypes = [v]
L.xc_func_free.argtypes = [v]
L.xc_func_get_info.restype = v
L.xc_func_get_info.argtypes = [v]
for n, r in (('name', s), ('kind', i), ('family', i), ('flags', i)):
    f = getattr(L, f'xc_func_info_get_{n}')
    f.restype = r
    f.argtypes = [v]
L.xc_func_info_get_references.restype = C.POINTER(Ref)
L.xc_func_info_get_references.argtypes = [v, i]
N = L.xc_number_of_functionals()
ids = (i * N)()
L.xc_available_functional_numbers(ids)
FAM = {1: 'LDA', 2: 'GGA', 4: 'MGGA', 8: 'LCA', 16: 'OEP', 32: 'HYB_GGA', 64: 'HYB_MGGA', 128: 'HYB_LDA'}
KIND = {0: 'X', 1: 'C', 2: 'XC', 3: 'K'}
out = []
for n in ids:
    p = L.xc_functional_get_name(n)
    key = C.string_at(p).decode().upper()
    h = L.xc_func_alloc()
    if L.xc_func_init(h, n, 1):
        continue
    info = L.xc_func_get_info(h)
    fl = L.xc_func_info_get_flags(info)
    refs = []
    for j in range(5):
        r = L.xc_func_info_get_references(info, j)
        if not r:
            break
        refs.append([r.contents.ref.decode(), (r.contents.doi or b'').decode()])
    fam = FAM.get(L.xc_func_info_get_family(info), '?')
    if key.startswith('HYB_'):
        fam = 'HYB_' + key.split('_')[1]
    out.append(
        {
            'id': key,
            'n': n,
            'name': L.xc_func_info_get_name(info).decode(),
            'kind': KIND[L.xc_func_info_get_kind(info)],
            'family': fam,
            'energy': bool(fl & 1),
            'lapl': bool(fl & (1 << 15)),
            'flags': fl,
            'refs': refs,
        }
    )
    L.xc_func_end(h)
    L.xc_func_free(h)
out.sort(
    key=lambda d: (
        ['LDA', 'GGA', 'MGGA', 'HYB_LDA', 'HYB_GGA', 'HYB_MGGA'].index(d['family'])
        if d['family'] in FAM.values()
        else 9,
        d['kind'],
        d['id'],
    )
)
L.xc_version_string.restype = s
target = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libxc.json')
with open(target, 'w', encoding='utf-8') as f:
    json.dump(
        {'version': L.xc_version_string().decode(), 'functionals': out},
        f,
        separators=(',', ':'),
        ensure_ascii=False,
    )
print(
    len(out),
    Counter((d['family'], d['kind']) for d in out),
    os.path.getsize(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libxc.json')) // 1024,
    'kB',
)
print([d for d in out if d['id'] in ('GGA_X_PBE', 'MGGA_X_TB09')])
