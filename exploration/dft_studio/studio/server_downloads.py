"""What the page offers to save: tables, grids, structures, and whole runs. Each is (bytes or an open file, content type, file name or None)."""

import io
import os
import re
import tempfile
import zipfile

from . import (
    builders,
    charges,
    fermi_surface,
    own_calculations,
    result_sections,
    result_tables,
    run_pages,
    runner,
)
from . import structures as S
from .files import read_json

MAXVIEW = 3_000_000  # bytes of a run file shown in the page


def grids(q):
    """Density and orbital grids of a run, as written by the engine."""
    with open(os.path.join(runner.folder(q['id']), 'grids.json'), 'rb') as h:
        return h.read(), 'application/json', None


def tables(d):
    """{name: csv text} of a run, without those of its charges, which take longer and are made when they are asked for."""
    job = read_json(os.path.join(d, 'job.json'))
    r = read_json(os.path.join(d, 'results.json'), {})
    with run_pages.turn():
        return result_tables.tables(job, r, result_sections.sections(job, r, d)['extra'])


def csv(q):
    """One table of a run."""
    d, name = runner.folder(q['id']), q['table']
    text = charges.TABLES[name](d) if name in charges.TABLES else tables(d)[name]
    return text.encode(), 'text/csv; charset=utf-8', f'{q["id"]}-{name}.csv'


def all_tables(q):
    """Every table of a run, one file each, in a .zip."""
    d, out = runner.folder(q['id']), io.BytesIO()
    found = tables(d)
    if os.path.exists(os.path.join(d, 'density.npz')):
        found.update({name: f(d) for name, f in charges.TABLES.items()})
    if not found:
        raise ValueError('This run has no tables.')
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        for name, text in sorted(found.items()):
            z.writestr(f'{q["id"]}-tables/{name}.csv', text)
    return out.getvalue(), 'application/zip', f'{q["id"]}-tables.zip'


def cube(q):
    """One of the fields under Bonds and charges, or a volume of an own calculation (own1, own2 ...), for other programs that draw densities."""
    d, own_volume = runner.folder(q['id']), re.fullmatch(r'own(\d+)', q['field'])
    text = own_calculations.cube(d, own_volume[1]) if own_volume else charges.cube(d, q['field'])
    return text.encode(), 'text/plain; charset=utf-8', f'{q["id"]}-{q["field"]}.cube'


def bxsf(q):
    """The bands around the Fermi level for programs that draw Fermi surfaces."""
    d = runner.folder(q['id'])
    text = fermi_surface.bxsf(*(read_json(os.path.join(d, f)) for f in ('job.json', 'results.json')))
    return text.encode(), 'text/plain; charset=utf-8', f'{q["id"]}.bxsf'


def run_file(q):
    """One file of a run: its last `tail` bytes, or the whole file as a download."""
    d = os.path.realpath(runner.folder(q['id']))
    f = os.path.realpath(os.path.join(d, q['name']))
    if not f.startswith(d + os.sep) or not os.path.isfile(f):
        raise ValueError('no such file')
    tail = int(q.get('tail') or 0)
    if q.get('download'):
        return open(f, 'rb'), 'application/octet-stream', os.path.basename(f)
    with open(f, 'rb') as h:
        if tail:
            h.seek(max(0, os.path.getsize(f) - tail))
        return h.read(MAXVIEW), 'text/plain; charset=utf-8', None


def bundle(q):
    """All input files of a run with a shell script, to run it elsewhere."""
    f = tempfile.TemporaryFile()  # noqa: SIM115 (closed once it has been sent)
    runner.bundle(q['id'], f)
    f.seek(0)
    return f, 'application/zip', f'{q["id"]}.zip'


def crystal(q):
    """The crystal of a run as it is at its end, as a file for other programs."""
    text = S.write(S.from_dict(builders.last_structure(runner.folder(q['id']))), q['format'])
    ending = {'vasp': 'vasp', 'espresso': 'in'}.get(q['format'], q['format'])
    return text.encode(), 'text/plain; charset=utf-8', f'{q["id"]}.{ending}'


DOWNLOAD = {
    'grids': grids,
    'csv': csv,
    'tables': all_tables,
    'crystal': crystal,
    'bxsf': bxsf,
    'cube': cube,
    'file': run_file,
    'bundle': bundle,
}
