"""The list of all runs."""

import os
import time

from . import config, headlines, runner, summaries, track
from .files import read_json


def listing(examples=False, seconds=None, group=None):
    """Short record of every job, newest first; with `examples`, of the finished runs that come with Studio.

    seconds: how long to wait for headlines and pictures. Runs without them are marked `pending`; they are worked out in the background.
    group: only the runs of this sheet."""

    until = None if seconds is None else time.monotonic() + seconds
    base = config.EXAMPLES if examples else config.JOBS
    out = []
    if not os.path.isdir(base):
        return out
    for i in os.listdir(base):
        d = os.path.join(base, i)
        j = read_json(os.path.join(d, 'job.json'))
        if not j or group and j.get('group') != group:
            continue
        s = runner.state(d)
        o = {
            k: j.get(k)
            for k in (
                'id',
                'name',
                'goal',
                'engine',
                'formula',
                'created',
                'group',
                'group_name',
                'step_label',
                'after',
                'material_id',
                'star',
                'note',
            )
        }
        o.update(
            status=s['status'],
            error=(s.get('error') or {}).get('title')
            or ('The results could not be read' if s.get('collect_error') else None),
            started=s.get('started'),
            finished=s.get('finished'),
            functional=j['params']['functional'],
            xc=j['params'].get('xc'),
            cores=j.get('cores'),
            momenta=bool((j['params'].get('options') or {}).get('momenta')),
        )
        if j.get('imported'):
            o['imported'] = {'program': j['imported'].get('program')}
        if s['status'] == 'running':
            q = track.progress(d, j, s)
            o.update(
                fraction=q['fraction'],
                eta_s=q['eta_s'],
                label=q['label'],
                elapsed_s=q['elapsed_s'],
                warnings=len(q['warnings']),
            )
        elif s['status'] in ('done', 'failed'):
            o.update(headlines.summary(d, j, until))
        out.append(o)
    summaries.save()
    return sorted(out, key=lambda x: -(x['created'] or 0))
