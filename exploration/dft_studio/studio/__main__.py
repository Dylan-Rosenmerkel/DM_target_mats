"""python -m studio            starts the interface
python -m studio open ...   turns results computed elsewhere into runs (see importer.py)
"""

import argparse
import sys


def open_results(argv):
    from . import importer, workflow

    a = argparse.ArgumentParser(
        prog='python -m studio open',
        description='Turn results computed elsewhere into runs: output files, archives, or the folder of a run that Studio wrote.',
    )
    a.add_argument('files', nargs='+', help='files or folders')
    a.add_argument('--into', metavar='RUN', help='the run in Studio that these results belong to')
    a.add_argument('--name', default='', help='a name for the new runs')
    a = a.parse_args(argv)
    try:
        r = importer.add(a.files, a.into, a.name)
    except ValueError as e:
        sys.exit(str(e))
    for i in r['ids']:
        d = workflow.results(i)
        line = workflow.headline(workflow.runner.folder(i), d['job']) or d['state']['status']
        print(f'{i}  {d["job"]["name"]}: {line}')
    for t in r['skipped']:
        print('left out:', t, file=sys.stderr)


if sys.argv[1:2] == ['open']:
    open_results(sys.argv[2:])
else:
    from .server import main

    main()
