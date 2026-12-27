"""The pieces that a page of results is made of."""

STRICT = False  # raise the errors of one part of the evaluation instead of reporting them (for the tests)


def item(label, value, unit='', note='', key='', error=None):
    """One number of the page. error: its uncertainty, in the same unit, shown behind it."""
    return {
        'label': label,
        'value': None if value is None else (value if isinstance(value, (str, bool)) else float(value)),
        'unit': unit,
        'note': note,
        'key': key,
        **({'error': float(error)} if error else {}),
    }


def section(name, title, items, note=None, table=None, **more):
    """One block of the page: numbers, a sentence under them, a table {cols, rows}, and whatever else its picture needs."""
    block = {'id': name, 'title': title, 'items': items}
    if table:
        block['table'] = table
    if note:
        block['note'] = note
    return {**block, **more}


def small(x, noise=1e-6):
    """Rounding noise shown as zero."""
    return 0.0 if x is not None and abs(x) < noise else x


def point(k):
    """A k-point as text: 0.417 0 0.417"""
    return ' '.join(f'{small(x, 5e-4):.3g}' for x in k)


def part(extra, f, *a):
    """f(*a), one part of the evaluation. If it fails, the page says so and keeps everything else."""
    try:
        return f(*a)
    except Exception as e:  # noqa: BLE001  (partial results of a running job may be incomplete)
        if STRICT:
            raise
        text = f'{f.__module__.rsplit(".", 1)[-1]}: {type(e).__name__}: {e}'
        if text not in extra.setdefault('failed', []):
            extra['failed'].append(text)
        return []
