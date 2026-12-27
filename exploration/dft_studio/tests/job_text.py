"""Pieces of job scripts, made ready to run inside a test."""

from studio.engines import import_lines


def with_imports(text, given):
    """The text below the import lines that it needs. given: names that the test itself puts in its place."""
    known = ''.join(f'{name} = None\n' for name in given)
    return f'{import_lines.lines(known + text)}\n\n{text}'
