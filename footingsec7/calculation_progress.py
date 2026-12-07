"""Cooperative calculation telemetry. No GUI dependencies or numerical changes."""
from contextlib import contextmanager
from contextvars import ContextVar


class CalculationCancelled(Exception):
    """The active model was interrupted; its incomplete result must not be used."""


_context = ContextVar('footings_calculation_progress', default=(None, None))


@contextmanager
def calculation_progress(callback=None, cancel=None):
    token = _context.set((callback, cancel))
    try:
        yield
    finally:
        _context.reset(token)


def checkpoint():
    _, cancel = _context.get()
    if cancel is not None and cancel.is_set():
        raise CalculationCancelled('Cálculo cancelado; modelo incompleto descartado.')


def report(stage, completed=0, total=0, detail=''):
    checkpoint()
    callback, _ = _context.get()
    if callback is not None:
        callback(stage, completed, total, detail)
