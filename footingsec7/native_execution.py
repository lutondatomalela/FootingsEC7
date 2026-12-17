"""Bounded isolated OpenSees processes for the prepared T3 campaign."""
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context
from .calculation_progress import checkpoint

_context = None


def _initialize(args, options):
    global _context
    _context = args, options


def _solve(path):
    from .native_base_contact import solve_base_contact
    args, options = _context
    A, steps = path
    return solve_base_contact(*args[:-1], A, args[-1], steps=steps, **options)


def execute(args, options, paths, workers, accept):
    """Only the parent validates and writes. Bound queued and resident results."""
    if not paths:
        return
    checkpoint()
    workers = min(workers, len(paths))
    if workers == 1:
        from .native_base_contact import solve_base_contact_batch
        def receive(index, result):
            accept(paths[index][0], result)
            checkpoint()
        solve_base_contact_batch(*args[:-1], [p for _,p in paths], args[-1],
                                 on_result=receive, **options)
        return
    pool = ProcessPoolExecutor(max_workers=workers, mp_context=get_context('spawn'),
                               initializer=_initialize, initargs=(args,options))
    queue = iter(paths)
    pending = {}
    def submit():
        checkpoint()
        item = next(queue, None)
        if item is not None:
            index, path = item
            pending[pool.submit(_solve, path)] = index
    try:
        for _ in range(workers):
            submit()
        while pending:
            checkpoint()
            done, _ = wait(pending, timeout=.2, return_when=FIRST_COMPLETED)
            while done:
                future = done.pop()
                index = pending.pop(future)
                accept(index, future.result())
                del future
                submit()
    finally:
        pool.shutdown(wait=True, cancel_futures=True)
