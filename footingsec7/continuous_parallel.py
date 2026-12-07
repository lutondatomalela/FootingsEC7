"""Bounded process isolation for independent experimental T3 combinations.

No OpenSees domain, committed contact state or load history crosses cases.
The worker owns its native domain and wipes it before/after each solve.
"""
from collections import deque
from concurrent.futures import ProcessPoolExecutor, TimeoutError
from multiprocessing import get_context
from .calculation_progress import checkpoint
from .foundation_network import NetworkError

_WORKER = None


def _initialize(mesh,pads,friction,penalty,dofs):
    global _WORKER
    _WORKER=(mesh,pads,friction,penalty,dofs)


def _evaluate(A):
    from .network_continuous_solver import solve_continuous_case
    mesh,pads,friction,penalty,dofs=_WORKER
    try:
        return solve_continuous_case(mesh,pads,A,friction,penalty_factor=penalty,contact_dofs=dofs),None
    except NetworkError as exc:
        return None,str(exc)


def independent_cases(mesh,pads,friction,penalty,dofs,items,workers):
    """Yield (key, A, load audit, response, error) in canonical input order.

    ``items`` is lazy. At most ``workers`` cases are submitted, to bound
    intermediate memory. Never silently rerun a failed process in another
    mode. Cancellation discards results; active native solves must finish
    before pool teardown. This API is opt-in, not the GUI default.
    """
    if type(workers) is not int or not 1<=workers<=4:
        raise NetworkError('Rede T3: número de processos deve estar entre 1 e 4.')
    if workers==1:
        from .network_continuous_solver import solve_continuous_case
        for key,A,audit,error in items:
            checkpoint()
            if error is not None:
                yield key,A,audit,None,error
                continue
            try:r=solve_continuous_case(mesh,pads,A,friction,penalty_factor=penalty,contact_dofs=dofs)
            except NetworkError as exc:yield key,A,audit,None,str(exc)
            else:yield key,A,audit,r,None
        return
    pool=ProcessPoolExecutor(max_workers=workers,mp_context=get_context('spawn'),initializer=_initialize,initargs=(mesh,pads,friction,penalty,dofs))
    pending=deque();iterator=iter(items)
    def add():
        checkpoint()
        try:key,A,audit,error=next(iterator)
        except StopIteration:return False
        pending.append((key,A,audit,error,pool.submit(_evaluate,A) if error is None else None))
        return True
    try:
        for _ in range(workers):
            if not add():break
        while pending:
            checkpoint();key,A,audit,error,future=pending.popleft()
            if future is None:r=None
            else:
                while True:
                    checkpoint()
                    try:r,error=future.result(timeout=.2);break
                    except TimeoutError:continue
            # Yield before scheduling another case; keep memory bounded.
            yield key,A,audit,r,error
            add()
    finally:
        pool.shutdown(wait=True,cancel_futures=True)
