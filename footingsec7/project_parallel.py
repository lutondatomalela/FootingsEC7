"""Bounded process isolation for physically disconnected project components.

Each process owns an independent OpenSees domain. No threads share a native
model, no state crosses cases, and no failed task is silently recalculated.
Parallel mode is opt-in until Windows distribution qualification.
"""
from collections import deque
from concurrent.futures import ProcessPoolExecutor, TimeoutError
from multiprocessing import get_context
from .calculation_progress import CalculationCancelled

_PROJECT=None
_CANCEL=None
_CACHE=None


def _initialize(project,cancel,cache):
    global _PROJECT,_CANCEL,_CACHE
    _PROJECT,_CANCEL,_CACHE=project,cancel,cache


def _evaluate(job):
    from .project_calculation import calculate_jobs
    return next(iter(calculate_jobs(_PROJECT,[job],cancel=_CANCEL,response_checkpoint_dir=_CACHE)),None)


def parallel_jobs(project,jobs,progress=None,cancel=None,stage_progress=None,*,response_checkpoint_dir=None,workers=2):
    """Return canonical job order, keep at most workers tasks outstanding."""
    if type(workers) is not int or not 1<=workers<=4:raise ValueError('Número de processos deve estar entre 1 e 4.')
    from .project_calculation import calculate_jobs
    if workers==1 or len(jobs)<=1:
        yield from calculate_jobs(project,jobs,progress,cancel,stage_progress,response_checkpoint_dir=response_checkpoint_dir)
        return
    if cancel is not None and cancel.is_set():return
    ctx=get_context('spawn');stop=ctx.Event();pool=ProcessPoolExecutor(max_workers=min(workers,len(jobs)),mp_context=ctx,initializer=_initialize,initargs=(project,stop,response_checkpoint_dir))
    iterator=iter(enumerate(jobs,1));pending=deque();completed=0
    def cancelled():
        if cancel is not None and cancel.is_set():stop.set();return True
        return False
    def add():
        if cancelled():return False
        try:i,job=next(iterator)
        except StopIteration:return False
        name=job['entry']['name'] if job['entry'] else ', '.join(job['members'])
        if progress:progress(i,len(jobs),name)
        pending.append((job,None if job.get('error') else pool.submit(_evaluate,job)))
        return True
    try:
        for _ in range(min(workers,len(jobs))):add()
        while pending:
            if cancelled():return
            job,future=pending.popleft()
            if future is None:result=dict(job,result=None,signature=None)
            else:
                while True:
                    if cancelled():return
                    try:result=future.result(timeout=.2);break
                    except TimeoutError:continue
                    except Exception as exc:
                        result=dict(job,result=None,signature=None,error=f'Processo de cálculo: {type(exc).__name__}: {exc}');break
            if cancelled():return
            completed+=1
            if stage_progress:stage_progress('Modelos em processos independentes',completed,len(jobs),f'{workers} processos no máximo; sem estimativa de tempo total.')
            if result is not None:yield result
            add()
    finally:
        stop.set();pool.shutdown(wait=True,cancel_futures=True)
