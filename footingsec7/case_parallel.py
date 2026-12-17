"""Bounded raw case execution with process-isolated OpenSees domains.
The parent prepares the same mesh and owns cache/coverage. Children receive
geometry and one case at a time; they do not calculate envelopes.
"""
from collections import deque
from concurrent.futures import ProcessPoolExecutor, TimeoutError
from multiprocessing import get_context
from .calculation_progress import calculation_progress, checkpoint, report
from .foundation_network import NetworkError
from .opensees_runtime import OPENSEES_LOCK, load_opensees

_CONTEXT = _STOP = _OPS = _GEOMETRY = None


def _initialize(context, stop):
    global _CONTEXT, _STOP, _OPS, _GEOMETRY
    from .network_opensees3d import _prepare_spatial_geometry
    _CONTEXT, _STOP = context, stop
    _OPS = load_opensees()
    _GEOMETRY = _prepare_spatial_geometry(context['pads'],context['nodes'],context['quads'])


def _evaluate(task):
    from .network_opensees3d import _solve_prepared_case
    with calculation_progress(cancel=_STOP), OPENSEES_LOCK:
        checkpoint()
        return _solve_prepared_case(_CONTEXT,task,_OPS,_GEOMETRY if task[4] is not None else None)


def _inputs(task):
    _,_,_,by_pad,sources,factor=task
    return dict(loads=[by_pad[k] for k in sorted(by_pad)],spatial_sources=sources,beam_dead_factor=factor)


def evaluate_cases(context,tasks,workers,store=None):
    from .network_opensees3d import _prepare_spatial_geometry,_solve_prepared_case
    if workers==1:
        ops=load_opensees();geom=None
        with OPENSEES_LOCK:
            for task in tasks:
                checkpoint();i,n,(case,kind),_,sources,_=task
                report('Análise MEF',i,n,f'{case} · {kind} — preparação')
                inputs=_inputs(task) if store is not None else None
                result=store.load(case,kind,inputs) if store is not None else None
                if result is None:
                    if sources is not None and geom is None:geom=_prepare_spatial_geometry(context['pads'],context['nodes'],context['quads'])
                    result=_solve_prepared_case(context,task,ops,geom)
                    if store is not None:store.save(result,inputs)
                yield result
        return
    ctx=get_context('spawn');stop=ctx.Event();pool=None;pending=deque();iterator=iter(tasks)
    def add():
        nonlocal pool
        checkpoint()
        try:task=next(iterator)
        except StopIteration:return False
        i,n,(case,kind),*_=task
        inputs=_inputs(task) if store is not None else None
        result=store.load(case,kind,inputs) if store is not None else None
        future=None
        if result is None:
            if pool is None:pool=ProcessPoolExecutor(max_workers=workers,mp_context=ctx,initializer=_initialize,initargs=(context,stop))
            future=pool.submit(_evaluate,task)
        pending.append((task,inputs,result,future));return True
    try:
        for _ in range(workers):
            if not add():break
        while pending:
            checkpoint();task,inputs,result,future=pending.popleft();i,n,(case,kind),*_=task
            report('Análise MEF paralela',i,n,f'{case} · {kind} — {workers} processos no máximo')
            if future is not None:
                while True:
                    checkpoint()
                    try:result=future.result(timeout=.2);break
                    except TimeoutError:
                        if future.done():
                            result=future.result();break
                        continue
                if (result.case,result.kind)!=(case,kind):raise NetworkError('Identidade incorreta da resposta do processo.')
                checkpoint()
                if store is not None:store.save(result,inputs)
            yield result
            add()
    finally:
        stop.set()
        if pool is not None:pool.shutdown(wait=True,cancel_futures=True)
