"""Experimental Linux-only isolated native mesher (no legacy fallback).

Use a separate interpreter to contain hangs, fatal native errors and memory
exhaustion. The worker applies an OS address-space cap before loading numpy
or OpenSeesPy. A timeout is a hard failure, not a request to try legacy mesh.
No claim of Windows/frozen GUI qualification.
"""
from dataclasses import asdict
import json, math, os, pathlib, signal, subprocess, sys, tempfile

POLICY='NATIVE_MESH_LINUX_PROCESS_ISOLATION_DEV38_1'
MAX_FILE=64*1024*1024


def _limit_process(cmd,timeout,env,*,cwd):
    p=subprocess.Popen(cmd,cwd=cwd,env=env,stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,start_new_session=True)
    try:return p.wait(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError:pass
        p.wait();raise


def select_native_mixed_isolated(pads,nx,ny,beams,*,timeout_s=90,memory_mib=2048,**mesh_options):
    from .foundation_network import NetworkError
    from .network_opensees3d import _Node
    if not sys.platform.startswith('linux') or getattr(sys,'frozen',False):
        raise NetworkError('Isolamento nativo ainda não qualificado nesta plataforma.')
    if not math.isfinite(timeout_s) or not .1<=timeout_s<=600 or type(memory_mib) is not int or not 256<=memory_mib<=4096:
        raise NetworkError('Orçamento de tempo/memória nativo inválido.')
    if set(mesh_options)-{'max_nodes','triangle_step_m','diagnostic_conforming_planes','diagnostic_feature_factors','diagnostic_pad_resolution'}:
        raise NetworkError('Opção nativa não autorizada no processo isolado.')
    budget=mesh_options.get('max_nodes',15000)
    if type(budget) is not int or not 1<=budget<=60000:raise NetworkError('Orçamento nativo inválido.')
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    package_root=str(pathlib.Path(__file__).resolve().parents[1]);env['PYTHONPATH']=package_root
    with tempfile.TemporaryDirectory(prefix='footings_native_') as td:
        request=pathlib.Path(td)/'request.json';result=pathlib.Path(td)/'result.json'
        request.write_text(json.dumps(dict(pads=[asdict(p) for p in pads],beams=[asdict(b) for b in beams],nx=nx,ny=ny,options=mesh_options,memory_mib=memory_mib),allow_nan=False),encoding='utf-8')
        if request.stat().st_size>MAX_FILE:raise NetworkError('Pedido nativo excede o limite de serialização.')
        try:code=_limit_process([sys.executable,'-m','footingsec7.native_mesh_isolated','--worker',str(request),str(result)],timeout_s,env,cwd=package_root)
        except subprocess.TimeoutExpired as e:raise NetworkError('Timeout da malha nativa; processo terminado, sem fallback.') from e
        if code!=0 or not result.is_file() or result.stat().st_size>MAX_FILE:
            raise NetworkError(f'Processo de malha nativa falhou (exit={code}); sem resposta utilizável e sem fallback.')
        try:
            data=json.loads(result.read_text(encoding='utf-8'))
            if data.get('status')!='OK':raise NetworkError('Malha nativa rejeitada: '+str(data.get('error','erro desconhecido'))[:500])
            nodes=[_Node(**v) for v in data['nodes']];faces=[tuple(v) for v in data['faces']];centers=data['centers'];joins={(i,s):t for i,s,t in data['joins']};audit=data['audit']
            ids={n.tag:n for n in nodes}
            if (not nodes or len(nodes)>budget or len(ids)!=len(nodes) or len(centers)!=len(pads) or not faces or len(faces)>=100000
                    or any(not 0<=n.pad<len(pads) or not math.isfinite(n.x+n.y+n.area) or n.area<=0 for n in nodes)
                    or any(len(f) not in (4,5) or not 0<=f[0]<len(pads) or len(set(f[1:]))!=len(f)-1 or any(t not in ids or ids[t].pad!=f[0] for t in f[1:]) for f in faces)
                    or any(t not in ids or ids[t].pad!=i for i,t in enumerate(centers))
                    or set(joins)!={(i,s) for i in range(len(beams)) for s in ('A','B')}
                    or any(t not in ids for t in joins.values()) or audit.get('design_eligible') is not False):
                raise NetworkError('Resposta nativa inválida ou orçamento excedido.')
        except NetworkError:raise
        except (ValueError,TypeError,KeyError,AttributeError) as e:raise NetworkError('Resposta isolada inválida; sem fallback.') from e
        audit['process_isolation']=dict(policy=POLICY,timeout_s=timeout_s,memory_mib=memory_mib,platform='Linux',design_eligible=False)
        return (nodes,faces,centers,joins),audit


def _worker(request,result):
    # Only the parent-created private temporary JSON files are exchanged.
    import resource
    p=pathlib.Path(request);r=pathlib.Path(result)
    if p.stat().st_size>MAX_FILE:raise ValueError('oversize request')
    data=json.loads(p.read_text(encoding='utf-8'));limit=data['memory_mib']*1024**2
    resource.setrlimit(resource.RLIMIT_AS,(limit,limit));resource.setrlimit(resource.RLIMIT_FSIZE,(MAX_FILE,MAX_FILE));resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    try:
        from .foundation_network import NetworkPad,NetworkBeam
        from .network_native_mesh import select_native_mixed
        # Restore tuple geometry after JSON transport to preserve native API.
        pads=[NetworkPad(**{**v,'footprint_local':None if v['footprint_local'] is None else tuple(tuple(q) for q in v['footprint_local'])}) for v in data['pads']]
        (nodes,faces,centers,joins),audit=select_native_mixed(pads,data['nx'],data['ny'],[NetworkBeam(**v) for v in data['beams']],**data['options'])
        payload=dict(status='OK',nodes=[asdict(n) for n in nodes],faces=faces,centers=centers,joins=[[i,s,t] for (i,s),t in joins.items()],audit=audit)
    except Exception as e:payload=dict(status='ERROR',error=f'{type(e).__name__}: {e}')
    tmp=r.with_suffix('.tmp');tmp.write_text(json.dumps(payload,allow_nan=False),encoding='utf-8');tmp.replace(r)


if __name__=='__main__':
    if len(sys.argv)!=4 or sys.argv[1]!='--worker':raise SystemExit(2)
    _worker(sys.argv[2],sys.argv[3])
