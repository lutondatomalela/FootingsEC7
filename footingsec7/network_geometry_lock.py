"""Explicit project dimension lock; refuse changed inputs, never resize.

A lock is an opt-in external audit assertion, not a calculation gate. It covers the
registered source geometry and the actual assembled network, not old results.
"""
from math import isfinite, isclose


def validate_lock(raw):
    if raw == {}:return {}
    if not isinstance(raw,dict) or set(raw)!={'pads','beams'}:
        raise ValueError('Bloqueio geométrico inválido: esperados pads e beams.')
    out={}
    for key,fields in (('pads',('B','L','h')),('beams',('b','h'))):
        if not isinstance(raw[key],dict) or not raw[key]:raise ValueError('Bloqueio geométrico vazio: '+key)
        values={}
        for name,record in raw[key].items():
            if not isinstance(name,str) or not name.strip() or not isinstance(record,dict) or set(record)!=set(fields):
                raise ValueError('Registo geométrico bloqueado inválido: '+str(name))
            if any(isinstance(record[k],bool) or not isinstance(record[k],(int,float)) or not isfinite(record[k]) or record[k]<=0 for k in fields):
                raise ValueError('Dimensões bloqueadas inválidas: '+name)
            values[name]={k:float(record[k]) for k in fields}
        out[key]=values
    return out


def _check(name,actual,expected):
    for k,v in expected.items():
        a=actual.get(k)
        if isinstance(a,bool) or not isinstance(a,(int,float)) or not isfinite(a) or not isclose(a,v,rel_tol=0,abs_tol=1e-9):
            raise ValueError(f'Geometria congelada: {name}, {k}={a!r}; obrigatório {v:g} m.')


def check_registry(lock,registry):
    if not lock:return
    lock=validate_lock(lock);pads,beams=lock['pads'],lock['beams']
    actual={e['name']:e for e in registry if e.get('kind') in ('isolated','combined','strip','core')}
    for name,dims in pads.items():
        if name not in actual:raise ValueError('Geometria congelada: fundação em falta: '+name)
        e=actual[name];_check(name,e.get('geometry' if e['kind']=='isolated' else 'extended',{}),dims)
    seen=set()
    for e in registry:
        if e.get('kind')!='network' or e.get('network',{}).get('workflow_role','source')!='source':continue
        cfg=e['network']
        for m in cfg.get('members',[]):
            if m['name'] in pads:_check(m['name'],m,pads[m['name']])
        for b in cfg.get('beams',[]):
            if b['name'] in beams:_check(b['name'],b,beams[b['name']]);seen.add(b['name'])
    if seen!=set(beams):raise ValueError('Geometria congelada: vigas em falta: '+', '.join(sorted(set(beams)-seen)))


def check_network(lock,config):
    if not lock:return
    lock=validate_lock(lock);pads,beams=lock['pads'],lock['beams']
    pp=config.get('members',[]);bb=config.get('beams',[])
    pn={x['name'] for x in pp};bn={x['name'] for x in bb}
    if not (pn & set(pads) or bn & set(beams)):return
    if pn!=set(pads) or bn!=set(beams) or len(pp)!=len(pn) or len(bb)!=len(bn):
        raise ValueError('Geometria congelada: inventário da rede difere do conjunto autorizado.')
    for x in pp:_check(x['name'],x,pads[x['name']])
    for x in bb:_check(x['name'],x,beams[x['name']])
