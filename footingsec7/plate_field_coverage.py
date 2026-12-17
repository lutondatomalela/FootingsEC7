"""Physical ownership and completeness of eligible plate fields.
Never distribute a monolithic plate field to its nominal members. A numerical
field is not a qualified resistant section, even when area/count are complete.
"""
from collections import Counter,defaultdict
from math import fsum,isfinite
from hashlib import sha256

REASONS={
 'UNIAO_MONOLITICA':'Membro de uma placa física monolítica; não existem esforços independentes por membro nominal.',
 'CAMPO_EXCLUIDO':'Placa física existente sem campo elegível; recuperação adaptativa/cortes por qualificar.',
 'CAMPO_INCOMPLETO':'Campo físico incompleto, duplicado ou incoerente com a malha.',
 'SEM_PLACA_FISICA':'Identidade da placa física não demonstrada.',
 'CASOS_INCOMPLETOS':'Campo não demonstrado em todas as variantes solicitadas.',
 'CAMPO_COMPLETO':'Campo elegível com cobertura geométrica demonstrada; não é aprovação resistente.',
}

def field_matches(rows,manifest):
    """Strict area, count, unique tag and finite resultant checks."""
    try:
        if type(manifest['elements']) is not int or manifest['elements']<=0 or len(rows)!=manifest['elements'] or len({e['element'] for e in rows})!=len(rows):return False
        area=float(manifest['area_m2']);areas=[float(e['area_m2']) for e in rows]
        if not isfinite(area) or area<=0 or any(not isfinite(a) or a<=0 for a in areas):return False
        if abs(fsum(areas)-area)>max(1e-8,area*1e-8):return False
        if manifest.get('fingerprint'):
            cells=[]
            for e in rows:
                corners=e['corners']
                if len(corners)!=4 or any(len(p)!=2 or not all(isfinite(float(v)) for v in p) for p in corners):return False
                cells.append(tuple(sorted((round(float(x),10),round(float(y),10)) for x,y in corners)))
            if len(set(cells))!=len(cells) or sha256(repr(sorted(cells)).encode()).hexdigest()!=manifest['fingerprint']:return False
        return all(isfinite(float(e[k])) for e in rows for k in ('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m'))
    except (KeyError,ValueError,TypeError,OverflowError):return False

def physical_coverage(result,config):
    manifest=result.mesh_audit.get('physical_plates')
    if not manifest:return None
    owners={};ambiguous=set()
    for u in result.union_audit:
        for n in u.get('members',[]):
            if n in owners:ambiguous.add(n)
            owners[n]=u.get('name')
    expected=Counter(c.kind for c in result.cases);count=Counter();invalid=Counter();absent=Counter();pending=[]
    for c in result.cases:
        if c.status!='VERIFICAR' or not c.pads:continue
        rows=defaultdict(list)
        for e in c.plate_elements:rows[e.get('pad')].append(e)
        if result.mesh_audit.get('individual_design'):
            ad=c.horizontal_audit.get('adaptive_shell_fields',[])
            if isinstance(ad,dict):ad=[x for group in ad.values() for x in group]
            for e in ad:rows[e.get('pad')].append(e)
        unresolved={}
        for n,geometry in manifest.items():
            if not rows[n]:absent[n]+=1;unresolved[n]='CAMPO_EXCLUIDO'
            elif field_matches(rows[n],geometry):count[n,c.kind]+=1
            else:invalid[n]+=1;unresolved[n]='CAMPO_INCOMPLETO'
        if unresolved:pending.append(dict(case=c.case,kind=c.kind,plates=unresolved))
    physical=[]
    for n in manifest:
        found={k:count[n,k] for k in expected};complete=bool(expected and found==dict(expected))
        code='CAMPO_COMPLETO' if complete else 'CAMPO_INCOMPLETO' if invalid[n] else 'CAMPO_EXCLUIDO' if absent[n] and not any(found.values()) else 'CASOS_INCOMPLETOS'
        physical.append(dict(element=n,physical_plate=n,expected=dict(expected),found=found,complete=complete,reason_code=code,reason=REASONS[code],design_eligible=False))
    lookup={r['element']:r for r in physical};nominal=[]
    for p in config.get('members',[]):
        n=p['name'];owner=owners.get(n,n)
        if n in ambiguous or owner not in lookup:code='SEM_PLACA_FISICA'
        elif n in owners:code='UNIAO_MONOLITICA'
        else:code=lookup[owner]['reason_code']
        if code=='SEM_PLACA_FISICA' or code=='UNIAO_MONOLITICA':
            row=dict(element=n,kind='plate',physical_plate=owner if code=='UNIAO_MONOLITICA' else None,expected=dict(expected),found={k:0 for k in expected},complete=False,reason_code=code,reason=REASONS[code],design_eligible=False)
        else:row=dict(lookup[owner],kind='plate')
        nominal.append(row)
    return dict(nominal=nominal,physical=physical,pending_by_case=pending,scope='Cobertura dos campos elegíveis por placa física; não demonstra secções resistentes, convergência ou aprovação EC2.')

HEADERS=['Placa física','Variantes solicitadas','Variantes com campo completo','Estado / âmbito']
def report_rows(result):
    for r in result.mesh_audit.get('plate_field_coverage',{}).get('physical',[]):
        yield [r['physical_plate'],sum(r['expected'].values()),sum(r['found'].values()),r['reason']]


def validated_strip_rows(name, conventional, adaptive, manifest):
    """Diagnostic-only Q4 data: require one physical owner, verified geometry
    and consistent Gauss-weighted resultants. Never mix two archives for a pad.
    """
    import numpy as np
    normal=[r for r in conventional if r.get('pad')==name]
    extra=[r for r in adaptive if r.get('pad')==name]
    if normal and extra:raise ValueError('Campo convencional e adaptativo simultâneos para a mesma placa física.')
    rows=normal or extra
    if not manifest or not manifest.get('fingerprint') or not field_matches(rows,manifest):
        raise ValueError('Identidade ou cobertura geométrica do campo Shell não demonstrada.')
    keys=('Nxx_kN_m','Nyy_kN_m','Nxy_kN_m','Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m')
    for r in rows:
        try:
            gp=np.asarray(r['global_gauss'],float);w=np.asarray(r['gauss_area_weights_m2'],float);mean=np.asarray([r[k] for k in keys],float)
            if gp.shape!=(4,8) or w.shape!=(4,) or not np.isfinite(gp).all() or not np.isfinite(w).all() or not np.isfinite(mean).all() or np.any(w<=0) or not np.isclose(w.sum(),r['area_m2'],rtol=1e-8,atol=1e-9) or not np.allclose(np.average(gp,axis=0,weights=w),mean,rtol=1e-9,atol=1e-8):raise ValueError('Médias ou pesos de Gauss incoerentes.')
        except (KeyError,TypeError,ArithmeticError,ValueError) as exc:raise ValueError('Campo Shell inválido: '+str(exc)) from exc
    return rows
