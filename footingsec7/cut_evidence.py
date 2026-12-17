"""Physical-cut evidence: track stations, not just the outputs that survived.

A geometrically absent cut is not a resistance check or proof of non-applicability.
All classifications are diagnostics; an alternative mechanism must be established.
"""
from collections import Counter, defaultdict
from math import isfinite

RESULTANT = 'RESULTANTE — POR VERIFICAR'
ROUTES = {
    'SEM_INTERIOR': ('Sem secção interior nesta estação', 'Rever geometria, consolas, bordo e região D; não atribuir esforço ou resistência nulos.'),
    'CARGA_COINCIDENTE': ('Ação sobre o plano de corte', 'Recuperar limites de ambos os lados ou volume de controlo com ações explicitamente atribuídas; não repartir a ação.'),
    'INTERFACE': ('Transferência de interface não recuperada', 'Recuperar o fluxo da ligação ou usar domínio físico composto com equilíbrio demonstrado.'),
    'GEOMETRIA': ('Geometria física indisponível', 'Rever a identificação e geometria da placa física.'),
    'SEM_ESTACOES': ('Sem estações físicas identificadas', 'Confirmar geometria e origem dos pilares/paredes; não excluir o elemento da auditoria.'),
    'ALTURA_UTIL': ('Altura útil inválida', 'Definir recobrimento e armadura de referência/adotada e reconstruir as estações.'),
    'RECUPERACAO': ('Recuperação ou equilíbrio indisponível', 'Rever a recuperação de ações, contacto, equilíbrio e integração.'),
    'AUSENTE': ('Corte previsto sem resposta', 'Recalcular e confirmar a cobertura por estação e por caso.'),
    'DUPLICADO': ('Corte repetido', 'Rever a identidade das estações e eliminar duplicação sem perder resultados.'),
    'INESPERADO': ('Corte não previsto', 'Rever o cadastro e a identificação física da secção.'),
    'BASE_ALTERADA': ('Estação física não coincide com o cadastro', 'Comparar a mesma localização, orientação e altura útil de referência.'),
    'PARTICOES': ('Partições ou componentes inválidas', 'Recuperar ambas as partições e as resultantes finitas; não preencher componentes desconhecidas com zero.'),
    'RESULTANTE': ('Resultante integral recuperada', 'Qualificar convergência, distribuição local de esforços e resistência; não é aprovação EC2.'),
}


def diagnostic(code):
    title, action = ROUTES[code]
    return dict(cut_reason_code=code,cut_reason_title=title,cut_next_action=action)


def identity(row):
    return tuple(row.get(k) for k in ('physical_element','member','id'))


def _number(v):
    return isinstance(v,(int,float)) and not isinstance(v,bool) and isfinite(v)


def _vector(v,n):
    return isinstance(v,(list,tuple)) and len(v)==n and all(_number(x) for x in v)


def valid_resultant(r):
    """Minimal integrity of the two physical partitions. Missing horizontal
    components are permitted only as explicit None in both sides. Snapshot
    will keep these as blockers, not invent zero. Does not certify equilibrium.
    """
    if not _number(r.get('width_m')) or r['width_m']<=0:return False
    if not _vector(r.get('origin_global'),2) or not _vector(r.get('normal_global'),2):return False
    sides=r.get('sides')
    if not isinstance(sides,list) or len(sides)!=2 or not all(isinstance(s,dict) for s in sides):return False
    if any(type(s.get('side')) is not int for s in sides) or sorted(s['side'] for s in sides)!=[-1,1]:return False
    for s in sides:
        if not _number(s.get('area_m2')) or s['area_m2']<=0:return False
        w=s.get('wrench_global')
        if not isinstance(w,(list,tuple)) or len(w)!=6:return False
        if not all(_number(w[i]) for i in (2,3,4)) or not all(v is None or _number(v) for v in w):return False
        if not _number(s.get('M_bottom_signed_kNm')) or not _number(s.get('V_signed_kN')):return False
        if abs(s['V_signed_kN']-w[2])>max(1e-8,abs(w[2])*1e-9):return False
    return all((x is None)==(y is None) for x,y in zip(sides[0]['wrench_global'],sides[1]['wrench_global']))


def _same_basis(row,plan):
    for key in ('origin_global','normal_global'):
        a,b=row.get(key),plan.get(key)
        if not _vector(a,2) or not _vector(b,2) or max(abs(x-y) for x,y in zip(a,b))>1e-8:return False
    return row.get('location')==plan.get('location') and row.get('side')==plan.get('side') and row.get('d_reference_m')==plan.get('d_reference_m')


def checked_rows(rows,manifest):
    """Per accepted case, preserve one record per planned physical cut.
    Failed/missing/duplicate/unexpected rows become explicit diagnostics.
    Old saved results with no manifest keep their previous display semantics;
    their lack of an independent plan is exposed in the convergence snapshot.
    """
    if manifest is None:return list(rows)
    planned=defaultdict(list);actual=defaultdict(list)
    for r in manifest.get('stations',[]):planned[identity(r)].append(r)
    for r in rows:actual[identity(r)].append(r)
    out=[]
    def blocked(r,code):
        return {**r,'status':'NÃO AVALIÁVEL','reason':ROUTES[code][0],**diagnostic(code),'sides':[]}
    for key,plans in planned.items():
        items=actual.pop(key,[]);p=plans[0]
        if len(plans)!=1 or len(items)>1:out.append(blocked(p,'DUPLICADO'));continue
        if not items:out.append(blocked(p,'AUSENTE'));continue
        r=items[0]
        if not _same_basis(r,p):out.append(blocked(p,'BASE_ALTERADA'));continue
        if r.get('status')==RESULTANT and not valid_resultant(r):out.append(blocked(p,'PARTICOES'));continue
        out.append(r)
    for items in actual.values():out.append(blocked(items[0],'INESPERADO'))
    return out


def coverage_summary(rows,manifest):
    checked=checked_rows(rows,manifest)
    counts=Counter(r.get('cut_reason_code','RESULTANTE' if r.get('status')==RESULTANT else 'RECUPERACAO') for r in checked)
    return dict(planned=len(manifest.get('stations',[])),recorded=len(rows),unresolved_plans=len(manifest.get('unresolved',[])),categories=dict(counts),scope='Cobertura e diagnóstico; não qualificação resistente.')


def export_coverage(result):
    """One line per accepted case and diagnostic category. Rejected cases
    remain explicit; the independent plan is never counted as a resistance."""
    manifest=result.mesh_audit.get('physical_cut_manifest')
    if manifest is None:return
    for c in result.cases:
        if c.status!='VERIFICAR':
            yield dict(caso=c.case,tipo=c.kind,estado_caso=c.status,previstos=len(manifest.get('stations',[])),registados=0,estacoes_por_definir=len(manifest.get('unresolved',[])),diagnostico='CASO NÃO ACEITE',quantidade=None)
            continue
        s=coverage_summary(c.horizontal_audit.get('physical_plate_cuts',[]),manifest)
        for code,count in s['categories'].items():
            yield dict(caso=c.case,tipo=c.kind,estado_caso=c.status,previstos=s['planned'],registados=s['recorded'],estacoes_por_definir=s['unresolved_plans'],diagnostico=ROUTES.get(code,(code,''))[0],quantidade=count)
        if not s['categories']:
            yield dict(caso=c.case,tipo=c.kind,estado_caso=c.status,previstos=s['planned'],registados=s['recorded'],estacoes_por_definir=s['unresolved_plans'],diagnostico='Sem estações no domínio deste método',quantidade=0)
