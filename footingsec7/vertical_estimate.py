"""Preliminary vertical Winkler estimates, with explicit provenance and scope."""
from copy import deepcopy
from math import isclose, isfinite
from .interface_estimate import number

METHODS = {'elastic':'Módulo de deformabilidade Es', 'settlement':'Pressão / assentamento independente',
           'plate':'Ensaio de placa (com fator de escala)', 'reference':'Tensão admissível / assentamento limite (pré-dimensionamento)', 'manual':'Valor manual fundamentado'}
REFERENCE = 'NP EN 1997-1:2010 §6.6.2 e Anexo F (assentamentos); modelo de Winkler, estimativa não regulamentar.'


def estimate(method, inputs, B, L, source):
    if method not in METHODS: raise ValueError('Método de estimativa inválido.')
    source='' if source is None else str(source).strip()
    if not source: raise ValueError('Indique a origem dos dados ou a hipótese de estudo.')
    B,L=number(B,'B'),number(L,'L')
    if min(B,L)<=0:raise ValueError('Dimensões da fundação inválidas.')
    keys={'elastic':('Es_MPa','nu','Is'), 'settlement':('dq_kPa','dw_mm'),
          'plate':('dq_kPa','dw_mm','scale'), 'reference':('dq_kPa','dw_mm'), 'manual':('ks',)}[method]
    v={k:number(inputs.get(k,''),k) for k in keys}
    if method=='elastic':
        if v['Es_MPa']<=0 or v['Is']<=0 or not 0<=v['nu']<.5:raise ValueError('Es e Is positivos; 0 ≤ ν < 0,50.')
        ks=v['Es_MPa']*1000/(min(B,L)*(1-v['nu']**2)*v['Is'])
        formula='ks = Es × 1000 / [min(B,L) × (1−ν²) × Is]; semiespaço elástico; Is deve incluir forma, rigidez e condições de assentamento.'
    elif method=='manual':
        ks=v['ks'];formula='Valor de ks indicado pelo projetista; não estimado pelo programa.'
    else:
        if v['dq_kPa']<=0 or v['dw_mm']<=0:raise ValueError('Pressão e assentamento/incrementos devem ser positivos.')
        ks=v['dq_kPa']*1000/v['dw_mm']
        formula='ks = Δq / Δw; Δw em metros; intervalo de pressão representativo.'
        if method=='plate':
            if v['scale']<=0:raise ValueError('Fator de escala positivo e fundamentado obrigatório.')
            ks*=v['scale'];formula+=' Fator de escala placa → sapata fornecido pelo projetista; não é universal.'
        elif method=='reference':formula='ks = σadm / wlim; cenário hipotético, NÃO mede a rigidez nem verifica assentamentos independentemente.'
        else:formula+=' Assentamento independente do ks estimado, medido ou calculado para a sapata.'
    if not isfinite(ks) or ks<=0:raise ValueError('Resultado de ks inválido.')
    return dict(method=method,inputs=v,B=B,L=L,ks_kN_m3=ks,source=source,reference=REFERENCE,formula=formula)


def validate_record(record, member):
    """Detect stale dimensions, edits and corrupt provenance before the solve."""
    try:
        fresh=estimate(record['method'],record['inputs'],member['B'],member['L'],record['source'])
        for k in ('B','L','ks_kN_m3'):
            if not isclose(number(record[k],k),fresh[k],rel_tol=1e-10,abs_tol=1e-8):raise ValueError('estimativa desatualizada')
        if record.get('formula')!=fresh['formula'] or record.get('reference')!=fresh['reference']:raise ValueError('fundamentação alterada')
        if not isclose(fresh['ks_kN_m3'],number(member['ks_kN_m3'],'ks'),rel_tol=1e-10,abs_tol=1e-8):raise ValueError('ks alterado')
    except (ValueError,TypeError,KeyError) as exc:raise ValueError(f'{member.get("name", "Sapata")}: estimativa de ks inválida/desatualizada; reestime ou defina manualmente com justificação.') from exc
    return fresh


def describe(record):
    return (METHODS[record['method']]+'; '+record['formula']+'; '+', '.join(f'{k}={v:g}' for k,v in record['inputs'].items())+
            f'; B={record["B"]:g} m; L={record["L"]:g} m; origem: {record["source"]}; '+record['reference'])


def apply_component_estimates(registry, coords, selected, records):
    """Atomic update of every physical occurrence; do not re-sign stale geometry."""
    from .connected_workflow import connected_sources, role
    from .network_dependencies import network_source_issues, member_names
    if not records:raise ValueError('Nenhuma estimativa selecionada.')
    sources=connected_sources(registry,selected)
    if not sources:raise ValueError('Selecione uma fundação ligada a vigas 3D.')
    seen=set(); changes=[]
    for e in sources:
        cfg=deepcopy(e['network'])
        if network_source_issues(cfg,registry,coords):raise ValueError(f'{e["name"]}: confirme primeiro a geometria da ligação.')
        for m in cfg['members']:
            n=m['name']
            if n not in records:continue
            rec=deepcopy(records[n]);m['ks_kN_m3']=rec['ks_kN_m3'];validate_record(rec,m)
            cfg.setdefault('ks_estimates',{})[n]=rec;seen.add(n)
        if cfg!=e['network']:changes.append((e,cfg))
    if seen!=set(records):raise ValueError('Estimativa contém fundação fora do conjunto.')
    for e,cfg in changes:e['network']=cfg;e.pop('calculation',None)
    for e in registry:
        if role(e)=='automatic' and seen.intersection(member_names(e)):e.pop('calculation',None)
    return len(changes)


def soil_reference_limits(mode, limit_state, sigma_adm, q_sls, settlement):
    """Use only the active service limit; never use qRd or stale σadm."""
    q=sigma_adm if mode=='sigma_adm' or (mode=='limit' and limit_state=='sls') else q_sls
    def positive(v):
        try:return v if number(v,'limite')>0 else ''
        except (ValueError,TypeError):return ''
    return positive(q),positive(settlement)


def reference_limit_warning(record, soil):
    if record.get('method')!='reference':return ''
    q,w=soil_reference_limits(soil.geotechnical_input_mode,soil.limit_state,soil.sigma_adm_kpa,soil.q_sls_limit,soil.settlement_limit_mm)
    old=record['inputs']
    if not q or not w or not isclose(float(q),old['dq_kPa']) or not isclose(float(w),old['dw_mm']):
        return 'Limites ELS atuais diferentes da estimativa guardada; ks preservado. Reestimar explicitamente se pretendido.'
    return ''
