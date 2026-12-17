"""Final candidate audit: numerical evidence never grants EC2/EC7 approval."""
from math import isfinite
import numpy as np
from .foundation_network import NetworkError
from .continuous_regulatory import pending_checks,coverage

_INTERNAL_TOL=.05  # existing numerical convergence threshold, not an EC tolerance
_COMPONENTS=('Fx','Fy','Fz','Mx','My','Mz')


def component_comparison(a,b,floor=.1):
    a=float(a);b=float(b)
    if not all(isfinite(x) for x in (a,b,floor)) or floor<=0:raise NetworkError('Estabilização T3: valor não finito ou tolerância inválida.')
    allowed=max(floor,_INTERNAL_TOL*max(abs(a),abs(b)))
    return dict(before=a,after=b,error=abs(b-a),limit=allowed,passed=abs(b-a)<=allowed)


def compare_penalty(a,b):
    """Only compare the penalty parameter on identical mesh and actions."""
    if any(a[k]!=b[k] for k in ('case','kind','steps','properties')) or a.get('contact_dofs')!=b.get('contact_dofs') or any(a['mesh'][k]!=b['mesh'][k] for k in ('geometry_sha256','mesh_sha256','elements','nodes','contact_points')) or set(a['metrics'])!=set(b['metrics']) or a['penalty_factor']==b['penalty_factor']:
        raise NetworkError('Estabilização T3: comparação de penalização incompatível.')
    if not all(isfinite(s['penalty_factor']) and s['penalty_factor']>0 for s in (a,b)) or abs(a['beam_weight_kN']-b['beam_weight_kN'])>1e-6 or not np.allclose(a['applied_wrench'],b['applied_wrench'],rtol=1e-8,atol=1e-5) or [r['key'] for r in a['sources']]!=[r['key'] for r in b['sources']] or not np.allclose([r['wrench'] for r in a['sources']],[r['wrench'] for r in b['sources']],rtol=1e-7,atol=1e-5):
        raise NetworkError('Estabilização T3: ações/penalização incompatíveis.')
    rows=[]
    for pad,m in a['metrics'].items():
        n=b['metrics'][pad]
        if m['mesh_max_edge_m']!=n['mesh_max_edge_m'] or m['contact_triangles']!=n['contact_triangles']:raise NetworkError('Estabilização T3: malha local alterada.')
        for k,floor in [('q_peak_kPa',.1),('sample_q_max_kPa',.1),('sample_settlement_max_mm',.01),('contact_fraction',.001),('sample_contact_fraction',.001),('Rz_kN',.1),('Mx_kNm',.1),('My_kNm',.1)]:rows.append(dict(pad=pad,metric=k,**component_comparison(m[k],n[k],floor)))
        for k,x,y in zip(_COMPONENTS,m['ground_wrench'],n['ground_wrench']):rows.append(dict(pad=pad,metric='ground_'+k,**component_comparison(x,y)))
    return dict(penalty_factors=[a['penalty_factor'],b['penalty_factor']],rows=rows,count=len(rows),passed_count=sum(x['passed'] for x in rows),sample_sensitivity_within_tolerance=all(x['passed'] for x in rows),design_eligible=False)


def cut_equilibrium(region):
    ext=np.asarray(region['physical_external'],float);cut=np.asarray(region['trace_wrench'],float)
    if ext.shape!=(6,) or cut.shape!=(6,) or not np.isfinite(np.r_[ext,cut]).all():raise NetworkError('Estabilização T3: torsor inválido.')
    rows=[dict(component=k,**component_comparison(-a,b)) for k,a,b in zip(_COMPONENTS,ext,cut)]
    return dict(components=rows,passed=all(x['passed'] for x in rows),design_eligible=False)


def contact_datum_diagnostic(rows,pads):
    """Isolate the moment shift of each resultant from midsurface to base.
    No change of equilibrium reference, load vector or computed resistance."""
    by={p.name:p for p in pads};out=[]
    if len(by)!=len(pads) or not rows:raise NetworkError('Estabilização T3: apoios/contacto inválidos.')
    for name,p in by.items():
        rr=[r for r in rows if r['pad']==name]
        if not rr or not isfinite(p.h) or p.h<=0:raise NetworkError('Estabilização T3: dados de contacto incompletos.')
        f=np.asarray([[r['soil_Rx_kN'],r['soil_Ry_kN'],r['soil_R_kN']] for r in rr],float)
        if not np.isfinite(f).all() or np.min(f[:,2])<-1e-7:raise NetworkError('Estabilização T3: reação inválida.')
        s=f.sum(axis=0);m=np.cross([0,0,-p.h/2],s)
        out.append(dict(pad=name,force_kN=s.tolist(),delta_z_m=-p.h/2,isolated_delta_moment_kNm=m.tolist()))
    if any(r['pad'] not in by for r in rows):raise NetworkError('Estabilização T3: apoio desconhecido.')
    return dict(pads=out,global_delta_moment_kNm=np.sum([r['isolated_delta_moment_kNm'] for r in out],axis=0).tolist(),scope='Transporte isolado de reação; não é novo modelo nem correção dos esforços. Cota de contacto por validar.',design_eligible=False)


def experimental_gate(expected=None,actual=None):
    """Permanent fail-closed gate for the current T3 research formulation.
    Evidence coverage, even if complete, is not a qualification certificate."""
    cov=coverage(expected or [],actual or [])
    rows=[dict(check='Convergência física global',standard='Critério interno',clause='Duas transições estáveis e refinamento real',status='POR VERIFICAR'),dict(check='Cortes físicos equilibrados',standard='Critério interno',clause='Fluxo contínuo e referência independente 6D',status='POR VERIFICAR'),dict(check='Referência vertical e contacto',standard='EC7',clause='6.5.3; 6.6.1–6.6.2',status='POR VERIFICAR'),dict(check='Proveniência de ações DA1',standard='EC7',clause='2.4.7.3.4.2; NA',status='POR VERIFICAR')]+pending_checks()
    return dict(status='BLOQUEADO',design_eligible=False,scope='Rede contínua experimental: resultados para auditoria, sem dimensionamento.',coverage=cov,pending=rows,windows_validated=False)
