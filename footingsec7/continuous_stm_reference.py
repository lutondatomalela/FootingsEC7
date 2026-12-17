"""Physical T3 -> explicit common STM boundary reference (audit only).

Preserves individual terminal wrenches at their own origins and separately
reconstructs the exterior action of the control region. No topology, stress
field or nodal faces inferred from the six components. Coordinates of an
explicit STM are relative to the archived region origin (global axes).
"""
from collections import Counter
from math import isfinite
import numpy as np
from shapely.geometry import Polygon, Point
from .variant_coverage import compare_variant_ids

SCOPE=('Referência para STM explícito: ações exteriores e torsor de cada terminal '
       'conforme preservados. Não determina distribuição de forças, escoras, '
       'áreas nodais, tirantes ou armaduras; não qualifica a região D.')
HEADERS=['Caso','Fundação física','Terminais previstos','Terminais recuperados','Estado','Motivo / âmbito']
LOAD_HEADERS=['Caso','Fundação física','Origem das ações','Fx (kN)','Fy (kN)','Fz (kN)','Mx (kNm)','My (kNm)','Mz (kNm)']
PORT_HEADERS=['Caso','Fundação física','Viga','Fx (kN)','Fy (kN)','Fz (kN)','Mx (kNm)','My (kNm)','Mz (kNm)','Origem x (m)','Origem y (m)']


def _vec(value,n):
    a=np.asarray(value,dtype=float)
    if a.shape!=(n,) or not np.isfinite(a).all():raise ValueError('Referência STM: vetor inválido.')
    return a


def _compare(a,b):
    a,b=_vec(a,6),_vec(b,6)
    err=abs(a-b)
    tol=np.r_[np.repeat(max(1e-7,1e-8*max(1.,np.max(abs(b[:3])))),3),np.repeat(max(1e-7,1e-8*max(1.,np.max(abs(b[3:])))),3)]
    return bool(np.all(err<=tol))


def _shift(w,at,origin):
    w=_vec(w,6);return np.r_[w[:3],w[3:]+np.cross(np.r_[_vec(at,2)-_vec(origin,2),0.],w[:3])]


def reference(region,origin,expected_ports,conforming,height,*,case,kind):
    """Use exactly the solver's region and conforming terminal manifest."""
    if not isinstance(case,str) or not case.strip() or not isinstance(kind,str) or not kind.strip():raise ValueError('Referência STM: identidade de ação inválida.')
    o=_vec(origin,2)
    if not isinstance(region,Polygon) or not region.is_valid or region.is_empty or region.interiors:
        raise ValueError('Referência STM: região simples sem vazios necessária para este verificador.')
    if not isfinite(height) or height<=0:raise ValueError('Referência STM: altura inválida.')
    if conforming.get('equilibrium_ok') is not True:raise ValueError('Referência STM: equilíbrio conforme não demonstrado.')
    ports=conforming.get('ports',[])
    if not expected_ports or Counter(p['beam'] for p in ports)!=Counter(expected_ports.keys()) or len(set(expected_ports))!=len(expected_ports):
        raise ValueError('Referência STM: cadastro de terminais incompleto/repetido.')
    total=np.zeros(6);rows=[]
    for p in ports:
        k=p['beam'];e=expected_ports[k];c=_vec(p['center_m'],2);u=_vec(p['axis'],2);w=_vec(p['wrench'],6)
        width=float(p['width_m']);h=float(p['height_m'])
        if abs(np.linalg.norm(u)-1)>1e-8 or not isfinite(width) or width<=0 or h!=height or not np.allclose(c,e['center'],rtol=0,atol=1e-8) or not np.allclose(u,e['axis'],rtol=0,atol=1e-8) or abs(width-e['width'])>1e-8:
            raise ValueError('Referência STM: geometria de terminal incoerente.')
        total+=_shift(w,c,o)
        rows.append(dict(beam=k,center_m=c.tolist(),axis=u.tolist(),width_m=width,height_m=h,wrench=w.tolist()))
    ext=_vec(conforming['physical_external'],6);applied=_vec(conforming['physical_applied'],6);ground=_vec(conforming['physical_contact_quadrature'],6)
    if not _compare(applied+ground,ext):raise ValueError('Referência STM: partições exteriores incoerentes.')
    if not _compare(total,conforming['trace_wrench']) or not _compare(total,-ext):raise ValueError('Referência STM: equilíbrio dos terminais incoerente.')
    return dict(case=case,kind=kind,origin_m=o.tolist(),footprint_local_m=(np.asarray(region.exterior.coords)[:-1]-o).tolist(),height_m=float(height),physical_external=ext.tolist(),physical_applied=applied.tolist(),physical_contact_quadrature=ground.tolist(),ports=rows,status='REFERÊNCIA 6D — TOPOLOGIA POR DEFINIR',design_eligible=False,scope=SCOPE)


def attach_reference(row,region,origin,ports,height):
    try:row['stm_reference']=reference(region,origin,ports,row['conforming'],height,case=row['case'],kind=row['kind'])
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
        row['stm_reference']=dict(status='BLOQUEADO',reason=str(exc),ports=[],design_eligible=False)


def _nodal_wrench(nodes,loads,at):
    if not isinstance(loads,dict) or set(loads)-set(nodes):raise ValueError('STM: ações em nós desconhecidos.')
    w=np.zeros(6)
    for k,value in loads.items():
        f=_vec(value,3);w[:3]+=f;w[3:]+=np.cross(nodes[k]-at,f)
    return w


def explicit_case(ref, nodes, case, *, port_loads, applied_loads, ground_loads, external_faces):
    """Prepare one case for existing common STM verifier; reject any swapped,
    missing or unbalanced port even if its aggregate resultant is correct.
    Interior load distribution still requires independent physical evidence.
    """
    if ref.get('status')!='REFERÊNCIA 6D — TOPOLOGIA POR DEFINIR' or ref.get('kind')!='ELU' or ref.get('case')!=case:raise ValueError('STM: referência física ELU ausente ou incoerente.')
    o=_vec(ref['origin_m'],2);xyz={k:_vec(v,3) for k,v in nodes.items()};h=float(ref['height_m'])
    poly=Polygon(ref['footprint_local_m'])
    if not xyz or any(not poly.buffer(1e-7).covers(Point(p[:2])) or abs(p[2])>h/2+1e-7 for p in xyz.values()):raise ValueError('STM: nó fora do domínio físico.')
    ports={p['beam']:p for p in ref['ports']}
    if len(ports)!=len(ref['ports']) or set(port_loads)!=set(ports):raise ValueError('STM: cobertura individual dos terminais incompleta.')
    if set(applied_loads)&set(ground_loads):raise ValueError('STM: não colapsar ações aplicadas e reações no mesmo nó.')
    if not _compare(_nodal_wrench(xyz,applied_loads,np.zeros(3)),ref['physical_applied']):raise ValueError('STM: ações aplicadas não reproduzidas.')
    if not _compare(_nodal_wrench(xyz,ground_loads,np.zeros(3)),ref['physical_contact_quadrature']):raise ValueError('STM: reações do terreno não reproduzidas.')
    interior_loads={**applied_loads,**ground_loads}
    boundary={};checks=[]
    for k,p in ports.items():
        at=np.r_[_vec(p['center_m'],2)-o,0.];u=_vec(p['axis'],2);v=np.array([-u[1],u[0]])
        values=port_loads[k];w=_nodal_wrench(xyz,values,at)
        if not values or not _compare(w,p['wrench']):raise ValueError(f'STM: torsor do terminal {k} não reproduzido.')
        for n,f in values.items():
            q=xyz[n]-at
            if abs(q[:2]@u)>1e-7 or abs(q[:2]@v)>p['width_m']/2+1e-7 or abs(q[2])>h/2+1e-7:raise ValueError(f'STM: força fora da secção física {k}.')
            if n in boundary or n in interior_loads:raise ValueError('STM: nó de terminal reutilizado em outra partição.')
            # The existing explicit verifier admits compressive exterior faces.
            # Require their geometry to be on this particular physical port,
            # rather than permitting an equally balanced but displaced face.
            for face in external_faces.get(n,[]):
                normal=_vec(face['inward_normal'],3)
                if np.linalg.norm(normal+np.r_[u,0.])>1e-8:raise ValueError(f'STM: normal interior incompatível com terminal {k}.')
                for vertex in face['vertices_xyz']:
                    qv=_vec(vertex,3)-at
                    if abs(qv[:2]@u)>1e-7 or abs(qv[:2]@v)>p['width_m']/2+1e-7 or abs(qv[2])>h/2+1e-7:
                        raise ValueError(f'STM: face exterior fora da secção física {k}.')
            boundary[n]=_vec(f,3).tolist()
        checks.append(dict(beam=k,reference=p['wrench'],reconstructed=w.tolist()))
    ext=_vec(ref['physical_external'],6)
    if not _compare(_nodal_wrench(xyz,boundary,np.zeros(3)),-ext):raise ValueError('STM: equilíbrio global da fronteira não demonstrado.')
    return dict(case=case,interior_loads=interior_loads,boundary_loads=boundary,external_faces=external_faces,detail=dict(volume_wrench_6d_local=ext.tolist(),required_boundary_wrench_6d_local=(-ext).tolist()),terminal_checks=checks)


def solve_explicit_common(refs,nodes,members,geometry,materials,cases,*,expected_case_ids):
    """One independently declared physical topology, exact case/port scope.
    Uses the existing EC2 6.5/8.4 verifier. No automatic candidate adoption.
    """
    ids=[(str(c['case']),'ELU') for c in cases];expected=[(str(k),'ELU') for k in expected_case_ids]
    if not compare_variant_ids(expected,ids)['variant_identity_ok'] or set(refs)!=set(expected_case_ids):raise ValueError('STM: cobertura das variantes incompleta.')
    first=refs[expected_case_ids[0]];shape=lambda r:(r['origin_m'],r['footprint_local_m'],r['height_m'],[(p['beam'],p['center_m'],p['axis'],p['width_m'],p['height_m']) for p in r['ports']])
    if any(shape(v)!=shape(first) for v in refs.values()):raise ValueError('STM: geometria alterada entre combinações.')
    physical=Polygon(first['footprint_local_m']);proposed=Polygon(geometry['footprint'])
    h=first['height_m']
    if not proposed.is_valid or physical.symmetric_difference(proposed).area>1e-8 or abs(geometry['z_bottom_m']+h/2)>1e-8 or abs(geometry['z_top_m']-h/2)>1e-8:raise ValueError('STM: domínio declarado não coincide com o domínio físico.')
    prepared=[explicit_case(refs[c['case']],nodes,c['case'],port_loads=c['port_loads'],applied_loads=c['applied_loads'],ground_loads=c['ground_loads'],external_faces=c['external_faces']) for c in cases]
    from .stm_common_topology import solve_common_topology
    out=solve_common_topology(nodes,members,geometry,materials,prepared,expected_case_ids=expected_case_ids)
    out.update(design_eligible=False,terminal_checks=[dict(case=c['case'],ports=c['terminal_checks']) for c in prepared],scope=SCOPE)
    return out


def summary_rows(result):
    for c in result.cases:
        for r in c.nodal_equilibrium.get('continuous_joint_evidence',[]):
            if 'stm_reference' not in r:continue
            v=r['stm_reference'];yield [c.case,r['member'],r.get('port_count'),len(v['ports']),v['status'],v.get('reason',SCOPE)]


def port_rows(result):
    for c in result.cases:
        for r in c.nodal_equilibrium.get('continuous_joint_evidence',[]):
            for p in r.get('stm_reference',{}).get('ports',[]):yield [c.case,r['member'],p['beam'],*p['wrench'],*p['center_m']]


def load_rows(result):
    for c in result.cases:
        for r in c.nodal_equilibrium.get('continuous_joint_evidence',[]):
            v=r.get('stm_reference',{})
            if v.get('status')=='REFERÊNCIA 6D — TOPOLOGIA POR DEFINIR':
                for k,desc in [('physical_applied','Ações aplicadas e peso'),('physical_contact_quadrature','Reações do terreno')]:
                    yield [c.case,r['member'],desc,*v[k]]
