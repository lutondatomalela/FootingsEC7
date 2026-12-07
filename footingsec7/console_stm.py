"""Restricted planar strut-and-tie candidate for an independent exterior console.

Only a one-signed upward net vertical loading on a real free exterior is
admissible. The equivalent resultant is placed at its centroid on the lower
node line. The internal lever arm is a declared 0.9d hypothesis. The two
forces at the column-face plane represent the required boundary transfer,
NOT forces at two independently supported nodes in the actual structure.
No automatic strut/node areas, spreading reinforcement or bond credit.
"""
from math import hypot,isfinite
import numpy as np
from .foundation import concrete_properties

REF='NP EN 1992-1-1:2010 §§5.6.4, 6.5.1–6.5.4, 8.4, 9.8.2.2'


def screen_console(*,V_kN,M_kNm,projection_m,d_mm,As_mm2,materials,nonnegative_pressure, width_m=None, h_m=None, effective_areas_m2=None):
    vals=(V_kN,M_kNm,projection_m,d_mm,As_mm2)
    if not all(isfinite(float(v)) for v in vals) or min(projection_m,d_mm,As_mm2)<=0:raise ValueError('Geometria/forças STM inválidas.')
    if not nonnegative_pressure or V_kN<=1e-8 or M_kNm<=1e-8:
        return dict(status='POR VERIFICAR',reason='Resultante nula/invertida ou pressão líquida com mudança de sinal; não admitir uma única biela comprimida.',reference=REF)
    l=M_kNm/V_kN;z=.9*d_mm/1000
    if not 0<l<=projection_m+1e-8:return dict(status='POR VERIFICAR',reason='Centro da resultante fora da consola.',reference=REF)
    T=V_kN*l/z;C=V_kN*hypot(l,z)/z;fyd=concrete_properties(materials)['fyd'];area=T*1000/fyd
    # x,z coordinates in the plane; node equilibrium independently assembled.
    nodes={'A':np.array([0.,z]),'B':np.array([l,0.]),'C':np.array([0.,0.])}
    loads={'A':np.array([T,-V_kN]),'B':np.array([0.,V_kN]),'C':np.array([-T,0.])}
    residual={n:f.copy() for n,f in loads.items()}
    for i,j,force in [('A','B',-C),('B','C',T)]:
        u=nodes[j]-nodes[i];u=u/np.linalg.norm(u);residual[i]+=force*u;residual[j]-=force*u
    maxres=max(float(np.linalg.norm(v)) for v in residual.values())
    cut_moment=T*z
    status='CANDIDATO DESFAVORÁVEL' if area>As_mm2+1e-8 else 'TIRANTE — COMPARAÇÃO CONDICIONAL; REGIÃO D POR VERIFICAR'
    compression=console_compression(V_kN=V_kN,T_kN=T,C_kN=C,projection_m=projection_m,resultant_distance_m=l,z_m=z,materials=materials,width_m=width_m,h_m=h_m,effective_areas_m2=effective_areas_m2)
    if compression['status']=='CANDIDATO DESFAVORÁVEL':status='CANDIDATO DESFAVORÁVEL'
    return dict(compression=compression,status=status,reference=REF,reason='Modelo plano vertical da consola; não comprova resistência de bielas, faces nodais, amarração ou distribuição transversal.',V_kN=V_kN,M_kNm=M_kNm,projection_m=projection_m,resultant_distance_m=l,z_assumed_m=z,tie_kN=T,strut_kN=C,tie_As_required_mm2=area,tie_As_candidate_mm2=As_mm2,tie_utilization=area/As_mm2,cut_moment_kNm=cut_moment,moment_residual_kNm=cut_moment-M_kNm,max_node_residual_kN=maxres,nodes_xz_m={k:v.tolist() for k,v in nodes.items()},external_forces_xz_kN={k:v.tolist() for k,v in loads.items()},members=[dict(i='A',j='B',N_kN=-C),dict(i='B',j='C',N_kN=T)],pending=['Área efetiva da biela e resistência nodal','Armaduras de dispersão transversal','Compatibilidade 3D e continuidade no pilar','Amarração do tirante em ambos os nós','Transferência de membrana, torção e esforço transverso','Convergência da malha'])


def console_compression(*,V_kN,T_kN,C_kN,projection_m,resultant_distance_m,z_m,materials,width_m=None,h_m=None,effective_areas_m2=None):
    """Required effective compression areas, and conditional checks ONLY on declared areas.

    Node A is an equivalent boundary wrench, not a physical CCC node. Node B
    has one tie and two compression faces (CCT). Node C is a tie boundary;
    neither boundary at the column face is a verified physical nodal zone.
    Geometric maxima are necessary bounds, never assumed effective areas.
    """
    fck=materials.fck;fcd=concrete_properties(materials)['fcd'];nu=1-fck/250
    if not all(isfinite(float(x)) and x>0 for x in (fck,fcd,nu,V_kN,T_kN,C_kN,projection_m,resultant_distance_m,z_m)) or not 12<=fck<=90:raise ValueError('Compressão STM: domínio de materiais/forças inválido.')
    definitions={'strut':(C_kN,.6*nu*fcd,'6.56 — biela com tração transversal'),
                 'B_soil':(V_kN,.85*nu*fcd,'6.61 — face de reação vertical do nó CCT (plano horizontal)'),
                 'B_strut':(C_kN,.85*nu*fcd,'6.61 — face oblíqua do nó CCT'),
                 'A_boundary':(C_kN,nu*fcd,'6.60 — hipótese CCC da resultante de fronteira; nó real por definir')}
    areas={} if effective_areas_m2 is None else effective_areas_m2
    if not isinstance(areas,dict) or set(areas)-set(definitions):raise ValueError('Áreas efetivas STM inválidas.')
    bounds={}
    if width_m is not None or h_m is not None:
        if width_m is None or h_m is None or not all(isfinite(float(x)) and x>0 for x in (width_m,h_m)):raise ValueError('Geometria de envolvente STM inválida.')
        L=hypot(resultant_distance_m,z_m)
        bounds['strut']=width_m*min(projection_m*L/z_m,h_m*L/resultant_distance_m)
        bounds['B_soil']=width_m*projection_m
    rows=[];bad=False
    for key,(force,ref,clause) in definitions.items():
        required=force/(1000*ref);area=areas.get(key);bound=bounds.get(key)
        if area is not None:
            try:area=float(area)
            except (TypeError,ValueError,OverflowError) as exc:raise ValueError('Área efetiva inválida: '+key) from exc
            if not isfinite(area) or area<=0 or (bound is not None and area>bound+1e-9):raise ValueError('Área efetiva incompatível com geometria STM: '+key)
        stress=force/(1000*area) if area is not None else None
        ratio=stress/ref if stress is not None else None
        bound_ratio=required/bound if bound is not None else None
        fail=(ratio is not None and ratio>1+1e-9) or (bound_ratio is not None and bound_ratio>1+1e-9);bad|=fail
        rows.append(dict(face=key,force_kN=force,reference_MPa=ref,required_area_m2=required,required_width_at_full_plate_m=required/width_m if width_m else None,declared_area_m2=area,geometric_upper_bound_m2=bound,minimum_geometric_ratio=bound_ratio,sigma_MPa=stress,ratio=ratio,status='CANDIDATO DESFAVORÁVEL' if fail else 'POR VERIFICAR',clause=clause))
    return dict(status='CANDIDATO DESFAVORÁVEL' if bad else 'POR VERIFICAR',nu_prime=nu,fcd_MPa=fcd,faces=rows,reason='Áreas mínimas efetivas; limites geométricos não são áreas resistentes. Nó A apenas equivalente de fronteira. Sem prova das áreas, dispersão, ancoragem e geometria nodal real não há aprovação.')


def export_compression_rows(result):
    for c in result.cases:
        for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[]):
            for f in v.get('console_stm',{}).get('compression',{}).get('faces',[]):
                yield dict(caso=c.case,elemento=v['element'],corte=v['id'],**f)
