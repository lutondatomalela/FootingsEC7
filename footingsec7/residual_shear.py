"""EC2 §6.2.2 diagnostic on straight, full-width physical cuts.
Never treat a clipped punching contour as a unidirectional beam section.
The minimum concrete expression is a reference only: local distribution,
anchorage, critical section and convergence must be established separately.
"""
from math import hypot,isfinite,sqrt
from .cut_evidence import RESULTANT,valid_resultant,checked_rows

REF='NP EN 1992-1-1:2010 §6.2.2(1), (6.2b), (6.3N)'

def compare_cut(cut,h_m,mat):
    out=dict(status='POR VERIFICAR',reference=REF,design_eligible=False,scope_status='FORA DO ÂMBITO DA COMPARAÇÃO SIMPLES')
    if cut.get('status')!=RESULTANT or not valid_resultant(cut):
        return dict(out,reason='Resultante física indisponível: '+str(cut.get('reason','sem resposta válida')))
    if cut.get('segments')!=1:
        return dict(out,reason='Secção descontínua; não distribuir o esforço pela soma de larguras.')
    d=cut.get('d_reference_m');b=cut['width_m'];n=cut['normal_global'];norm=hypot(*n)
    if not isinstance(d,(float,int)) or not all(isfinite(x) for x in (d,h_m,b,norm,mat.fck)) or not 0<d<h_m or b<=0 or norm<=0 or mat.fck<=0:
        return dict(out,reason='Geometria ou materiais inválidos.')
    if any(w is None for side in cut['sides'] for w in side['wrench_global']):
        return dict(out,reason='Torsor incompleto; esforço normal desconhecido.')
    # Opposite partitions must independently recover equal and opposite forces.
    a,z=sorted(cut['sides'],key=lambda x:x['side']);wa,wz=a['wrench_global'],z['wrench_global']
    full_equilibrium=all(abs(x+y)<=max(1e-5,1e-6*max(abs(x),abs(y))) for x,y in zip(wa,wz))
    if not full_equilibrium:
        # Do not qualify a section from a force-only reconstruction. Permit
        # a separate minimum-reference comparison ONLY if all three forces
        # balance and the moment mismatch is explained by the documented
        # spring-cell centroid reconstruction, not missing applied actions.
        disc,rec=cut.get('equilibrium_discrete'),cut.get('reconstruction_error')
        def vector(v):return isinstance(v,(list,tuple)) and len(v)==6 and all(isinstance(x,(int,float)) and not isinstance(x,bool) and isfinite(x) for x in v)
        if not (vector(disc) and vector(rec)):
            return dict(out,reason='Partições não equilibradas no mesmo referencial.')
        ftol=max(1e-5,1e-6*max(1.,*(abs(v) for v in (*wa[:3],*wz[:3]))))
        mtol=max(1e-5,1e-6*max(1.,*(abs(v) for v in (*wa[3:],*wz[3:]))))
        if (any(abs(x+y)>max(1e-5,1e-6*max(abs(x),abs(y))) for x,y in zip(wa[:3],wz[:3]))
            or any(abs(x)>ftol for x in disc[:3]) or any(abs(x)>mtol for x in disc[3:]) or any(abs(x)>ftol for x in rec[:3])
            or any(abs(wa[i]+wz[i]-rec[i])>mtol for i in range(3,6))):
            return dict(out,reason='Partições não equilibradas no mesmo referencial.')
    out.update(equilibrium_6d=full_equilibrium,force_only_reference=not full_equilibrium,
               scope_status='TRIAGEM — NÃO CONSTITUI VERIFICAÇÃO RESISTENTE' if not full_equilibrium else 'COMPARAÇÃO INTEGRAL — PORMENOR POR VERIFICAR')
    # An external force pointing away from the cut is section tension.
    ne=min(-s['side']*(s['wrench_global'][0]*n[0]+s['wrench_global'][1]*n[1])/norm for s in (a,z))
    sigma=min(0.,ne/(1000*b*h_m))  # kN / m² -> MPa; no compression credit
    k=min(2.,1+sqrt(200/(1000*d)));vmin=.035*k**1.5*sqrt(mat.fck)
    vrd=vmin+.15*sigma
    ved=max(abs(a['V_signed_kN']),abs(z['V_signed_kN']))
    resistance=max(0.,vrd)*b*d*1000
    return dict(out,reason=('Equilíbrio de forças demonstrado; momentos com erro de reconstrução identificado. ' if not full_equilibrium else '')+'Referência mínima, sem crédito de Asl ou compressão; distribuição local, armadura, amarração, posição crítica e convergência por demonstrar.',VEd_kN=ved,VRdc_min_reference_kN=resistance,comparison_ratio=ved/resistance if resistance>0 else None,comparison='EXCEDE REFERÊNCIA MÍNIMA' if ved>resistance else 'NÃO EXCEDE REFERÊNCIA MÍNIMA',sigma_cp_used_MPa=sigma,NEd_compression_kN=ne,bw_m=b,d_m=d,k=k,vmin_MPa=vmin,source_cut=cut.get('id'),wrenches=[a['wrench_global'],z['wrench_global']])

def attach_residual_shear(result,pads,project):
    manifest=result.mesh_audit.get('physical_cut_manifest')
    heights={p.name:p.h for p in pads}
    for c in result.cases:
        if c.kind!='ELU' or c.status!='VERIFICAR':continue
        ha=c.horizontal_audit;rows=checked_rows(ha.get('physical_plate_cuts',[]),manifest)
        index={}
        for r in rows:
            index.setdefault((r.get('physical_element'),r.get('member')),[]).append(r)
        out=[]
        for v in ha.get('punching_details',[]):
            if v.get('unqualified_contour') is None:continue
            physical,member,node=v['physical_element'],v['element'],v['node']
            candidates=[r for r in index.get((physical,member),[]) if str(r.get('id','')).startswith('pilar '+str(node)+'/')]
            base=dict(element=member,physical_element=physical,support_node=node,case=c.case)
            if not candidates or member not in heights:
                out.append(dict(base,status='POR VERIFICAR',design_eligible=False,reference=REF,reason='Sem secção física correspondente ao apoio.'));continue
            for r in candidates:
                out.append(dict(base,station=r.get('id'),location=r.get('location'),**compare_cut(r,heights[member],project.materials)))
        if out:ha['residual_shear_checks']=out
