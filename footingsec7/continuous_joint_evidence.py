"""Optional whole-network T3 joint evidence, not a resistant model.

Every physical plate and selected variant is represented, even if its region
cannot be constructed or the raw analysis is rejected. Physical shell flux,
independent external wrench and nodal cut are kept distinct. No armatures adopted.
"""
from math import isfinite
from .foundation_network import NetworkError
from .calculation_progress import report
from .network_continuous_sections import ContinuousFieldAudit,joint_region
from .continuous_physical_cuts import PhysicalCutField
from .continuous_stabilization import cut_equilibrium,component_comparison

SCOPE=('Auditoria bruta T3 dos domínios locais: equilíbrio exterior e fluxo de '
       'casca em secções físicas. Não qualifica regiões D, tensões, amarrações '
       'ou resistência EC2/EC7. Extensão de auditoria, não comprimento regulamentar.')
HEADERS=['Caso','Fundação física','Estado','Secções físicas','Secções atribuídas','Componentes comparadas','Componentes na tolerância','Motivo / âmbito']


def validate_extension(value):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not isfinite(value) or value<=0:
        raise NetworkError('Rede T3: extensão positiva de auditoria obrigatória.')
    return float(value)


def attach_joint_evidence(result,pads,beams,sources_by_case,factors,extension):
    extension=validate_extension(extension)
    planned={}
    for p in pads:
        try:planned[p.name]=(joint_region(p,pads,beams,extension),None)
        except (NetworkError,ValueError,ArithmeticError) as exc:planned[p.name]=(None,str(exc))
    # Catalogue physical terminal identities independently of the recovered rows.
    # Even a failed region must retain its expected beam terminals.
    manifest=[]
    for b in beams:
        for member in (b.start,b.end):
            plan,error=planned[member]
            port=plan[1].get(b.name) if plan is not None else None
            manifest.append(dict(member=member,beam=b.name,width_m=b.b,height_m=b.h,
                center_m=port['center'].tolist() if port is not None else None,
                axis=port['axis'].tolist() if port is not None else None,
                planning_error=error))
    result.mesh_audit['continuous_terminal_manifest']=manifest
    if result.mesh_audit.get('conforming_requested_members'):
        from .continuous_bond_evidence import archive_terminal_bond_geometry
        archive_terminal_bond_geometry(result,pads,beams)
    totals=dict(expected=len(pads)*len(result.cases),physical=0,within=0,blocked=0,compared_components=0,within_components=0,conforming_expected=0,conforming_equilibrated=0,conforming_flux_compared=0,conforming_flux_within=0)
    requested=set(result.mesh_audit.get("conforming_requested_members",[]))
    planned_conforming=set(result.mesh_audit.get("conforming_planned_members",[]))
    for i,c in enumerate(result.cases):
        rows=[];key=(c.case,c.kind);reason=None;trace_error=None
        if c.status!='VERIFICAR':reason=c.reason or 'Caso sem resposta.'
        else:
            try:
                ext=ContinuousFieldAudit(dict(mesh_audit=result.mesh_audit),vars(c),pads,beams,sources_by_case[key],factors[key])
            except (NetworkError,ValueError,KeyError,ArithmeticError) as exc:reason=str(exc)
            if reason is None:
                try:trace=PhysicalCutField(c.nodal_equilibrium['continuous_field'],pads[0].h)
                except (NetworkError,ValueError,KeyError,ArithmeticError) as exc:trace_error=str(exc)
        for p in pads:
            report('Auditoria física das ligações T3',i*len(pads)+len(rows),totals['expected'],f'{c.case} · {p.name}')
            plan,error=planned[p.name]
            row=dict(member=p.name,case=c.case,kind=c.kind,extension_m=extension,status='BLOQUEADO',reason=reason or error,design_eligible=False)
            if trace_error and not reason and not error:row['reason']=trace_error
            if reason is None and error is None and trace_error is None:
                try:
                    region,ports=plan;origin=[p.x,p.y]
                    volume=ext.control_volume(region,ports,origin)
                    flux=trace.region(ports,origin,volume['physical_external'])
                    check=cut_equilibrium(flux)
                    row.update(control_volume=volume,physical_flux=flux,comparison=check,port_count=len(ports),attributed_ports=sum(v['mixed_elements']>0 for v in volume['ports']),compared_components=len(check['components']),within_components=sum(v['passed'] for v in check['components']),status='RESULTANTES — POR VERIFICAR',reason=SCOPE)
                    totals['physical']+=1;totals['within']+=int(check['passed'] and volume['all_ports_attributed']);totals['compared_components']+=row['compared_components'];totals['within_components']+=row['within_components']
                except (NetworkError,ValueError,KeyError,ArithmeticError) as exc:row['reason']=str(exc)
            if p.name in requested:
                totals['conforming_expected']+=1
                row['conforming']=dict(equilibrium_ok=False,reason=reason or error or 'Secção conforme não planeada.',design_eligible=False)
                if reason is None and error is None and p.name in planned_conforming:
                    try:row['conforming']=ext.conforming_volume(plan[0],plan[1],[p.x,p.y])
                    except (NetworkError,ValueError,KeyError,ArithmeticError) as exc:row['conforming']['reason']=str(exc)
                from .continuous_stm_reference import attach_reference
                if plan is not None:
                    attach_reference(row,plan[0],[p.x,p.y],plan[1],p.h)
                else:
                    row['stm_reference']=dict(status='BLOQUEADO',reason=error,ports=[],design_eligible=False)
                totals['conforming_equilibrated']+=int(row['conforming']['equilibrium_ok'])
                if row['conforming']['equilibrium_ok'] and row.get('physical_flux'):
                    raw={v['beam']:v for v in row['physical_flux']['ports']}
                    for port in row['conforming']['ports']:
                        if port['beam'] not in raw:continue
                        v=raw[port['beam']]
                        port['flux_comparison']=[dict(component=k,**component_comparison(a,b)) for k,a,b in zip(('Fx','Fy','Fz','Mx','My','Mz'),port['wrench'],v['inside_wrench'])]
                        totals['conforming_flux_compared']+=len(port['flux_comparison'])
                        totals['conforming_flux_within']+=sum(int(x['passed']) for x in port['flux_comparison'])
            if row['status']=='BLOQUEADO':totals['blocked']+=1
            rows.append(row)
        c.nodal_equilibrium['continuous_joint_evidence']=rows
    result.mesh_audit['continuous_joint_evidence']=dict(**totals,extension_m=extension,scope=SCOPE,design_eligible=False)


def evidence_rows(result):
    for c in result.cases:
        for row in c.nodal_equilibrium.get('continuous_joint_evidence',[]):
            yield [c.case,row['member'],row['status'],row.get('port_count'),row.get('attributed_ports'),row.get('compared_components'),row.get('within_components'),(row.get('reason') or '')+(' | Fronteira conforme: '+('equilíbrio nodal satisfeito' if row['conforming']['equilibrium_ok'] else row['conforming']['reason']) if 'conforming' in row else '')]


CONFORMING_HEADERS=['Caso','Fundação física','Secção','Componente','Unidade','Resultante nodal','Fluxo de casca','Diferença absoluta','Tolerância interna','Estado']

def conforming_rows(result):
    """One row per component, with explicit blocked/unavailable entries."""
    for c in result.cases:
        for row in c.nodal_equilibrium.get('continuous_joint_evidence',[]):
            v=row.get('conforming')
            if v is None:continue
            if not v['equilibrium_ok']:
                yield [c.case,row['member'],None,None,None,None,None,None,None,v['reason']];continue
            for port in v['ports']:
                cmp={x['component']:x for x in port.get('flux_comparison',[])}
                for k,a in zip(('Fx','Fy','Fz','Mx','My','Mz'),port['wrench']):
                    q=cmp.get(k,{})
                    yield [c.case,row['member'],port['beam'],k,'kN' if k.startswith('F') else 'kNm',a,q.get('after'),q.get('error'),q.get('limit'),'POR VERIFICAR — '+('diferença na tolerância' if q.get('passed') else 'diferença fora da tolerância') if q else 'Fluxo não recuperado — POR VERIFICAR']
