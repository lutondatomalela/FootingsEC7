"""Independent Winkler pressure reconstruction for the raw T3 solver.

Compare the exact positive part of the linear structural displacement field
against the discrete contact quadrature. Neither is an EC7 design approval.
Raw response checkpoints remain separate from this post-processing evidence.
"""
from math import isfinite
from .foundation_network import NetworkError
from .network_continuous_convergence import summarize_case

SCOPE=('Pressão efetiva reconstruída no plano médio e pressão amostrada nos '
       'pontos de contacto. Reconstrução independente da quadratura de contacto; '
       'não é resistência GEO nem substitui convergência e caracterização do terreno.')
HEADERS=['Caso','Fundação física','Estado','q amostrada (kPa)','q reconstruída (kPa)',
         'Rz contacto (kN)','Rz reconstruída (kN)','Diferença Rz (kN)',
         'w amostrado (mm)','w reconstruído (mm)','Contacto amostrado (%)',
         'Contacto reconstruído (%)','Observação']


def attach_pressure_evidence(result,pads):
    """Keep raw numerical status unchanged; absence of evidence is explicit.

    Call also on reused raw results; no copy of full field and no self-reference
    to mesh_audit in the attached records. Store summary provenance for later
    cross-mesh comparison; all data are still private project results.
    """
    audit=result.mesh_audit
    accepted=0;failed=0
    for c in result.cases:
        if c.status!='VERIFICAR':
            c.nodal_equilibrium['continuous_pressure_evidence']=dict(status='BLOQUEADO',reason=c.reason or 'Caso não resolvido.',design_eligible=False)
            failed+=1;continue
        try:
            summary=summarize_case(dict(cases=[vars(c)],mesh_audit=audit),c.case,pads)
            summary.pop('mesh')
            if summary.get('contact_dofs') not in (3,6):raise NetworkError('Graus de liberdade do contacto não documentados.')
            for name,m in summary['metrics'].items():
                ks=summary['properties'][name][4]
                if not isfinite(ks) or ks<=0:raise NetworkError('Coeficiente de reação vertical inválido.')
                m['reconstructed_settlement_max_mm']=float(m['q_peak_kPa']*1000/ks)
            summary.update(status='RECONSTRUÍDA — POR VERIFICAR',reason=SCOPE)
        except (NetworkError,KeyError,ValueError,TypeError,ArithmeticError) as exc:
            summary=dict(status='BLOQUEADO',reason=str(exc),design_eligible=False);failed+=1
        else:accepted+=1
        c.nodal_equilibrium['continuous_pressure_evidence']=summary
    audit['continuous_pressure_evidence']=dict(available_cases=accepted,blocked_cases=failed,scope=SCOPE,design_eligible=False)


def evidence_rows(result):
    for c in result.cases:
        a=c.nodal_equilibrium.get('continuous_pressure_evidence')
        if a is None:continue
        if a.get('status')!='RECONSTRUÍDA — POR VERIFICAR':
            yield [c.case,None,a.get('status','BLOQUEADO')]+[None]*9+[a.get('reason')];continue
        for name,m in a['metrics'].items():
            yield [c.case,name,a['status'],m['sample_q_max_kPa'],m['q_peak_kPa'],
                   m['ground_wrench'][2],m['Rz_kN'],m['reconstruction_Rz_error_kN'],
                   m['sample_settlement_max_mm'],m['reconstructed_settlement_max_mm'],
                   100*m['sample_contact_fraction'],100*m['contact_fraction'],SCOPE]


def raw_solved(c):
    """Raw experimental numerical evidence, never a conventional design case."""
    a=c.nodal_equilibrium
    return (c.status=='VERIFICAR' and not c.pads and not c.beam_actions
            and a.get('design_eligible') is False and bool(a.get('continuous_field')))
