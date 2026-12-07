"""Integrated stabilization report from real T3 fields; no design authorization."""
import argparse,sys,json,hashlib
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from auditar_regulamento_continuo import read,digest,expected_variants,table
from footingsec7.data import ProjectData,VERSION
from footingsec7.foundation_network import NetworkPad,NetworkBeam
from footingsec7.network_opensees3d import NetworkSpatialAction
from footingsec7.network_continuous_sections import ContinuousFieldAudit,joint_region
from footingsec7.continuous_physical_cuts import PhysicalCutField
from footingsec7.network_continuous_convergence import summarize_case,assess_series
from footingsec7.continuous_stabilization import experimental_gate,compare_penalty,cut_equilibrium,contact_datum_diagnostic
from footingsec7.continuous_regulatory import EC2,EC7,service_screen


def build(project_path,capture_path,paths,sapatas,penalty_path=None):
    p=ProjectData.from_dict(read(project_path));d=read(capture_path);sha=digest(project_path);expected,reg=expected_variants(p,d);pads=[NetworkPad(**r) for r in d['pads']];beams=[NetworkBeam(**r) for r in d['beams']];src=[NetworkSpatialAction(**s) for s in d['sources']];fac={(a,b):c for a,b,c in d['factors']};by={x.name:x for x in pads};depths=[r.get('geometry',r.get('extended',{})).get('D') for r in reg];dry=all(isinstance(v,(float,int)) and 0<v<p.soil.water_table_depth for v in depths)
    if len(set(sapatas))!=len(sapatas) or not all(n in by for n in sapatas):raise ValueError('Sapatas inválidas ou duplicadas.')
    def analyze(path):
        raw=read(path);r=raw.get('result',raw)
        if raw.get('input_sha256',sha)!=sha:raise ValueError('Resultado de outro projeto.')
        rows=[]
        for c in r['cases']:
            if c['status']!='VERIFICAR':continue
            key=c['case'],c['kind']
            if key not in fac or key not in expected:raise ValueError('Variante não catalogada.')
            a=ContinuousFieldAudit(r,c,pads,beams,[s for s in src if (s.case,s.kind)==key],fac[key]);f=PhysicalCutField(c['nodal_equilibrium']['continuous_field'],pads[0].h);regions=[]
            for name in sapatas:
                pad=by[name]
                for e in (.3,.5,.7):
                    region,ports=joint_region(pad,pads,beams,e);q=a.control_volume(region,ports,[pad.x,pad.y]);z=f.region(ports,[pad.x,pad.y],q['physical_quadrature_external']);z.update(pad=name,extension_m=e,discrete=q,physical_normal_reconstruction_residual=(np.asarray(q['physical_external'])+z['trace_wrench']).tolist());z['equilibrium']=cut_equilibrium(z);regions.append(z)
            summary=summarize_case(r,key[0],pads);rows.append(dict(case=key[0],kind=key[1],file=path.name,file_sha256=digest(path),input_sha256=raw.get('input_sha256'),mesh_sha256=r['mesh_audit']['mesh_sha256'],nodal_residual=a.nodal_residual_max,element_residual=a.element_residual_max,verified_sources=a.verified_source_count,translation_residual_max=np.max(f.trans_errors,axis=0).tolist(),shear_factor_range=[min(t.shear_factor for t in f.triangles),max(t.shear_factor for t in f.triangles)],regions=regions,summary=summary,datum=contact_datum_diagnostic(c['contact_points'],pads),service=service_screen(summary,p.soil,dry_base_confirmed=dry),timings=c['nodal_equilibrium'].get('phase_timings_s'),max_embedding_gap_m=c['nodal_equilibrium']['max_embedding_gap_m'],design_eligible=False))
        return rows
    rows=[row for path in paths for row in analyze(path)];keys=[(r['case'],r['kind']) for r in rows]
    if len(set(keys))!=len(keys):raise ValueError('Selecionar apenas uma resposta de referência por variante.')
    penalty=None;comparison=[]
    if penalty_path:
        comparison=analyze(penalty_path)
        if len(comparison)!=1:raise ValueError('Selecionar exatamente uma resposta para a penalização.')
        r=comparison[0];ref=[x for x in rows if (x['case'],x['kind'])==(r['case'],r['kind'])]
        if len(ref)!=1:raise ValueError('Resposta base de penalização ausente.')
        penalty=compare_penalty(ref[0]['summary'],r['summary']);penalty['max_gap_m']=[ref[0]['max_embedding_gap_m'],r['max_embedding_gap_m']]
    gate=experimental_gate(expected,keys);gate['coverage_scope']='Cadastro integral';gate['da1_action_generation_documented']=bool(p.reaction_table.da1_generation_reference)
    return dict(version=VERSION,project_sha256=sha,inputs_sha256=digest(capture_path),status='BLOQUEADO',design_eligible=False,standards=[EC2,EC7],qualification=gate,results=rows,penalty=penalty,penalty_response=comparison)


def render(r):
    rows=r['results'];reg=[dict(pad=z['pad'],case=c['case'],extension_m=z['extension_m'],Fx=z['physical_residual'][0],Fy=z['physical_residual'][1],Fz=z['physical_residual'][2],Mx=z['physical_residual'][3],My=z['physical_residual'][4],Mz=z['physical_residual'][5],pass_internal=z['equilibrium']['passed']) for c in rows for z in c['regions']];p=r['qualification'];cov=p['coverage'];lines=['# FootingsEC7 — Auditoria integrada de estabilização','**BLOQUEADO — não autoriza dimensionamento.**',*r['standards'],f'Cobertura: {cov["actual"]}/{cov["expected"]}. As tolerâncias de corte (5%, piso 0,1 kN/kNm) são internas, não regulamentares.','## Cortes físicos — resíduos de equilíbrio',table(['pad','case','extension_m','Fx','Fy','Fz','Mx','My','Mz','pass_internal'],reg),'Forças em kN, momentos em kNm. A recuperação afim não é um campo estaticamente admissível demonstrado.','## Referência vertical — transporte isolado (não recalculado)',table(['case','delta_Mx','delta_My'],[dict(case=c['case'],delta_Mx=c['datum']['global_delta_moment_kNm'][0],delta_My=c['datum']['global_delta_moment_kNm'][1]) for c in rows]),'EC7 §6.5.3, §6.6.1–6.6.2: validar contacto e alturas físicas; não é correção de resistência.','## Critérios ELS introduzidos',table(['pad','case','check','value','limit','unit','utilization','status'],[z for c in rows for z in c['service']]),'## Qualificações pendentes',table(['check','standard','clause','status'],p['pending']),'## Proveniência',f'Projeto SHA-256: `{r["project_sha256"]}`',f'Captura SHA-256: `{r["inputs_sha256"]}`',table(['case','kind','file','file_sha256','mesh_sha256'],rows)]
    if r['penalty']:
        q=r['penalty'];lines.extend(['## Sensibilidade da penalização',f'{q["passed_count"]}/{q["count"]} comparações dentro da tolerância interna. Não qualifica outras malhas, casos ou alturas de contacto.'])
    return '\n\n'.join(lines)+'\n'


def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('projeto',type=Path);a.add_argument('captura',type=Path);a.add_argument('saida',type=Path);a.add_argument('--resultados',nargs='+',required=True,type=Path);a.add_argument('--sapatas',nargs='+',required=True);a.add_argument('--penalizacao',type=Path);v=a.parse_args();md=v.saida.with_suffix('.md')
    if v.saida.suffix!='.json' or v.saida.exists() or md.exists():a.error('Indicar novo ficheiro JSON.')
    r=build(v.projeto,v.captura,v.resultados,v.sapatas,v.penalizacao);v.saida.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');md.write_text(render(r),encoding='utf-8');print(r['status'],r['qualification']['coverage']['actual'],r['qualification']['coverage']['expected'])
if __name__=='__main__':main()
