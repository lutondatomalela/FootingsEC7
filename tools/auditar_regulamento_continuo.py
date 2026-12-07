"""Conservative, traceable EC2/EC7 audit of archived T3 fields; not a design run."""
import argparse,gzip,hashlib,json,sys
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import hypot
from dataclasses import asdict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,Geometry,VERSION
from footingsec7.foundation_network import NetworkPad,NetworkBeam
from footingsec7.network_opensees3d import NetworkSpatialAction
from footingsec7.network_continuous_sections import ContinuousFieldAudit,joint_region
from footingsec7.network_continuous_convergence import summarize_case
from footingsec7.network_catalog import _entry_reactions
from footingsec7.network_geo_checks import da1_variants,validate_da1_coverage
from footingsec7.continuous_regulatory import (EC2,EC7,ec2_parameters,geo_parameters,anchorage_reference,trial_footing,punching_contours,common_beam_trials,coverage,service_screen,pending_checks)
from footingsec7.foundation import concrete_properties


def read(path):
    with (gzip.open(path,'rt',encoding='utf-8') if path.suffix=='.gz' else path.open(encoding='utf-8')) as f:return json.load(f)


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def expected_variants(project,d):
    names={r['name'] for r in d['pads']};groups={r['name']:set(r['members']) for r in d.get('union',[])};members=set.union(*(groups.get(n,{n}) for n in names));reg={r['name']:r for r in project.foundation_registry}
    if not members<=reg.keys():raise ValueError('Cadastro físico incompleto.')
    sets=[{(a.case,a.kind) for a in _entry_reactions(reg[n],project)} for n in sorted(members)];keys=set.intersection(*sets)
    if not keys or keys!=set.union(*sets):raise ValueError('Cobertura de ações diferente entre fundações.')
    validate_da1_coverage(project.reaction_table,keys)
    return sorted((case+' '+v,kind) for case,kind in keys for v,_ in da1_variants(project.reaction_table,case,kind)),[reg[n] for n in sorted(members)]


def differential(case,field,soil):
    """Area-weighted mean displacement and chord slope; not angular distortion."""
    means={};out=[]
    for p,poly in zip(field.pads,field.plates):
        rows=[r for r in case['contact_points'] if r['pad']==p.name];area=sum(r['area_m2'] for r in rows)
        means[p.name]=(*poly.centroid.coords[0],sum(-r['displacement_Z_mm']*r['area_m2'] for r in rows)/area)
    for a,b in combinations(sorted(means),2):
        x,y,z=means[a];xx,yy,zz=means[b];L=hypot(xx-x,yy-y)
        if L<=1e-8:continue
        diff=abs(z-zz);slope=diff/(1000*L);lim=soil.differential_settlement_limit_mm;angle=soil.angular_distortion_limit_ratio
        out.append(dict(pair=[a,b],length_m=L,differential_mm=diff,limit_mm=lim,chord_slope=slope,chord_slope_reference=1/angle if angle>0 else None,differential_exceeds=lim>0 and diff>lim,chord_exceeds=angle>0 and slope>1/angle,standard=EC7,clause='6.6.1(7)P,(9); 6.6.2',scope='Diferença dos deslocamentos médios de Winkler; inclinação de corda não equivale a distorção angular sem remoção de rotação rígida.',design_eligible=False))
    return out


def build(project_path,inputs_path,results,member_names,*,phi=16.,spacing=150.,extensions=(.3,.5,.7)):
    project=ProjectData.from_dict(read(project_path));project_sha=digest(project_path);d=read(inputs_path);pads=[NetworkPad(**p) for p in d['pads']];beams=[NetworkBeam(**b) for b in d['beams']];src=[NetworkSpatialAction(**s) for s in d['sources']];fac={(a,b):c for a,b,c in d['factors']};expected,registry=expected_variants(project,d);reg={r['name']:r for r in registry};by={p.name:p for p in pads}
    if len(set(member_names))!=len(member_names) or not all(n in by and n in reg and reg[n]['kind']=='isolated' for n in member_names):raise ValueError('Selecionar sapatas isoladas físicas distintas.')
    # Water table information and every base depth are inputs, not field validation.
    depths=[e.get('geometry',e.get('extended',{})).get('D') for e in registry];dry=all(isinstance(v,(float,int)) and 0<v<project.soil.water_table_depth for v in depths)
    trial={n:trial_footing(project.materials,by[n].h,reg[n]['geometry']['c_nom'],phi,spacing) for n in member_names};cases=[];actual=[];regions=[];punch=[];service=[];diff=[];provenance=[]
    for path in results:
        raw=read(path);r=raw.get('result',raw)
        if 'input_sha256' in raw and raw['input_sha256']!=project_sha:raise ValueError('Resultado de outro projeto.')
        provenance.append(dict(file=path.name,sha256=digest(path),input_sha256=raw.get('input_sha256'),mesh=r['mesh_audit']['mesh_sha256']))
        for c in r['cases']:
            key=c['case'],c['kind']
            if key in actual:raise ValueError('Variante repetida; selecionar uma única malha por caso.')
            if key not in fac or key not in expected:raise ValueError('Variante sem ações de referência.')
            if c['status']!='VERIFICAR':cases.append(dict(case=key[0],kind=key[1],status=c['status']));continue
            print('Auditoria',key,flush=True)
            f=ContinuousFieldAudit(r,c,pads,beams,[s for s in src if (s.case,s.kind)==key],fac[key]);actual.append(key)
            cases.append(dict(case=key[0],kind=key[1],verified_sources=f.verified_source_count,nodal_residual=f.nodal_residual_max,element_residual=f.element_residual_max,physical_global_residual=f.physical_global_residual,mesh=r['mesh_audit']['mesh_sha256'],status='EQUILÍBRIO DISCRETO — NÃO QUALIFICADO PARA DIMENSIONAMENTO'))
            for n in member_names:
                p=by[n];g=Geometry(**reg[n]['geometry'])
                for e in extensions:
                    region,ports=joint_region(p,pads,beams,e);q=f.control_volume(region,ports,[p.x,p.y]);q.update(pad=n,extension_m=e);regions.append(q)
                if key[1]=='ELU':
                    for row in punching_contours(f,p,g,trial[n]):row.update(pad=n,case=key[0]);punch.append(row)
            if key[1].startswith('ELS'):
                summary=summarize_case(r,key[0],pads);service.extend(service_screen(summary,project.soil,dry_base_confirmed=dry));diff.extend(dict(row,case=key[0]) for row in differential(c,f,project.soil))
    cov=coverage(expected,actual);cov['action_generation_reference']=project.reaction_table.da1_generation_reference;cov['da1_action_generation_documented']=bool(project.reaction_table.da1_generation_reference)
    return dict(version=VERSION,status='BLOQUEADO — auditoria regulamentar experimental',design_eligible=False,project_sha256=project_sha,inputs_sha256=digest(inputs_path),results=provenance,coverage=cov,material_parameters=ec2_parameters(project.materials),geotechnical_parameters=geo_parameters(project.soil),dry_base_assumption_from_inputs=dry,soil_data_documented=bool(project.soil.sigma_adm_source),cases=cases,control_volumes=regions,trial_footing=trial,anchorage_references=[anchorage_reference(project.materials,d,e,concrete_properties(project.materials)["fyd"]) for d in (10.,12.,16.,20.,25.,32.) for e in (1.,.7)],punching=punch,common_beam_trials=common_beam_trials(regions,project.materials),service=service,differential=diff,pending=pending_checks())


def fmt(v):
    if v is None:return '—'
    if isinstance(v,bool):return 'Sim' if v else 'Não'
    if isinstance(v,(int,float)):return f'{v:.5g}'
    return str(v).replace('|','/').replace('\n',' ')


def table(keys,rows,labels=None):
    return '\n'.join(['| '+' | '.join(labels or keys)+' |','|'+'|'.join(['---']*len(keys))+'|',*['| '+' | '.join(fmt(r.get(k)) for k in keys)+' |' for r in rows]])


def render(report):
    cov=report['coverage'];lines=['# FootingsEC7 — Auditoria regulamentar da rede contínua', '',f'**{report["status"]}**', '', '## Enquadramento',EC2+'.',EC7+'.','Amostra elástica de cascas; nenhum resultado autoriza dimensionamento. As hipóteses internas não são parâmetros normativos.', '',f'Variantes: {cov["actual"]}/{cov["expected"]}; cobertura completa: {fmt(cov["complete"])}. Geração DA1 documentada: {fmt(cov["da1_action_generation_documented"])}.','', '## Parâmetros de cálculo',table(['symbol','label','value','unit','clause','expression','origin'],report['material_parameters'],['Símbolo','Designação','Valor','Unidade','Cláusula EC2','Expressão','Origem']),'','## Abordagem de Cálculo 1',table(['combination','sets','gamma_G_unf','gamma_G_fav','gamma_Q_unf','gamma_Q_fav','gamma_tan_phi','gamma_c_effective','gamma_cu','gamma_Rv','gamma_Rh','phi_d_deg'],report['geotechnical_parameters']),'EC7 §2.4.7.3.4.2, Quadros A.3–A.5 e NA–2.4.7.3.2(3)P, NA–2.4.7.3.3(2)P, NA–2.4.7.3.4.1(1)P.','','## Balanços das regiões D',table(['pad','case','extension_m','area_m2','selected_nodes','mixed_elements','all_ports_attributed'],report['control_volumes']),'Cada resultado é um torsor discreto, não a tensão local num corte físico.','','## Punçoamento — perímetros geométricos',table(['pad','case','a_over_d','u_physical_m','vertical_reaction_kN','mean_abs_shear_MPa','vRd_c_reference_MPa','status'],report['punching']),'EC2 §6.4.4(2), expressões 6.48–6.51; a tensão média não inclui beta. Não comparar como verificação de resistência.','','## Armadura longitudinal de ensaio',table(['pad','beam','extension_m','phi_mm','ratio','governing_case','status'],report['common_beam_trials']),'EC2 §6.1, §6.5.3, §8.4. A comparação relaxada admite compressão ilimitada; sem verificação resistente nem adoção de armadura.','','## Critérios ELS introduzidos',table(['pad','case','check','value','limit','unit','utilization','status'],report['service']),'EC7 §6.6; modelo Winkler sem validação geotécnica.','','## Verificações pendentes',table(['check','standard','clause','required','status'],report['pending']),'','## Proveniência',f'Projeto SHA-256: `{report["project_sha256"]}`',f'Captura de ações SHA-256: `{report["inputs_sha256"]}`',table(['file','sha256','input_sha256','mesh'],report['results']),'']
    i=lines.index('## Punçoamento — perímetros geométricos')
    lines[i:i]=['## Armadura de sapata de ensaio',table(['pad','axis','d_mm','As_mm2_m','As_min_mm2_m','MRd_pure_bending_kNm_m','VRdc_zero_axial_kN_m'],[dict(a,pad=n) for n,t in report['trial_footing'].items() for a in t['axes']],['Sapata','Direção','d (mm)','As (mm²/m)','As,min (mm²/m)','MRd (kNm/m), flexão pura','VRd,c (kN/m), sem tensão normal']),'EC2 §6.1, §6.2.2, §9.2.1.1 e §9.8.2.1. Resistências de referência, sem comparação a esforços qualificados.', '## Amarração — comprimentos de referência',table(['phi_mm','eta1','eta2','sigma_sd_MPa','fbd_MPa','lb_rqd_mm','lb_min_mm','lbd_mm'],report['anchorage_references']),'EC2 §8.4.2–8.4.4, expressões 8.2–8.4 e 8.6. Todos os fatores alfa iguais a 1; não se presume benefício de confinamento ou dobra. Nenhum trajeto verificado.']
    i=lines.index('## Verificações pendentes')
    lines[i:i]=['## Assentamento diferencial — triagem',table(['pair','length_m','differential_mm','limit_mm','chord_slope','chord_slope_reference','chord_exceeds'],sorted(report['differential'],key=lambda x:x['chord_slope'],reverse=True)),'A inclinação de corda entre deslocamentos médios de Winkler não equivale a distorção angular do edifício.']
    return '\n\n'.join(lines)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('projeto',type=Path);p.add_argument('captura',type=Path);p.add_argument('saida',type=Path);p.add_argument('--resultados',nargs='+',type=Path,required=True);p.add_argument('--sapatas',nargs='+',required=True);p.add_argument('--phi-ensaio',type=float,default=16.);p.add_argument('--espacamento-ensaio',type=float,default=150.);a=p.parse_args();md=a.saida.with_suffix('.md')
    if a.saida.suffix!='.json' or a.saida.exists() or md.exists():p.error('Indicar novo ficheiro .json, sem relatório .md existente.')
    r=build(a.projeto,a.captura,a.resultados,a.sapatas,phi=a.phi_ensaio,spacing=a.espacamento_ensaio);a.saida.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');md.write_text(render(r),encoding='utf-8');print(r['status']);return 0

if __name__=='__main__':raise SystemExit(main())
