"""Run the explicit independent MEF route with the confirmed network parameters.
Does not alter the input JSON or write an adopted result to the registry.
"""
import argparse,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData
from footingsec7.project_calculation import plan_project
from footingsec7.independent_mef import independent_config
from footingsec7.network_catalog import solve_registered_network
from footingsec7.network_export import export_html,export_xlsx


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('project',type=Path);p.add_argument('member');p.add_argument('output',type=Path)
    p.add_argument('--cases',nargs='+');p.add_argument('--mesh',type=int,nargs=2,metavar=('NX','NY'));p.add_argument('--xlsx',action='store_true')
    p.add_argument('--faixas-locais',action='store_true',help='Auditar fluxos locais e volumes discretos (experimental; sem aprovação EC2).')
    p.add_argument("--malha-conforme",action="store_true",help="Inserir fronteiras de faixas nos eixos locais, quando admissíveis.")
    p.add_argument("--particoes-integrais",action="store_true",help="Auditar cortes complementares com malha conforme.")
    a=p.parse_args();project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')))
    entry=next((e for e in project.foundation_registry if e['name']==a.member and e['kind'] in ('isolated','combined','strip','core')),None)
    if entry is None:p.error('Fundação física não encontrada.')
    jobs=plan_project(project,[a.member]);refs=[j['entry']['network'] for j in jobs if not j['error'] and j['entry']['kind']=='network']
    if len(refs)!=1:p.error('Exige rede de referência confirmada; não estimar rigidez automaticamente.')
    opts=dict(nx=a.mesh[0],ny=a.mesh[1]) if a.mesh else {}
    cfg=independent_config(entry,project,refs[0],local_strip_audit=a.faixas_locais,conform_local_strips=a.malha_conforme,**opts)
    if a.particoes_integrais:
        if not a.malha_conforme:p.error("--particoes-integrais exige --malha-conforme.")
        cfg["full_partition_audit"]=True
    result=solve_registered_network(cfg,project.foundation_registry,project,audit_cases=a.cases)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    export_html(result,a.output.with_suffix('.html'),cfg)
    if a.xlsx:export_xlsx(result,a.output.with_suffix('.xlsx'),cfg)
    data=dict(member=a.member,method=result.method,status=result.status,coverage=result.mesh_audit.get('coverage'),mesh_audit=result.mesh_audit,common_bends=result.mesh_audit.get('independent_bend_envelope',[]),
              cases=[dict(case=c.case,kind=c.kind,status=c.status,reason=c.reason,sections=c.horizontal_audit.get('independent_sections'),physical_plate_cuts=c.horizontal_audit.get('physical_plate_cuts',[]),discrete_strip_patches=c.horizontal_audit.get('discrete_strip_patches',[]),complementary_partitions=c.horizontal_audit.get('complementary_partitions',[])) for c in result.cases])
    a.output.with_suffix('.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    return 0 if all(c.status=='VERIFICAR' for c in result.cases) else 1
if __name__=='__main__':raise SystemExit(main())
