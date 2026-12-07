"""Independent 3D foundation audit from a confirmed network reference."""
import argparse,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData
from footingsec7.project_calculation import plan_project
from footingsec7.independent_mef import independent_config
from footingsec7.convergence_audit import run_registered_convergence,format_convergence

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('project',type=Path);p.add_argument('member');p.add_argument('output',type=Path)
    p.add_argument('--cases',nargs='+');p.add_argument('--meshes',nargs='+',default=['8x8','12x12','16x16','20x20'])
    p.add_argument('--faixas-locais',action='store_true')
    p.add_argument("--malha-conforme",action="store_true",help="Auditar faixas com fronteiras conformadas quando admissível.")
    p.add_argument("--particoes-integrais",action="store_true")
    a=p.parse_args();project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')))
    entry=next(e for e in project.foundation_registry if e['name']==a.member)
    jobs=plan_project(project,[a.member]);refs=[j['entry']['network'] for j in jobs if not j['error'] and j['entry']['kind']=='network']
    if len(refs)!=1:p.error('É necessária uma rede de referência confirmada com esta fundação.')
    cfg=independent_config(entry,project,refs[0],local_strip_audit=a.faixas_locais,conform_local_strips=a.malha_conforme);meshes=tuple(tuple(map(int,m.lower().split('x'))) for m in a.meshes)
    if a.particoes_integrais:
        if not a.malha_conforme:p.error("--particoes-integrais exige --malha-conforme.")
        cfg["full_partition_audit"]=True
    r=run_registered_convergence(cfg,project.foundation_registry,project,meshes=meshes,audit_cases=a.cases)
    a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    a.output.with_suffix('.txt').write_text(format_convergence(r),encoding='utf-8')
    return 0 if r['recommended_mesh'] else 1
if __name__=='__main__':raise SystemExit(main())
