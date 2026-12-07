"""Reproducible, independent registered network convergence audit."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData
from footingsec7.project_calculation import plan_project
from footingsec7.convergence_audit import run_registered_convergence,format_convergence,DEFAULT_MESHES
from footingsec7.calculation_progress import calculation_progress


def main():
    p=argparse.ArgumentParser(description='Auditoria numérica de convergência, não aprovação EC2/EC7.')
    p.add_argument('project',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--member',help='Nome de uma sapata do conjunto; obrigatório se houver vários conjuntos.')
    p.add_argument('--cases',nargs='+',help='Casos explícitos de ensaio (amostra, não recomenda malha). Por defeito: todos.')
    p.add_argument('--meshes',nargs='+',help='Malhas explícitas, ex.: 8x6 10x10 12x12.')
    p.add_argument("--faixas-locais",action="store_true",help="Incluir auditoria local experimental, sem aprovar dimensionamento.")
    p.add_argument("--malha-conforme",action="store_true",help="Auditar faixas com fronteiras conformadas quando admissível.")
    p.add_argument('--contact-policy',choices=('auto','ASDimplex','Contact3D','ENT'),help='Fixar formulação para o estudo; não altera parâmetros geotécnicos.')
    args=p.parse_args()
    project=ProjectData.from_dict(json.loads(args.project.read_text(encoding='utf-8-sig')))
    jobs=plan_project(project,[args.member] if args.member else None)
    if any(j['error'] for j in jobs):p.error(' / '.join(j['error'] for j in jobs if j['error']))
    nets=[j['entry'] for j in jobs if j['entry']['kind']=='network']
    if len(nets)!=1:p.error('Selecionar exatamente um conjunto através de --member.')
    meshes=tuple(tuple(map(int,m.lower().split('x'))) for m in args.meshes) if args.meshes else DEFAULT_MESHES
    last=None
    def progress(stage,i,n,detail):
        nonlocal last
        if last!=stage or stage=='Auditoria de convergência':print(f'{stage} {i}/{n}: {detail}',flush=True)
        last=stage
    config={**nets[0]['network'],'local_strip_audit':args.faixas_locais or args.malha_conforme,'conform_local_strips':args.malha_conforme}
    if args.contact_policy is not None:config['contact_policy']=args.contact_policy
    with calculation_progress(progress):
        a=run_registered_convergence(config,project.foundation_registry,project,meshes=meshes,audit_cases=args.cases)
    args.output.write_text(json.dumps(a,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    args.output.with_suffix('.txt').write_text(format_convergence(a),encoding='utf-8')
    return 0 if a['recommended_mesh'] else 1

if __name__=='__main__':raise SystemExit(main())
