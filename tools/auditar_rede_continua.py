"""Raw experimental audit only; no modification to the project or default engine."""
import argparse,gzip,json,hashlib,platform,sys
from pathlib import Path
from dataclasses import asdict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.network_catalog import solve_registered_network
from footingsec7.calculation_progress import calculation_progress
from footingsec7.response_checkpoint import code_digest
from footingsec7.opensees_runtime import load_opensees

def main():
    p=argparse.ArgumentParser(description='Auditoria experimental de união contínua T3 (sem dimensionamento).')
    p.add_argument('projeto',type=Path);p.add_argument('configuracao',type=Path);p.add_argument('saida',type=Path,help='novo ficheiro .json.gz');p.add_argument('--casos',nargs='+',required=True);p.add_argument('--passo-m',type=float,required=True);p.add_argument('--confirmar-cota-comum',action='store_true',required=True,help='Confirma que a superfície média e espessura são comuns; referência vertical inalterada.')
    p.add_argument('--processos',type=int,choices=range(1,5),default=1,help='Processos independentes; 1 por defeito.')
    p.add_argument('--cache-respostas',type=Path,help='Pasta privada de respostas brutas, validada por identidade integral.')
    a=p.parse_args();raw=a.projeto.read_bytes();project=ProjectData.from_dict(json.loads(raw));cfg=json.loads(a.configuracao.read_bytes())
    if a.saida.suffix!='.gz' or a.saida.exists():p.error('A saída deve ser um novo ficheiro .json.gz.')
    cfg.update(experimental_continuous_shell_step=a.passo_m,experimental_continuous_shell_coplanar=True,experimental_union_weight=True,recover_plate_sections=False,contact_policy='ASDimplex',experimental_continuous_workers=a.processos)
    if cfg.get('local_strip_audit') or cfg.get('conform_local_strips') or cfg.get('full_partition_audit') or cfg.get('audit_cut_selection') is not None:p.error('Desativar explicitamente opções de cortes/partições no ficheiro de configuração da auditoria.')
    ops=load_opensees()
    with calculation_progress(lambda s,i,n,d:print(s,i,n,d,flush=True)):
        result=solve_registered_network(cfg,project.foundation_registry,project,audit_cases=a.casos,response_checkpoint_dir=a.cache_respostas)
    out=dict(version=VERSION,code_digest=code_digest(),input_sha256=hashlib.sha256(raw).hexdigest(),config=cfg,requested_cases=a.casos,runtime=dict(python=platform.python_version(),opensees=ops.version()),result=asdict(result))
    with gzip.open(a.saida,'xt',encoding='utf-8') as f:json.dump(out,f,ensure_ascii=False,allow_nan=False)
    print('Auditoria bruta concluída; dimensionamento BLOQUEADO.')
    return 0 if all(c.status=='VERIFICAR' for c in result.cases) else 2

if __name__=='__main__':raise SystemExit(main())
