"""Auditoria A/B de uma rede física confirmada; todas as variantes por defeito.

Retoma por modelo completo, não por combinação: mantém a escolha de armadura
com a envolvente integral. Não agrega envolventes resistentes de execuções
parciais. O plano, as entradas, o código e os resultados têm hashes.
"""
import argparse,csv,json,sys,hashlib,time,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData, VERSION
from footingsec7.project_calculation import plan_project
from footingsec7.scenario_audit import paired_configs,zone_rows
from footingsec7.network_catalog import solve_registered_network
from footingsec7.network_export import export_html


def digest(raw):return hashlib.sha256(raw).hexdigest()
def canon(v):return json.dumps(v,ensure_ascii=False,sort_keys=True,allow_nan=False).encode('utf-8')
def atomic_json(path,v):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');os.replace(tmp,path)
def save_rows(path,data):
    if not data:return
    tmp=path.with_suffix(path.suffix+'.tmp')
    with tmp.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    os.replace(tmp,path)
def software_digest():
    root=Path(__file__).resolve().parents[1];paths=[Path(__file__).resolve(),*sorted((root/'footingsec7').glob('*.py'))]
    return digest(canon([(str(p.relative_to(root)),digest(p.read_bytes())) for p in paths]))
def valid_completed(row,folder):
    """Only reuse a complete, intact numerical execution (including unfavorable results)."""
    required={'cases.json','zones.csv','report.html'}
    if row.get('execution')!='CONCLUÍDO' or set(row.get('artifacts',{}))!=required:return False
    try:return all(digest((folder/k).read_bytes())==v for k,v in row['artifacts'].items())
    except OSError:return False

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('project',type=Path);p.add_argument('output',type=Path);p.add_argument('--member',required=True,help='Uma fundação da rede física confirmada.')
    p.add_argument('--cases',nargs='+');p.add_argument('--scenario',choices=['A','B','both'],default='both');p.add_argument('--plan-only',action='store_true');p.add_argument('--faixas-locais',action='store_true');p.add_argument('--malha-conforme',action='store_true');p.add_argument('--resume',action='store_true',help='Retomar modelos não concluídos no mesmo plano, código e entradas.');p.add_argument('--models',nargs='+',help='IDs explícitos do plano, ex.: A_01 B_14.')
    p.add_argument("--checkpoint-respostas",type=Path,help="Pasta privada de respostas MEF brutas por variante. Recalcula o dimensionamento sobre o conjunto solicitado.")
    p.add_argument("--particoes-integrais",action="store_true")
    p.add_argument("--particoes-membros",nargs="+",help="Restringir a auditoria de partições integrais às fundações indicadas; não reduz casos nem outras verificações.")
    a=p.parse_args();
    if a.particoes_integrais and not a.malha_conforme:p.error("--particoes-integrais exige --malha-conforme.")
    raw=a.project.read_bytes();project=ProjectData.from_dict(json.loads(raw.decode('utf-8-sig')))
    jobs=plan_project(project,[a.member]);refs=[j['entry']['network'] for j in jobs if not j['error'] and j['entry']['kind']=='network']
    if len(refs)!=1:p.error('É necessária uma rede física de referência única e confirmada.')
    models=paired_configs(refs[0]);plan=[]
    if a.particoes_membros and (not a.particoes_integrais or not set(a.particoes_membros)<={m['name'] for m in refs[0]['members']}):p.error('Seleção de fundações para partições inválida.')
    for i,(scenario,cfg) in enumerate(models,1):
        cfg.update(local_strip_audit=a.faixas_locais or a.malha_conforme,conform_local_strips=a.malha_conforme,full_partition_audit=a.particoes_integrais,partition_members=sorted(set(a.particoes_membros)) if a.particoes_membros else None)
        plan.append(dict(id=f'{scenario}_{i:02d}',scenario=scenario,members=[m['name'] for m in cfg['members']],beams=len(cfg['beams']),config_sha256=digest(canon(cfg))))
    ident=dict(version=VERSION,software_sha256=software_digest(),input_sha256=digest(raw),cases=sorted(set(a.cases)) if a.cases else None,plan_sha256=digest(canon(plan)))
    ids={row['id'] for row in plan}
    if a.models and not set(a.models)<=ids:p.error('IDs de modelo desconhecidos: '+str(sorted(set(a.models)-ids)))
    mp=a.output/'manifest.json'
    if a.resume:
        try:manifest=json.loads(mp.read_text(encoding='utf-8'))
        except (OSError,ValueError) as exc:p.error('Manifesto de retoma indisponível: '+str(exc))
        if any(manifest.get(k)!=v for k,v in ident.items()) or len(manifest.get('models',[]))!=len(plan):p.error('Retoma incompatível com entradas, código ou plano; criar nova auditoria.')
        for old,row,(_,cfg) in zip(manifest['models'],plan,models):
            if any(old.get(k)!=v for k,v in row.items()):p.error('Manifesto de modelo alterado.')
            try:actual=json.loads((a.output/row['id']/'config.json').read_text(encoding='utf-8'))
            except (OSError,ValueError):p.error('Configuração de modelo em falta ou inválida.')
            if digest(canon(actual))!=row['config_sha256']:p.error('Configuração de modelo alterada.')
    else:
        a.output.mkdir(parents=True,exist_ok=False)
        manifest={**ident,'models':[]}
        for row,(_,cfg) in zip(plan,models):
            d=a.output/row['id'];d.mkdir();atomic_json(d/'config.json',cfg)
            manifest['models'].append({**row,'status':'NÃO EXECUTADO','execution':'PENDENTE'})
    manifest.update(plan_only=a.plan_only,scenario=a.scenario,full_numerical_coverage=False)
    atomic_json(mp,manifest)
    for row,(_,cfg) in zip(manifest['models'],models):
        if a.plan_only or a.scenario not in ('both',row['scenario']) or (a.models and row['id'] not in a.models):continue
        d=a.output/row['id'];t=time.monotonic()
        if a.resume and valid_completed(row,d):print(row['id'],'reutilizado com integridade confirmada',flush=True);continue
        print(row['id'],row['members'],flush=True)
        row.update(execution='EM EXECUÇÃO',status='NÃO EXECUTADO');row.pop('artifacts',None);row.pop('coverage',None);atomic_json(mp,manifest)
        try:
            result=solve_registered_network(cfg,project.foundation_registry,project,audit_cases=a.cases,response_checkpoint_dir=(a.checkpoint_respostas/row['id']) if a.checkpoint_respostas else None)
            row.update(status=result.status,coverage=result.mesh_audit.get('coverage'),mesh={k:result.mesh_audit.get(k) for k in ('requested','used','recovered','physical_plates')},elapsed_s=time.monotonic()-t)
            data=[dict(scenario=row['scenario'],model=row['id'],**v) for v in zone_rows(result,cfg)]
            if not data:raise ValueError('Sem registos por zona; não reutilizar resultado incompleto.')
            save_rows(d/'zones.csv',data);atomic_json(d/'cases.json',[dict(case=c.case,kind=c.kind,status=c.status,reason=c.reason) for c in result.cases])
            temp=d/'report.tmp.html';export_html(result,temp,cfg);os.replace(temp,d/'report.html')
            row.update(execution='CONCLUÍDO',artifacts={k:digest((d/k).read_bytes()) for k in ('cases.json','zones.csv','report.html')});row.pop('reason',None)
        except Exception as exc:row.update(execution='BLOQUEADO',status='BLOQUEADO',reason=f'{type(exc).__name__}: {exc}',elapsed_s=time.monotonic()-t)
        atomic_json(mp,manifest)
    allrows=[]
    for row in manifest['models']:
        d=a.output/row['id']
        if valid_completed(row,d):
            with (d/'zones.csv').open(encoding='utf-8-sig',newline='') as f:allrows.extend(csv.DictReader(f))
    if allrows:save_rows(a.output/'zones.csv',allrows)
    elif (a.output/'zones.csv').exists():(a.output/'zones.csv').unlink()
    manifest['full_numerical_coverage']=not a.plan_only and all(valid_completed(r,a.output/r['id']) and r.get('coverage') and not r['coverage']['subset'] and r['coverage'].get('variant_identity_ok') is True and r['coverage']['accepted_variants']==r['coverage']['expected_variants'] and r['status']!='BLOQUEADO' for r in manifest['models'])
    atomic_json(mp,manifest)
    return 0 if a.plan_only or manifest['full_numerical_coverage'] else 1
if __name__=='__main__':raise SystemExit(main())
