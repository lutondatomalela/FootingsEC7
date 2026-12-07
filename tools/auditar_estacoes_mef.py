"""Audit selected stations using separate conforming full physical models.

No local force, resistance or load-case envelope is merged between meshes.
The input config must contain explicit audit_cut_selection and fixed contact.
All combinations by default; --cases restricts numerical coverage explicitly.
"""
import argparse,json,sys,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.station_audit import station_configs
from footingsec7.network_catalog import solve_registered_network
from footingsec7.scenario_audit import zone_rows
from footingsec7.calculation_progress import calculation_progress
from auditar_cenarios_mef import digest,canon,atomic_json,software_digest


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('project',type=Path);p.add_argument('config',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--cases',nargs='+');p.add_argument('--plan-only',action='store_true');p.add_argument('--station',nargs='+',help='IDs E001 E002 etc. Apenas restringe execuções.')
    a=p.parse_args();raw=a.project.read_bytes();cfg=json.loads(a.config.read_text(encoding='utf-8-sig'));project=ProjectData.from_dict(json.loads(raw.decode('utf-8-sig')))
    models=station_configs(cfg)
    if a.station and not set(a.station)<={i for i,c in models}:p.error('ID de estação desconhecido.')
    a.output.mkdir(parents=True,exist_ok=False)
    rows=[dict(id=i,station=c['audit_cut_selection'][0],config_sha256=digest(canon(c)),execution='PENDENTE') for i,c in models]
    manifest=dict(version=VERSION,input_sha256=digest(raw),reference_config_sha256=digest(canon(cfg)),software_sha256=software_digest(),driver_sha256=digest(Path(__file__).read_bytes()),requested_cases=a.cases,scope='Modelos físicos separados por estação; não constitui envolvente resistente comum.',common_mesh=False,full_resistance_verified=False,stations=rows)
    atomic_json(a.output/'manifest.json',manifest)
    for row,(i,c) in zip(rows,models):
        d=a.output/i;d.mkdir();atomic_json(d/'config.json',c)
        if a.plan_only or (a.station and i not in a.station):continue
        t=time.monotonic();row['execution']='EM EXECUÇÃO';atomic_json(a.output/'manifest.json',manifest)
        print(i,row['station'],flush=True)
        try:
            with calculation_progress(lambda stage,done,total,detail: print(stage,done,total,detail,flush=True) if done==0 or done==total else None):
                result=solve_registered_network(c,project.foundation_registry,project,audit_cases=a.cases)
            partitions=[dict(case=v.case,kind=v.kind,**r) for v in result.cases for r in v.horizontal_audit.get('complementary_partitions',[])]
            cases=[dict(case=v.case,kind=v.kind,status=v.status,reason=v.reason,contact_method=v.horizontal_audit.get('contact_method'),increments=v.horizontal_audit.get('increments')) for v in result.cases]
            res=dict(status=result.status,cases=cases,mesh=result.mesh_audit,partitions=partitions,zones=list(zone_rows(result,c)),elapsed_s=time.monotonic()-t)
            atomic_json(d/'results.json',res)
            n=sum(r['status']=='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR' for r in partitions)
            row.update(execution='CONCLUÍDO',status=result.status,coverage=result.mesh_audit.get('coverage'),partition_rows=len(partitions),equilibrated_partitions=n,result_sha256=digest((d/'results.json').read_bytes()),elapsed_s=res['elapsed_s'])
        except Exception as exc:row.update(execution='BLOQUEADO',reason=f'{type(exc).__name__}: {exc}',elapsed_s=time.monotonic()-t)
        atomic_json(a.output/'manifest.json',manifest)
    return 0 if a.plan_only or all(r['execution']=='CONCLUÍDO' for r in rows) else 1
if __name__=='__main__':raise SystemExit(main())
