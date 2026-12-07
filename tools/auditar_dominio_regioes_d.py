"""Audit the nominal union of pad and beam stubs from a trusted MEF archive."""
import argparse,gzip,json,sys
from pathlib import Path
from hashlib import sha256
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.response_checkpoint import _restore
from footingsec7.joint_domain_budget import audit_joint_budget


def run(project,config,checkpoints,members):
    reg={r['name']:r for r in project['foundation_registry']}; cfg={r['name']:r for r in config['members']}; aliases={n:'UNIAO__'+'__'.join(g) for g in config.get('merged_plate_groups',[]) for n in g}; beams={r['name']:{**r,'start':aliases.get(r['start'],r['start']),'end':aliases.get(r['end'],r['end'])} for r in config['beams']};seen=set();rows=[]
    if len(set(members))!=len(members) or not members:raise ValueError('Sapata repetida ou ausente.')
    for path in sorted(checkpoints):
        with gzip.open(path,'rt',encoding='utf-8') as f:outer=json.load(f)
        raw=outer['payload'].encode();h=sha256(raw).hexdigest()
        if outer['sha256']!=h or path.name!=outer['identity']+'.json.gz':raise ValueError('Checkpoint corrompido.')
        r=_restore(json.loads(raw)); case=(r['case'],r['kind'])
        if case in seen:raise ValueError('Variante repetida.')
        seen.add(case)
        for member in members:
            if reg[member]['kind']!='isolated' or any(member in group for group in config.get('merged_plate_groups',[])):raise ValueError('Apenas sapata isolada não fundida.')
            v=audit_joint_budget(r,member,reg[member]['geometry'],cfg[member],beams)
            v.update(checkpoint=outer['identity'],payload_sha256=h);rows.append(v)
    if not rows:raise ValueError('Sem resultados.')
    return dict(cases=sorted(seen),members=list(members),rows=rows,mesh_recommended=False,ec2_design_eligibility='NÃO',scope='Amostra de checkpoints de origem controlada; verificação geométrica e balanço discreto, diagnósticos de peso e referência de contacto; não é novo cálculo ou qualificação STM.')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('config',type=Path);p.add_argument('checkpoints',type=Path);p.add_argument('output',type=Path);p.add_argument('--members',nargs='+',required=True);a=p.parse_args();raw=a.project.read_bytes();c=a.config.read_bytes();r=run(json.loads(raw),json.loads(c),a.checkpoints.glob('*.json.gz'),a.members);r.update(input_sha256=sha256(raw).hexdigest(),config_file_sha256=sha256(c).hexdigest());a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False));print(len(r['cases']),'variantes;',len(r['rows']),'domínios alargados')
if __name__=='__main__':main()
