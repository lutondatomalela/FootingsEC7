"""Recover actual sampled beam entrance actions from trusted raw MEF checkpoints.
Input checkpoints must have been produced by a controlled run on the supplied
project/config; payload checksum alone does not establish project provenance.
No capacity check or mesh recommendation. Output explicitly marks the sample.
"""
import argparse,gzip,json,sys
from pathlib import Path
from hashlib import sha256
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.response_checkpoint import _restore
from footingsec7.joint_entry_actions import recover_entry_action
from footingsec7.joint_port_geometry import rectangular_joint
from footingsec7.joint_pad_wrench import whole_pad_balance


def run(project,config,checkpoints,members):
    reg={r['name']:r for r in project['foundation_registry']}; cfg={r['name']:r for r in config['members']}; beams={r['name']:r for r in config['beams']}
    result=[];seen=set()
    for path in sorted(checkpoints):
        with gzip.open(path,'rt',encoding='utf-8') as f:outer=json.load(f)
        raw=outer['payload'].encode(); h=sha256(raw).hexdigest()
        if outer['sha256']!=h or path.name!=outer['identity']+'.json.gz':raise ValueError('Checkpoint corrompido.')
        r=_restore(json.loads(raw)); case=(r['case'],r['kind'])
        if case in seen:raise ValueError('Variante repetida.')
        seen.add(case)
        if r['status']!='VERIFICAR':raise ValueError('Resposta não aceite.')
        for member in members:
            if any(member in group for group in config.get('merged_plate_groups',[])):raise ValueError('Placa fundida; fora do âmbito.')
            expected={(b['name'],'A' if b['start']==member else 'B') for b in beams.values() if member in (b['start'],b['end'])}; inc=[(b,'A' if b['start']==member else 'B') for b in r['beam_actions'] if member in (b['start'],b['end'])]
            if set((b['name'],side) for b,side in inc)!=expected or len(inc)!=len(expected) or not inc:raise ValueError('Incidências incompletas.')
            balance=whole_pad_balance(r,member,(cfg[member]['x'],cfg[member]['y']),['/'.join(v) for v in expected]);
            if not balance['passed']:raise ValueError('Equilíbrio discreto da sapata não satisfeito.')
            rows=[]
            for b,side in inc:
                base,_=rectangular_joint(cfg[member],reg[member]['geometry'],b['global_'+side]); out=recover_entry_action(b,side,base,beams[b['name']]['b']);out.update(case=r['case'],kind=r['kind']);rows.append(out)
            pad=next(p for p in r['pads'] if p['name']==member)
            result.append(dict(member=member,case=r['case'],kind=r['kind'],checkpoint=outer['identity'],payload_sha256=h,pressure_kPa=pad['q_max_kPa'],contact_fraction=pad['contact_fraction'],whole_pad_balance=balance,ports=rows))
    if not result:raise ValueError('Sem resultados.')
    return dict(cases=sorted(seen),members=list(members),rows=result,scope='Amostra de respostas brutas; secção exterior perpendicular, peso do troço incluído no equilíbrio; sem verificação STM, campo 3D ou recomendação de malha.')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('config',type=Path);p.add_argument('checkpoints',type=Path);p.add_argument('output',type=Path);p.add_argument('--members',nargs='+',required=True);a=p.parse_args();raw=a.project.read_bytes();c=a.config.read_bytes();r=run(json.loads(raw),json.loads(c),a.checkpoints.glob('*.json.gz'),a.members);r.update(input_sha256=sha256(raw).hexdigest(),config_file_sha256=sha256(c).hexdigest());a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False));print(len(r['cases']),'variantes;',sum(len(x['ports']) for x in r['rows']),'cortes')
if __name__=='__main__':main()
