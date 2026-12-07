"""Read exact validated checkpoint identities and close the receiving plate 6D.
No solver execution, no change of pinned reference. Only isolated physical
plates in a network without continuity constraints are eligible here.
"""
import numpy as np
import argparse,hashlib,gzip,json,sys,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.reference_lock import require_reference
from footingsec7.variant_coverage import compare_variant_ids
from footingsec7.response_checkpoint import _restore
from footingsec7.data import VERSION
from footingsec7.joint_pad_wrench import whole_pad_balance, rectangular_port_forces

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('projection',type=Path);p.add_argument('project',type=Path);p.add_argument('checkpoints',type=Path);p.add_argument('output',type=Path);p.add_argument('--member',action='append',required=True);a=p.parse_args()
    pr=json.loads(a.projection.read_text());require_reference(pr['reference_version'],pr['reference_code_digest'])
    if digest(a.project)!=pr['input_sha256']:raise ValueError('Projeto de origem não coincide.')
    if not compare_variant_ids([(r['case'],r['kind']) for r in pr['inventory']],[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Cobertura de referência incompleta.')
    if pr['config'].get('continuity_pairs') or len(set(a.member))!=len(a.member):raise ValueError('Placas repetidas ou ligações de continuidade não abrangidas.')
    if any(m in u['members'] for m in a.member for u in pr['union_audit']):raise ValueError('Placa monolítica não abrangida.')
    members={r['name']:r for r in pr['config']['members']};ends={m:[b['name']+'/'+s for b in pr['config']['beams'] for s,k in [('A','start'),('B','end')] if b[k]==m] for m in a.member};rows=[]
    projection={(r['case'],r['kind']):r for r in pr['cases']};signature=pr['mesh']['response_checkpoint']['model_signature']
    beam_sections={b["name"]:b for b in pr["config"]["beams"]}
    for i,rec in enumerate(pr['inventory']):
        if rec['model_signature']!=signature:raise ValueError('Assinatura do modelo divergente.')
        if rec['kind']!='ELU':continue
        ident=rec['identity']
        if len(ident)!=64 or any(c not in '0123456789abcdef' for c in ident):raise ValueError('Identidade inválida.')
        with gzip.open(a.checkpoints/(ident+'.json.gz'),'rt',encoding='utf-8') as f:raw=json.load(f)
        payload=raw['payload'].encode('utf-8')
        if raw['identity']!=ident or raw['sha256']!=hashlib.sha256(payload).hexdigest():raise ValueError('Checkpoint corrompido.')
        r=_restore(json.loads(payload));c=projection[(rec['case'],rec['kind'])]
        if (r['case'],r['kind'],r['status'])!=(rec['case'],rec['kind'],'VERIFICAR') or r['horizontal_audit']['contact_method']!=rec['contact_method'] or r['horizontal_audit']['increments']!=rec['increments']:raise ValueError('Resposta original incompatível.')
        if json.dumps(r['beam_actions'],sort_keys=True)!=json.dumps(c['beam_actions'],sort_keys=True):raise ValueError('Ações das vigas não correspondem à projeção validada.')
        actions_by_name={b['name']:b for b in r['beam_actions']}
        for m in a.member:
            member=members[m];v=whole_pad_balance(r,m,(member['x'],member['y']),ends[m])
            for port in v['incident_beams']:
                beam=beam_sections[port['beam']]
                action=actions_by_name[port['beam']]
                direction=np.asarray(action['global_B'])-np.asarray(action['global_A'])
                port['equivalent_section']=rectangular_port_forces(
                    port['xy_m'],direction,beam['b'],beam['h'],port['force_moment_at_node'])
            v['checkpoint_identity']=ident;rows.append(v)
        if i%20==0:print(i+1,rec['case'],flush=True)
    expected=[(r['case'],r['kind']) for r in pr['inventory'] if r['kind']=='ELU']
    summary=[]
    for m in a.member:
        v=[x for x in rows if x['member']==m]
        if not compare_variant_ids(expected,[(x['case'],x['kind']) for x in v])['variant_identity_ok']:raise ValueError('Cobertura por placa incompleta.')
        summary.append(dict(member=m,variants=len(v),balanced=sum(x['passed'] for x in v),incident_beams=ends[m],max_relative_residual=max(max(x['relative_residual_6d']) for x in v),max_absolute_force=max(max(abs(t) for t in x['residual_6d'][:3]) for x in v),max_absolute_moment=max(max(abs(t) for t in x['residual_6d'][3:]) for x in v)))
    result=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,projection_sha256=digest(a.projection),input_sha256=pr['input_sha256'],summary=summary,rows=rows,scope='Equilíbrio discreto das placas físicas completas. Resultantes por fonte e porta de viga, sem representação física da altura das cargas ou verificação de bielas/tirantes.')
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output);print(summary,flush=True)
if __name__=='__main__':main()
