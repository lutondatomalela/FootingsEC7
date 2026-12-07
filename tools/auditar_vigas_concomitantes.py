"""Full recovered ELU beam station audit of pinned reference responses.
All cases, same candidate per beam. Does not certify unexamined interior
positions, interaction of the complete stress field or D-regions.
"""
import argparse,json,sys,hashlib,concurrent.futures,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.reference_lock import require_reference
from footingsec7.data import ProjectData,VERSION
from footingsec7.variant_coverage import compare_variant_ids
from footingsec7.section_biaxial import check_candidate_biaxial
from footingsec7.beam_longitudinal_reserve import longitudinal_reserve
from footingsec7.beam_span_actions import uniform_span_actions

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def evaluate_task(task):
    beam,candidate,cover,mat,cid,section,actions=task
    out=dict(beam=beam['name'],case=cid,section=section,actions=actions)
    try:
        r=check_candidate_biaxial(beam,candidate,cover,mat,actions)
        q=longitudinal_reserve(beam,candidate,cover,mat,actions,r)
        out.update(nm_satisfied=all(x['equilibrium_ok'] and x['strain_domain_ok'] for x in r['checks']),nm=r,reserve=q)
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:out.update(error=str(exc),nm_satisfied=False)
    return out

def tasks(pr,env,project,expected):
    require_reference(pr['reference_version'],pr['reference_code_digest']);require_reference(env['reference_version'],env['reference_code_digest'])
    if not compare_variant_ids(expected,[(x['case'],x['kind']) for x in pr['cases']])['variant_identity_ok']:raise ValueError('Conjunto de respostas incompleto.')
    if not compare_variant_ids(expected,[(x['case'],x['kind']) for x in pr['inventory']])['variant_identity_ok']:raise ValueError('Inventário incompleto.')
    if len(set(x['model_signature'] for x in pr['inventory']))!=1:raise ValueError('Assinatura física não uniforme.')
    beams={b['name']:b for b in pr['config']['beams']};candidates={c['element']:c for c in env['design_screen'] if c['section'].startswith('Viga')}
    if set(beams)!=set(candidates):raise ValueError('Cadastro de candidatos incompleto.')
    for c in pr['cases']:
        if c['kind']!='ELU':continue
        if c['status']!='VERIFICAR' or len(c['beam_actions'])!=len(beams) or {b['name'] for b in c['beam_actions']}!=set(beams):raise ValueError('Cadastro de vigas incompleto na variante '+c['case'])
        for b in c['beam_actions']:
            if b['internal_rib']:raise ValueError('Nervura composta fora do âmbito.')
            points,_=uniform_span_actions(b['end_A'],b['end_B'],b['span_m'],b['uniform_weight_kN_m'])
            orig=b['span_sections']
            if len(orig)!=len(points) or any(abs(a['x_m']-z['x_m'])>1e-8 or any(abs(x-y)>1e-7 for x,y in zip(a['actions'],z['actions'])) for a,z in zip(orig,points)):raise ValueError('Secções físicas históricas incompatíveis.')
            for s in points:yield beams[b['name']],candidates[b['name']],project.geometry.c_nom,project.materials,c['case'],dict(section=s['section'],x_m=s['x_m']),list(s['actions'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('envelope',type=Path);p.add_argument('manifest',type=Path);p.add_argument('output',type=Path);p.add_argument('--workers',type=int,default=1);a=p.parse_args()
    pr=json.loads(a.projection.read_text());e=json.loads(a.envelope.read_text());m=json.loads(a.manifest.read_text());expected=[tuple(x) for x in m['mesh']['coverage']['expected_variant_ids']]
    if pr['input_sha256']!=digest(a.project) or e['projection_sha256']!=digest(a.projection) or m['input_sha256']!=pr['input_sha256']:raise ValueError('Origem da projeção/envolvente inválida.')
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));all_tasks=list(tasks(pr,e,project,expected));a.output.parent.mkdir(exist_ok=True,parents=True)
    print('Secções concomitantes:',len(all_tasks),flush=True)
    # Atomic final JSON; JSONL temporary makes interrupted evidence visible but not a full audit.
    partial=a.output.with_suffix('.partial.jsonl');rows=[]
    with partial.open('w') as f, concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as pool:
        for i,r in enumerate(pool.map(evaluate_task,all_tasks,chunksize=8),1):
            f.write(json.dumps(r,allow_nan=False,ensure_ascii=False)+'\n');rows.append(r)
            if i%100==0 or i==len(all_tasks):f.flush();print(i,'/',len(all_tasks),flush=True)
    by={}
    for r in rows:
        s=by.setdefault(r['beam'],dict(points=0,nm_satisfied=0,reserve_satisfied=0,all_screens_satisfied=0,errors=0,max_shortage_mm2=0.,max_concrete_screen=0.,max_stirrup_ratio=0.));s['points']+=1;s['nm_satisfied']+=int(r['nm_satisfied']);q=r.get('reserve')
        if not q:s['errors']+=1;continue
        s['reserve_satisfied']+=int(q['passed']);s['all_screens_satisfied']+=int(q['passed'] and q['concrete_screen']<=1+1e-9 and q['stirrup_ratio']<=1+1e-9);s['max_shortage_mm2']=max(s['max_shortage_mm2'],max((c['sum_shortage_mm2'] for c in q['checks']),default=0));s['max_concrete_screen']=max(s['max_concrete_screen'],q['concrete_screen']);s['max_stirrup_ratio']=max(s['max_stirrup_ratio'],q['stirrup_ratio'])
    out=dict(status='TRIAGEM COMPLETA DAS SECÇÕES RECUPERADAS — POR VERIFICAR',reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,projection_sha256=digest(a.projection),envelope_sha256=digest(a.envelope),expected_points=len(all_tasks),processed_points=len(rows),summary=by,rows=rows)
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(out,ensure_ascii=False,allow_nan=False));os.replace(tmp,a.output);partial.unlink()
if __name__=='__main__':main()
