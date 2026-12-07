"""Check actual side bars for previously unfavourable common beam candidates.
No change to the pinned MEF, dimensions, materials or adopted project steel.
"""
import argparse,json,sys,hashlib,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.reference_lock import require_reference
from footingsec7.network_beam_search import choose_beam_candidate
from footingsec7.section_biaxial import check_candidate_biaxial
from footingsec7.beam_longitudinal_reserve import longitudinal_reserve
from footingsec7.beam_span_actions import beam_action_points
from footingsec7.beam_perimeter_catalogue import perimeter_candidates
from footingsec7.variant_coverage import compare_variant_ids

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('envelope',type=Path);p.add_argument('previous',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    pr=json.loads(a.projection.read_text());e=json.loads(a.envelope.read_text());previous=json.loads(a.previous.read_text())
    for r in (pr,e,previous):require_reference(r['reference_version'],r['reference_code_digest'])
    if pr['input_sha256']!=digest(a.project) or e['projection_sha256']!=digest(a.projection) or previous['projection_sha256']!=digest(a.projection) or previous['envelope_sha256']!=digest(a.envelope):raise ValueError('Origem não coincide.')
    if not compare_variant_ids([(r['case'],r['kind']) for r in pr['inventory']],[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Conjunto de variantes incompleto.')
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));mat,geo=project.materials,project.geometry;cover=geo.c_nom;out=[]
    for b in pr['config']['beams']:
        name=b['name'];prev=next(x for x in previous['beams'] if x['beam']==name)
        if prev['status']!='NENHUM CANDIDATO DEMONSTRADO NO CATÁLOGO':continue
        groups={}
        for case in pr['cases']:
            beam=next(v for v in case['beam_actions'] if v['name']==name)
            groups.setdefault(case['kind'],[]).extend((case['case'],where,list(acts)) for acts,where in beam_action_points(beam))
        el=groups['ELU'];qp=groups['ELS_QP'];els=[v for k,g in groups.items() if k.startswith('ELS') for v in g]
        if len(el)!=prev['expected_points']:raise ValueError('Número de secções divergente.')
        cat=choose_beam_candidate([v[2] for v in el],[v[2] for v in qp],[v[2] for v in els],b['b'],b['h'],cover,geo,mat,return_catalogue=True)
        cat=perimeter_candidates(b,cat,cover,mat)
        bad={(r['failure']['case'],r['failure']['section']) for r in prev['attempts'] if r['failure']}
        order=sorted(el,key=lambda x:(0 if x[:2] in bad else 1,-sum(abs(v) for v in x[2][1:])))
        record=dict(beam=name,expected_points=len(el),catalogue_count=len(cat),attempts=[]);out.append(record)
        for candidate in cat:
            checked=0;failure=None
            for case,where,actions in order:
                checked+=1
                try:
                    v=check_candidate_biaxial(b,candidate,cover,mat,actions);q=longitudinal_reserve(b,candidate,cover,mat,actions,v)
                    if not q['passed'] or q['concrete_screen']>1+1e-9 or q['stirrup_ratio']>1+1e-9:
                        failure=dict(case=case,section=where,actions=actions,reason='Comparação biaxial ou reserva não demonstrada.',nm_satisfied=all(r['equilibrium_ok'] and r['strain_domain_ok'] for r in v['checks']),reserve_satisfied=q['passed']);break
                except (ValueError,TypeError,KeyError,ArithmeticError) as exc:failure=dict(case=case,section=where,reason=str(exc));break
            record['attempts'].append(dict(bars=candidate['bars'],stirrups=candidate['stirrups'],checked=checked,failure=failure))
            if failure is None:
                record.update(status='NOVO CANDIDATO LATERAL — COMPARAÇÕES SATISFEITAS',candidate=candidate,checked_points=checked);break
        else:record.update(status='NENHUM CANDIDATO LATERAL DEMONSTRADO',reason='Catálogo limitado à disposição base e aos varões laterais simétricos; não é prova de impossibilidade da secção.')
        print(name,record['status'],len(record['attempts']),flush=True)
    result=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,projection_sha256=digest(a.projection),envelope_sha256=digest(a.envelope),previous_sha256=digest(a.previous),beams=out,scope='Candidatos laterais apenas para as cinco vigas com triagem inicial favorável e sem candidato anterior demonstrado. ELS My base e comparações ELU em todos os pontos recuperados. Não adotados; sem amarração ou aprovação integral.')
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output)
if __name__=='__main__':main()
