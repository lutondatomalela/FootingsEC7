"""Study common continuous reinforcement in specified near-collinear beam pairs.
Preserves pinned MEF actions. Never adopts steel or qualifies a whole joint.
"""
import argparse,hashlib,json,sys,os
from pathlib import Path
import numpy as np
from shapely.geometry import box,Point
from shapely.affinity import rotate,translate
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.reference_lock import require_reference
from footingsec7.variant_coverage import compare_variant_ids
from footingsec7.network_beam_search import choose_beam_candidate
from footingsec7.beam_perimeter_catalogue import perimeter_candidates
from footingsec7.beam_span_actions import beam_action_points
from footingsec7.beam_continuous_joint import bar_transfer_envelope
from footingsec7.beam_continuous_joint import common_joint_paths,face_actions,stress_intervals,differential_bond


def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def layout_key(c):return (c['beam_bar_diameter_mm'],c['beam_stirrup_diameter_mm'],round(c['As_provided'],6),c.get('beam_side_bars_per_face',0))

def base_catalogue(b,rows,geo,mat,cover):
    g={}
    for case,row in rows:g.setdefault(case['kind'],[]).extend(v for v,k in beam_action_points(row))
    return choose_beam_candidate(g['ELU'],g['ELS_QP'],[v for k,s in g.items() if k.startswith('ELS') for v in s],b['b'],b['h'],cover,geo,mat,return_catalogue=True)

def catalogue(b,rows,geo,mat,cover):
    c=base_catalogue(b,rows,geo,mat,cover);out={}
    # Keep strongest stirrup arrangement for each identical longitudinal layout.
    for a in c+perimeter_candidates(b,c,cover,mat):
        k=layout_key(a)
        if k not in out or a['Asw_s_provided_mm2_mm']>out[k]['Asw_s_provided_mm2_mm']:out[k]=a
    return out

def evaluate_pair(pr,project,inv,spec,domain="support_face"):
    member,name_a,side_a,name_b,side_b=spec.split(':')
    if name_a==name_b or side_a not in ('A','B') or side_b not in ('A','B'):raise ValueError('Par de vigas inválido.')
    mat,geo=project.materials,project.geometry;cover=geo.c_nom
    beams={b['name']:b for b in pr['config']['beams']};members={b['name']:b for b in pr['config']['members']};m=members[member];ba,bb=beams[name_a],beams[name_b]
    if any(member in u['members'] for u in pr['union_audit']):raise ValueError('Este ensaio exige sapata física independente dentro da rede.')
    ends=[];rows=[];node=None
    for b,name,side in [(ba,name_a,side_a),(bb,name_b,side_b)]:
        key='start' if side=='A' else 'end'
        if b[key]!=member or (node is not None and str(b[key+'_node'])!=node):raise ValueError('As vigas não partilham a ligação declarada.')
        node=str(b[key+'_node']);rr=[]
        for case in pr['cases']:
            vals=[r for r in case['beam_actions'] if r['name']==name]
            if len(vals)!=1 or vals[0]['internal_rib'] or vals[0][key]!=member or str(vals[0]['node_'+side])!=node:raise ValueError('Cadastro da viga incompatível.')
            v=vals[0]
            if rr and any(v[k]!=rr[0][1][k] for k in ('global_A','global_B','span_m')):raise ValueError('Geometria do vão variável.')
            if not v.get('span_sections'):raise ValueError('Secções físicas não recuperadas.')
            rr.append((case,v))
        rows.append(rr);ends.append(dict(rr[0][1],side=side))
    candidates=[x for x in inv['support_coverage'] if x['element']==member and str(x['node'])==node]
    if len(candidates)!=1:raise ValueError('Face do apoio ausente ou ambígua.')
    x,y,b,l,s=candidates[0]['geometry']
    def world(poly):return translate(rotate(poly,m.get('angle_deg',0),origin=(0,0)),m['x'],m['y'])
    face=world(Point(x,y).buffer(b/2,quad_segs=64) if s=='circular' else box(x-b/2,y-l/2,x+b/2,y+l/2));base=world(box(-m['B']/2,-m['L']/2,m['B']/2,m['L']/2))
    e=next(x for x in project.foundation_registry if x['name']==member);pad_cover=e.get('geometry',{}).get('c_nom',cover)
    ca,cb=[catalogue(b,r,geo,mat,cover) for b,r in zip((ba,bb),rows)]
    inset=[dict(beam=b['name'],extra_cover_mm=d,base_catalogue_count=len(base_catalogue(b,r,geo,mat,cover+d/1000))) for b,r in zip((ba,bb),rows) for d in (5,10,20,40,50)]
    out=dict(domain=domain,member=member,node=node,beams=[name_a,name_b],sides=[side_a,side_b],inset_screen=inset,common_layouts=len(ca.keys()&cb.keys()),attempts=[])
    expected=[str(r['case']) for r in pr['inventory'] if r['kind']=='ELU']
    keys=sorted(ca.keys()&cb.keys(),key=lambda k:(2*k[2]+2*k[3]*np.pi*k[0]**2/4,k[0],k[1]))
    for k in keys:
        a,b=ca[k],cb[k];attempt=dict(layout=list(k),candidate_A=a,candidate_B=b);out['attempts'].append(attempt)
        try:geometry=common_joint_paths(base,face,*ends,ba,bb,a,b,cover,mat,pad_h_m=m['h'],pad_cover_m=pad_cover,domain=domain)
        except (ValueError,ArithmeticError) as exc:attempt.update(status='GEOMETRIA NÃO DEMONSTRADA',reason=str(exc));continue
        attempt.update(min_clear_mm=geometry['min_clear_mm'],angle_deg=geometry['angle_deg'],distance_A_m=geometry['distance_A_m'],distance_B_m=geometry['distance_B_m'],minimum_straight_mm=min(x['straight_mm'] for x in geometry['paths']))
        try:
            states=[];count=0
            for (case,ra),(other,rb) in zip(*rows):
                if case['case']!=other['case'] or case['kind']!=other['kind']:raise ValueError('Casos não concomitantes.')
                if case['kind']!='ELU':continue
                intervals=[];actions=[]
                for beam,cand,v,side,dist in [(ba,a,ra,side_a,geometry['distance_A_m']),(bb,b,rb,side_b,geometry['distance_B_m'])]:
                    for action,where in beam_action_points(v):
                        count+=1
                        try:stress_intervals(beam,cand,cover,mat,action)
                        except ValueError as exc:raise ValueError(f'{beam["name"]} {case["case"]} {where}: {exc}') from exc
                    action=face_actions(v,side,dist);intervals.append(stress_intervals(beam,cand,cover,mat,action));actions.append(action)
                (lo_a,hi_a),(lo_b,hi_b)=intervals
                states.append(dict(case=case['case'],actions_A=actions[0],actions_B=actions[1],lo_A=lo_a.tolist(),hi_A=hi_a.tolist(),lo_B=lo_b.tolist(),hi_B=hi_b.tolist()))
            bond=differential_bond(geometry['paths'],states,expected,mat)
        except (ValueError,ArithmeticError) as exc:attempt.update(status='COMPARAÇÃO RESISTENTE NÃO DEMONSTRADA',reason=str(exc),checked_points=count);continue
        attempt.update(bond=bond,status='COMPARAÇÕES CONDICIONAIS' if bond['passed'] else 'ADERÊNCIA DIFERENCIAL NÃO DEMONSTRADA',checked_points=count,max_bond_ratio=max(v['ratio'] for v in bond['bars']))
        if bond['passed']:
            out.update(status='CANDIDATO CONTÍNUO — REGIÃO D POR VERIFICAR',geometry=geometry,bond=bond,bar_transfer=bar_transfer_envelope(geometry["paths"],states,expected),states=states,candidate_A=a,candidate_B=b,checked_points=count);break
    else:out.update(status='SEM CANDIDATO CONTÍNUO DEMONSTRADO')
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('support_inventory',type=Path);p.add_argument('output',type=Path);p.add_argument('--joint',action='append',required=True,help='fundação:vigaA:extremoA:vigaB:extremoB');p.add_argument('--domain',choices=['support_face','receiving_prism'],default='support_face');a=p.parse_args()
    pr=json.loads(a.projection.read_text());inv=json.loads(a.support_inventory.read_text())
    for r in (pr,inv):require_reference(r['reference_version'],r['reference_code_digest'])
    if pr['input_sha256']!=digest(a.project) or inv['projection_sha256']!=digest(a.projection) or inv['input_sha256']!=digest(a.project):raise ValueError('Origem não coincide.')
    if not compare_variant_ids([(r['case'],r['kind']) for r in pr['inventory']],[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Variantes de referência incompletas.')
    if len(set(a.joint))!=len(a.joint):raise ValueError('Ligações repetidas.')
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));out=[]
    for spec in a.joint:
        q=evaluate_pair(pr,project,inv,spec,a.domain);out.append(q);print(q['member'],q['status'],len(q['attempts']),flush=True)
    r=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,domain=a.domain,projection_sha256=digest(a.projection),input_sha256=digest(a.project),support_inventory_sha256=digest(a.support_inventory),joints=out,scope='Continuidade geométrica e triagem resistente nas secções ELU de referência e nos planos projetados do apoio; sem adoção, sem prova de transferência integral STM, montagem global, estribos, arranques, armadura da sapata ou ELS biaxial integral.')
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(r,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output)
if __name__=='__main__':main()
