"""Audit the straight extensions of the explicit common beam candidates.
Uses original reference actions/geometry without resolving the MEF. No adoption.
"""
import argparse,json,sys,hashlib,os
from pathlib import Path
from shapely.geometry import Polygon,box,Point
from shapely.affinity import rotate,translate
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.reference_lock import require_reference
from footingsec7.network_beam_anchorage import screen_end
from footingsec7.beam_anchorage_detail import end_demands, detail_end, audit_candidate_assembly
from footingsec7.variant_coverage import compare_variant_ids

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('previous',type=Path);p.add_argument('side_bars',type=Path);p.add_argument('support_inventory',type=Path);p.add_argument('output',type=Path);p.add_argument('--detalhar',action='store_true',help='Avaliar tensões por varão e trajetos comuns em todas as variantes ELU.');a=p.parse_args()
    pr=json.loads(a.projection.read_text());old=json.loads(a.previous.read_text());new=json.loads(a.side_bars.read_text());inv=json.loads(a.support_inventory.read_text())
    for r in (pr,old,new,inv):require_reference(r['reference_version'],r['reference_code_digest'])
    if pr['input_sha256']!=digest(a.project) or any(r['projection_sha256']!=digest(a.projection) for r in (old,new,inv)) or new['previous_sha256']!=digest(a.previous):raise ValueError('Origem não coincide.')
    if not compare_variant_ids([(r['case'],r['kind']) for r in pr['inventory']],[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Conjunto de variantes incompleto.')
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));mat,geo=project.materials,project.geometry
    candidates={x['beam']:x['candidate'] for r in (old,new) for x in r['beams'] if 'candidate' in x};members={x['name']:x for x in pr['config']['members']};owners={m:u for u in pr['union_audit'] for m in u['members']};entries={e['name']:e for e in project.foundation_registry}
    support_list=inv.get('partition',{}).get('all_supports',inv['support_coverage']);support_map={(x['element'],x['node']):x['geometry'] for x in support_list}
    if len(support_map)!=len(support_list):raise ValueError('Apoios repetidos.')
    def cover(name):return entries[name].get('geometry',{}).get('c_nom',geo.c_nom)
    def world(poly,m):return translate(rotate(poly,m.get('angle_deg',0),origin=(0,0)),m['x'],m['y'])
    def face(g,m):
        x,y,b,l,s=g;return world(Point(x,y).buffer(b/2,quad_segs=64) if s=='circular' else box(x-b/2,y-l/2,x+b/2,y+l/2),m)
    out=[];first=pr['cases'][0]
    for b in pr['config']['beams']:
        name=b['name'];c=candidates.get(name)
        if c is None:continue
        rr=next(x for x in first['beam_actions'] if x['name']==name);axis=np.asarray(rr['global_B'])-np.asarray(rr['global_A'])
        for side,field,nodekey in (('A','start','start_node'),('B','end','end_node')):
            member=b[field];m=members[member];node=str(b[nodekey]);owner=owners.get(member);physical=owner['name'] if owner else member;g=support_map.get((member,node));point=rr['global_'+side]
            # Exact reference element endpoints and physical ownership.
            if rr[field]!=physical or str(rr['node_'+side])!=node:raise ValueError('Extremidade/cadastro divergente: '+name)
            if any(next(x for x in case['beam_actions'] if x['name']==name)['global_'+side]!=point for case in pr['cases']):raise ValueError('Posição da extremidade varia entre combinações.')
            if owner:
                base=Polygon(owner['polygon_global']);pad_cover=max(cover(k) for k in owner['members']);heights={members[k]['h'] for k in owner['members']}
                if len(heights)!=1:raise ValueError('Altura variável na união; extensão reta não demonstrada.')
                h=next(iter(heights))
            else:base=world(box(-m['B']/2,-m['L']/2,m['B']/2,m['L']/2),m);pad_cover=cover(member);h=m['h']
            r=screen_end(base,point,axis,side,b,c,mat,beam_cover_m=geo.c_nom,pad_cover_m=pad_cover,pad_h_m=h,support_face=face(g,m) if g else None)
            if a.detalhar:
                states=[]
                for case in pr['cases']:
                    if case['kind']!='ELU':continue
                    ar=next(x for x in case['beam_actions'] if x['name']==name)
                    sections=[v for v in ar.get('span_sections',[]) if v['section']==side]
                    if len(sections)!=1 or len(sections[0]['actions'])!=6:raise ValueError('Secção física da extremidade não recuperada.')
                    v=sections[0];expected=np.asarray(ar['end_'+side],float)*(-1 if side=='A' else 1)
                    if not np.allclose(v['actions'],expected,rtol=1e-7,atol=1e-6):raise ValueError('Convenção dos esforços de extremidade incompatível.')
                    states.append((case['case'],v['actions']))
                demands=end_demands(b,c,geo.c_nom,mat,states)
                r['demand_screen']=demands
                r['detail_screen']=detail_end(r,demands,mat,pad_h_m=h,pad_cover_m=pad_cover)
                print(name,side,demands['variant_count'],r['detail_screen']['status'],flush=True)
            out.append(dict(beam=name,member=member,physical_element=physical,node=node,bar_arrangement=c['bars'],**r))
    result=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,projection_sha256=digest(a.projection),candidate_count=len(candidates),ends=len(out),fully_yielded_geometry_satisfied=sum(r['passed'] for r in out),face_not_validated=sum(not r['face_validated'] for r in out),rows=out,scope='Comprimentos retos dos candidatos comuns, a partir do plano exterior conservador do apoio real. Sem prova de que a força a ancorar seja fyd, de gancho ou da transferência completa da região D. Nenhuma armadura adotada.')
    if a.detalhar:
        result.update(detailed=True,ends_with_complete_demands=sum(r['demand_screen']['complete'] for r in out),ends_with_common_geometry=sum(r['detail_screen']['arrangement_found'] for r in out),ends_with_straight_geometry=sum(r['detail_screen']['arrangement_found'] and all(b['path']['kind']=='reta' for b in r['detail_screen']['bars']) for r in out),ends_with_bends=sum(r['detail_screen']['arrangement_found'] and any(b['path']['kind']=='dobra90' for b in r['detail_screen']['bars']) for r in out),scope='Comparações de amarração por varão, para as forças da secção extrema MEF e a geometria nominal; não demonstra a força de transferência da região D nem a armadura executiva. Nenhuma disposição adotada.')
        result['assembly_screen']=audit_candidate_assembly(out,first['beam_actions'],mat)
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output)
    print(result['candidate_count'],result['ends'],result['fully_yielded_geometry_satisfied'],result['face_not_validated'],flush=True)
if __name__=='__main__':main()
