"""Audit far ends and known assembly of the proposed shared beam bars.
No physical steel adoption; unavailable cages remain explicit gaps.
"""
import argparse,hashlib,json,sys,os
from pathlib import Path
import numpy as np
from shapely.geometry import Polygon,box,Point
from shapely.affinity import rotate,translate
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.reference_lock import require_reference
from footingsec7.variant_coverage import compare_variant_ids
from footingsec7.network_beam_anchorage import screen_end
from footingsec7.beam_anchorage_detail import end_demands,detail_end
from footingsec7.beam_continuous_joint import differential_bond
from footingsec7.cage_geometry import _polyline_distance


def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def global_path(row,path,action):
    p=np.asarray(path['axis_mm'],float);A=np.asarray(action['global_A'])*1000;B=np.asarray(action['global_B'])*1000;u=(B-A)/np.linalg.norm(B-A);v=np.array([-u[1],u[0]]);side=row['side'];O,sgn=(A,-1) if side=='A' else (B,1)
    return np.c_[O+p[:,0,None]*sgn*u+p[:,1,None]*v,p[:,2]]

def audit_far(pr,project,inv,record):
    mat,geo=project.materials,project.geometry;beams={b['name']:b for b in pr['config']['beams']};members={b['name']:b for b in pr['config']['members']};owners={m:u for u in pr['union_audit'] for m in u['members']};entries={e['name']:e for e in project.foundation_registry}
    support={(x['element'],str(x['node'])):x['geometry'] for x in inv['support_coverage']}
    expected=[str(x['case']) for x in pr['inventory'] if x['kind']=='ELU'];geometry=record['geometry'];bond=differential_bond(geometry['paths'],record['states'],expected,mat)
    if not bond['passed']:raise ValueError('Comparação de aderência da continuidade não reproduzida.')
    far=[]
    for i,(name,side,candidate) in enumerate(zip(record['beams'],record['sides'],(record['candidate_A'],record['candidate_B']))):
        side='A' if side=='B' else 'B';key='start' if side=='A' else 'end';b=beams[name];member=b[key];node=str(b[key+'_node']);m=members[member];owner=owners.get(member);g=support.get((member,node));
        def world(poly):return translate(rotate(poly,m.get('angle_deg',0),origin=(0,0)),m['x'],m['y'])
        def cover(n):return entries[n].get('geometry',{}).get('c_nom',geo.c_nom)
        if g:
            x,y,w,l,s=g;face=world(Point(x,y).buffer(w/2,quad_segs=64) if s=='circular' else box(x-w/2,y-l/2,x+w/2,y+l/2))
        else:face=None
        if owner:
            base=Polygon(owner['polygon_global']);pad_cover=max(cover(k) for k in owner['members']);heights={members[k]['h'] for k in owner['members']}
            if len(heights)!=1:raise ValueError('Altura variável do prisma não abrangida.')
            h=next(iter(heights))
        else:base=world(box(-m['B']/2,-m['L']/2,m['B']/2,m['L']/2));pad_cover=cover(member);h=m['h']
        row=next(x for x in pr['cases'][0]['beam_actions'] if x['name']==name);A=np.asarray(row['global_A']);B=np.asarray(row['global_B'])
        if row[key]!=(owner['name'] if owner else member) or str(row['node_'+side])!=node:raise ValueError('Cadastro da extremidade divergente.')
        g=screen_end(base,row['global_'+side],B-A,side,b,candidate,mat,beam_cover_m=geo.c_nom,pad_cover_m=pad_cover,pad_h_m=h,support_face=face)
        states=[]
        for case in pr['cases']:
            if case['kind']!='ELU':continue
            v=next(x for x in case['beam_actions'] if x['name']==name);ss=[x for x in v['span_sections'] if x['section']==side];expected_actions=np.asarray(v['end_'+side])*(-1 if side=='A' else 1)
            if len(ss)!=1 or not np.allclose(ss[0]['actions'],expected_actions,rtol=1e-7,atol=1e-6):raise ValueError('Esforços extremos incompatíveis.')
            states.append((case['case'],ss[0]['actions']))
        demand=end_demands(b,candidate,geo.c_nom,mat,states);d=detail_end(g,demand,mat,pad_h_m=h,pad_cover_m=pad_cover)
        far.append(dict(beam=name,member=member,node=node,side=side,geometry=g,demand=demand,detail=d))
    # Use one path for each physical shared bar. Append only demonstrated
    # outer ends. Missing paths are not fabricated or marked clear.
    known=[]
    for p in geometry['paths']:
        full=np.asarray(p['full_axis_mm'],float);sag=p['sag_mm']
        for i,k in enumerate(('bar_A','bar_B')):
            e=far[i]
            if not e['detail']['arrangement_found']:continue
            z=next(x for x in e['detail']['bars'] if x['bar']==p[k]);r=next(x for x in pr['cases'][0]['beam_actions'] if x['name']==e['beam']);path=global_path(e,z['path'],r)
            if np.linalg.norm(path[0]-full[0 if i==0 else -1])>1e-5:raise ValueError('Trajeto exterior não coincide com o varão contínuo.')
            full=np.vstack([path[:0:-1],full]) if i==0 else np.vstack([full,path[1:]])
            sag=max(sag,z['path']['sag_mm'])
        known.append(dict(owner=record['member'],bar=p['bar_A'],phi=p['phi_mm'],sag=sag,axis=full))
    return far,known


def compare_known(prior,pr,joints,paths,mat):
    replaced={n for r in joints for n in r['beams']};seen=set(replaced);other=[]
    lookup={(r['beam'],r['side']):r for r in prior['rows']}
    for b in pr['cases'][0]['beam_actions']:
        name=b['name']
        if name in replaced:continue
        a,c=lookup.get((name,'A')),lookup.get((name,'B'))
        if a is None or c is None:continue
        seen.add(name);A=np.asarray(b['global_A'])*1000;B=np.asarray(b['global_B'])*1000;u=(B-A)/np.linalg.norm(B-A);v=np.array([-u[1],u[0]])
        if len(a['bars'])!=len(c['bars']):raise ValueError('Cadastro das outras vigas incompleto.')
        for x,y in zip(a['bars'],c['bars']):
            if any(abs(x[k]-y[k])>1e-7 for k in ('bar','centroid_y_mm','centroid_z_mm','area_mm2')):raise ValueError('Identidade dos varões divergente.')
            yy,zz=x['centroid_y_mm'],x['centroid_z_mm'];full=np.array([[*(A+yy*v),zz],[*(B+yy*v),zz]]);sag=0.
            for i,e in enumerate((a,c)):
                if not e['detail_screen']['arrangement_found']:continue
                q=next(z['path'] for z in e['detail_screen']['bars'] if z['bar']==x['bar']);path=global_path(e,q,b)
                if np.linalg.norm(path[0]-full[0 if i==0 else -1])>1e-5:raise ValueError('Trajeto exterior divergente.')
                full=np.vstack([path[:0:-1],full]) if i==0 else np.vstack([full,path[1:]]);sag=max(sag,q['sag_mm'])
            other.append(dict(owner=name,bar=x['bar'],phi=a['bar_diameter_mm'],sag=sag,axis=full))
    clashes=[];spacing=[];uncertain=[];count=0
    for i,a in enumerate(paths):
        for b in paths[i+1:]+other:
            count+=1;p,q=a['axis'],b['axis'];rad=(a['phi']+b['phi'])/2;err=a['sag']+b['sag'];clear=max(20.,mat.max_aggregate_mm+5,a['phi'],b['phi'])
            gap=np.linalg.norm(np.maximum(0.,np.maximum(p.min(axis=0)-q.max(axis=0),q.min(axis=0)-p.max(axis=0))))
            if gap>rad+clear+err+1e-7:continue
            d=_polyline_distance(p,q)-rad;lo,hi=d-err,d+err
            rec=dict(group_A=a['owner'],bar_A=a['bar'],group_B=b['owner'],bar_B=b['bar'],clearance_lower_mm=lo,clearance_upper_mm=hi,screen_clear_mm=clear)
            if hi< -1e-7:clashes.append(rec)
            elif lo< -1e-7:uncertain.append(rec)
            elif lo<clear-1e-7:spacing.append(rec)
    missing=sorted({b['name'] for b in pr['config']['beams']}-seen)
    return dict(pairs=count,shared_paths=len(paths),other_known_paths=len(other),clashes=clashes,uncertain=uncertain,spacing=spacing,beams_without_candidates=missing,missing_incident={r['member']:[b['name'] for b in pr['config']['beams'] if r['member'] in (b['start'],b['end']) and b['name'] in missing] for r in joints},scope='Compara os novos trajetos contínuos com os trajetos longitudinais conhecidos, incluindo as extensões exteriores demonstradas. Não inclui outras vigas sem candidato, extensões não resolvidas, estribos, arranques ou grelhas; nunca aprovação executiva.')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('support_inventory',type=Path);p.add_argument('continuous',type=Path);p.add_argument('previous',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    pr=json.loads(a.projection.read_text());inv=json.loads(a.support_inventory.read_text());c=json.loads(a.continuous.read_text());previous=json.loads(a.previous.read_text())
    for r in (pr,inv,c,previous):require_reference(r['reference_version'],r['reference_code_digest'])
    if digest(a.project)!=pr['input_sha256'] or any(r['projection_sha256']!=digest(a.projection) for r in (inv,c,previous)) or c['support_inventory_sha256']!=digest(a.support_inventory):raise ValueError('Origem não coincide.')
    if not compare_variant_ids([(r['case'],r['kind']) for r in pr['inventory']],[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Cobertura de referência incompleta.')
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));joints=[r for r in c['joints'] if 'geometry' in r];out=[];paths=[]
    for r in joints:
        ends,known=audit_far(pr,project,inv,r);out.extend(ends);paths.extend(known);print(r['member'],[(x['member'],x['detail']['status']) for x in ends],flush=True)
    assembly=compare_known(previous,pr,joints,paths,project.materials);result=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,projection_sha256=digest(a.projection),continuous_sha256=digest(a.continuous),previous_sha256=digest(a.previous),far_ends=out,assembly=assembly)
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output);print({k:v for k,v in assembly.items() if k not in ('clashes','uncertain','spacing')},flush=True)
if __name__=='__main__':main()
