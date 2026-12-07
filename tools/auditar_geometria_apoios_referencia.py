"""Measure the actual bearing footprint, without changing pinned geometry."""
import argparse,json,sys,hashlib,os
from pathlib import Path
from math import radians,cos,sin
from shapely.geometry import Polygon,box
from shapely.affinity import rotate,translate
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.reference_lock import require_reference
from footingsec7.punching_support_geometry import audit_support_footprint

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('projection',type=Path);p.add_argument('punching',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    pr=json.loads(a.projection.read_text());pu=json.loads(a.punching.read_text())
    for r in (pr,pu):require_reference(r['reference_version'],r['reference_code_digest'])
    if pu['projection_sha256']!=hashlib.sha256(a.projection.read_bytes()).hexdigest() or pu['input_sha256']!=pr['input_sha256']:raise ValueError('Origem divergente.')
    members={r['name']:r for r in pr['config']['members']};owners={m:u for u in pr['union_audit'] for m in u['members']};out=[]
    for s in pu['support_coverage']:
        name=s['element'];m=members[name];angle=m.get('angle_deg',0.);origin=(m['x'],m['y'])
        if name in owners:
            base=Polygon(owners[name]['polygon_global']);base=rotate(translate(base,-origin[0],-origin[1]),-angle,origin=(0,0));physical=owners[name]['name']
        else:
            base=box(-m['B']/2,-m['L']/2,m['B']/2,m['L']/2);physical=name
        v=audit_support_footprint(base,s['geometry'],angle_deg=angle)
        x,y=s['geometry'][:2];c,t=cos(radians(angle)),sin(radians(angle));global_center=[origin[0]+c*x-t*y,origin[1]+t*x+c*y]
        out.append(dict(element=name,node=s['node'],physical_element=physical,center_global_m=global_center,support_geometry=s['geometry'],**v))
    result=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],projection_sha256=pu['projection_sha256'],support_count=len(out),fully_contained=sum(r['contained'] for r in out),supports=out,scope='Geometria do cadastro e polígono físico da união nas respostas de referência. Área de sobreposição não é uma área resistente. Sem rotação automática, alteração de geometria ou crédito de resistência.')
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output)
    print(result['fully_contained'],result['support_count'],flush=True)
if __name__=='__main__':main()
