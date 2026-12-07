"""Evaluate hypothetical hooks using the validated implantation and original project."""
import argparse,hashlib,json,sys
from pathlib import Path
from shapely.geometry import Polygon
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.joint_hook_screen import screen_hooks
from footingsec7.data import Materials,VERSION
from footingsec7.reference_lock import require_reference


def run(project,implantation,sha):
    require_reference(implantation['reference_version'],implantation['reference_code_digest'])
    if sha!=implantation['input_sha256']:raise ValueError('Projeto diferente.')
    mat=Materials(**project['materials']); output=[]
    for j in implantation['joints']:
        n=project['node_coordinates'][j['node']]; p=(n['x'],n['y'])
        for port in j['ports']:
            if port['role']!='outra viga incidente':continue
            for phi in (10,12,16,20,25,32):
                for spacing in (75,100,150):
                    args=dict(width_mm=port['beam_width_m']*1000,height_mm=port['beam_height_m']*1000,cover_mm=j['pad_cover_mm'],beam_cover_mm=project['geometry']['c_nom']*1000,phi_mm=phi,mat=mat,spacing_mm=spacing,stirrup_mm=8,other_phi_mm=16)
                    geo=(Polygon(j['pad_outline_xy']),Polygon(j['column_outline_xy']),p,port['span_direction_xy'])
                    r=screen_hooks(*geo,**args)
                    group=screen_hooks(*geo,**args,centered_group=True)
                    output.append(dict(member=j['member'],beam=port['beam'],**r,centered_study=group))
    return dict(version=VERSION,input_sha256=sha,reference_version=implantation['reference_version'],rows=output,adopted=False)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('project','implantation','output'):p.add_argument(k,type=Path)
    a=p.parse_args();raw=a.project.read_bytes();r=run(json.loads(raw),json.loads(a.implantation.read_text()),hashlib.sha256(raw).hexdigest());r['implantation_sha256']=hashlib.sha256(a.implantation.read_bytes()).hexdigest();a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False));print(len(r['rows']),'estudos condicionais; nenhuma adoção.')
