"""Cross-reference physical joint geometry with archived reference wrenches.

Requires the actual source project, signed network, v2.1.35 equilibrium and
continuity, and v2.1.36 nominal-section records. No new FE solve.
"""
import argparse,hashlib,json,sys
from pathlib import Path

import numpy as np
from shapely.geometry import Point
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.joint_port_geometry import rectangular_joint,screen_port
from footingsec7.network_dependencies import network_source_issues
from footingsec7.reference_lock import require_reference
from footingsec7.variant_coverage import compare_variant_ids
from footingsec7.data import VERSION


def unique(rows,key):
    d={}
    for r in rows:
        k=key(r)
        if k in d: raise ValueError(f'Identidade repetida: {k}')
        d[k]=r
    return d


def compare(a,b):
    x,y=np.asarray(a,float),np.asarray(b,float)
    if x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all() or not np.allclose(x,y,rtol=1e-9,atol=1e-7):
        raise ValueError('Identidades/ações incompatíveis entre arquivos.')


def run(project,config,equilibrium,continuity,sections,source_sha,*,diameters=(10,12,16,20,25,32)):
    for d in (equilibrium,continuity):
        require_reference(d['reference_version'],d['reference_code_digest'])
        if d['input_sha256']!=source_sha: raise ValueError('Projeto de origem não coincide.')
    if equilibrium['projection_sha256']!=continuity['projection_sha256']: raise ValueError('Projeções de origem distintas.')
    registry=project['foundation_registry'];coords=project['node_coordinates'];issues=network_source_issues(config,registry,coords)
    if issues: raise ValueError('; '.join(issues))
    members=unique(config['members'],lambda r:r['name']);beams=unique(config['beams'],lambda r:r['name']);reg=unique(registry,lambda r:r['name']); joints=unique(continuity['joints'],lambda r:r['member'])
    eq=unique(equilibrium['rows'],lambda r:(r['member'],r['case']));sec=unique(sections,lambda r:(r['member'],r['case'],r['beam'],r['side']))
    out=[];seen=set();beam_cover=float(project['geometry']['c_nom'])
    for name,j in joints.items():
        if any(name in g for g in config.get('merged_plate_groups',[])): raise ValueError('Placa não independente.')
        m=members[name];g=reg[name]['geometry'];node=str(j['node']);xy=np.array([coords[node]['x'],coords[node]['y']]);base,face=rectangular_joint(m,g,xy)
        if node not in list(map(str,reg[name]['nodes'])): raise ValueError('Nó não coincide com o cadastro.')
        cases=[r['case'] for r in j['states']]; rows=[r for (n,c),r in eq.items() if n==name]
        if not compare_variant_ids(cases,[r['case'] for r in rows])['variant_identity_ok'] or any(r['kind']!='ELU' or not r['passed'] for r in rows): raise ValueError('Cobertura/equilíbrio ELU incompatível.')
        ports=[];expected={}
        for b in beams.values():
            if name not in (b['start'],b['end']):continue
            side='A' if b['start']==name else 'B'; key='start' if side=='A' else 'end'; other='end' if side=='A' else 'start'
            if str(b[key+'_node'])!=node:raise ValueError('Nó da viga incompatível.')
            n=coords[str(b[other+'_node'])];direction=np.array([n['x'],n['y']])-xy
            p=screen_port(base,face,xy,direction,float(b['b']),float(b['h']),float(m['h']),float(g['c_nom']),beam_cover,diameters)
            port=(b['name'],side);expected[port]=p
            p.update(beam=b['name'],side=side,beam_width_m=float(b['b']),beam_height_m=float(b['h']),role='par contínuo' if b['name'] in j['beams'] else 'outra viga incidente',nominal_points_in_column=None,nominal_points_in_pad=None,archive_cases=0,max_abs_wrench_residual=0.,max_abs_source_component_difference=0.)
            ports.append(p)
        if set(zip(j['beams'],j['sides']))-set(expected):raise ValueError('Par contínuo não coincide com a rede.')
        for r in rows:
            origin=np.asarray(r['origin_xyz_m'],float);compare(origin,[m['x'],m['y'],0.]); inc=unique(r['incident_beams'],lambda a:(a['beam'],a['side']))
            if set(inc)!=set(expected):raise ValueError('Vigas incidentes incompletas.')
            for k,a in inc.items():
                p=expected[k]; key=(name,r['case'],*k);s=sec[key];seen.add(key)
                compare(a['xy_m'],xy);compare(a['force_moment_at_node'],s['source_wrench'])
                P=np.asarray(s['xyz_m'],float);F=np.asarray(s['forces_kN'],float);Q=np.r_[xy,0.]
                if P.shape!=(4,3) or F.shape!=(4,3) or not np.isfinite(P).all() or not np.isfinite(F).all():raise ValueError('Quadratura inválida.')
                compare(P.mean(axis=0),Q);d=np.array(p['span_direction_xy']);compare((P[:,:2]-xy)@d,np.zeros(4))
                # Four distinct Gauss points of the declared nominal rectangle.
                t=np.array([-d[1],d[0]]);yy=(P[:,:2]-xy)@t;zz=P[:,2];by=p['beam_width_m']/(2*np.sqrt(3));hz=p['beam_height_m']/(2*np.sqrt(3))
                compare(np.abs(yy),np.full(4,by));compare(np.abs(zz),np.full(4,hz))
                if len(set(zip(np.sign(yy),np.sign(zz))))!=4:raise ValueError('Quadratura nominal repetida ou incompleta.')
                W=np.r_[F.sum(axis=0),np.cross(P-Q,F).sum(axis=0)];compare(W,s['source_wrench']);compare(np.r_[W[:3],W[3:]+np.cross(Q-origin,W[:3])],a['at_origin']);compare(a['at_origin'],r['source_wrenches']['/'.join(k)])
                p['max_abs_wrench_residual']=max(p['max_abs_wrench_residual'],float(np.max(np.abs(W-np.array(s['source_wrench'])))))
                p['max_abs_source_component_difference']=max(p['max_abs_source_component_difference'],float(np.max(np.abs(np.array(a['force_moment_at_node'])-np.array(s['source_wrench'])))))
                bcount=sum(base.buffer(1e-8).covers(Point(q[:2])) and abs(q[2])<=float(m['h'])/2+1e-8 for q in P); fcount=sum(face.buffer(1e-8).covers(Point(q[:2])) for q in P)
                if p['archive_cases'] and (p['nominal_points_in_pad']!=bcount or p['nominal_points_in_column']!=fcount):raise ValueError('Geometria da quadratura variável.')
                p.update(nominal_points_in_pad=int(bcount),nominal_points_in_column=int(fcount),archive_cases=p['archive_cases']+1)
        out.append(dict(member=name,node=node,variants=len(cases),pad_outline_xy=list(map(list,base.exterior.coords)),column_outline_xy=list(map(list,face.exterior.coords)),pad_cover_mm=g['c_nom']*1000,physical_gap_mm=base.boundary.distance(face)*1000,ports=ports,status='REGIÃO D POR VERIFICAR'))
    if seen!=set(sec) or set(eq)!={(r['member'],c['case']) for r in out for c in joints[r['member']]['states']}:raise ValueError('Arquivo com casos/torsores não cruzados.')
    return dict(postprocess_version=VERSION,reference_version=equilibrium['reference_version'],reference_code_digest=equilibrium['reference_code_digest'],input_sha256=source_sha,projection_sha256=equilibrium['projection_sha256'],count_wrenches=len(seen),joints=out,scope='Implantação física em planta e correspondência de arquivos nominais. Não recupera trações nas faces reais, não adota armaduras, não verifica o campo STM ou a montagem.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('project','config','equilibrium','continuity','sections','output'):p.add_argument(key,type=Path)
    a=p.parse_args();raw=a.project.read_bytes();files=(a.config,a.equilibrium,a.continuity,a.sections)
    r=run(json.loads(raw.decode('utf-8-sig')),*(json.loads(f.read_text(encoding='utf-8-sig')) for f in files),hashlib.sha256(raw).hexdigest());r['archive_sha256']={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    a.output.parent.mkdir(exist_ok=True,parents=True);a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False));print(f'{r["count_wrenches"]} torsores cruzados; {len(r["joints"])} ligações por verificar.')

if __name__=='__main__':main()
