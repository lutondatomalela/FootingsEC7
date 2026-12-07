import json
from copy import deepcopy
import numpy as np
import pytest
from shapely.geometry import box
from shapely.affinity import rotate,translate
from footingsec7.joint_port_geometry import rectangular_joint,screen_port
from footingsec7.network_dependencies import sign_network_sources
from footingsec7.reference_lock import VERSION,CODE_DIGEST
from tools.auditar_implantacao_regioes_d import run


def geometry(offset=-.45):
    g=dict(B=1.3,L=1.3,h=.5,bx=.4,ly=.25,column_shape='rectangular',column_offset_x=0.,column_offset_y=offset,c_nom=.075)
    m=dict(name='F',x=0.,y=0.,B=1.3,L=1.3,h=.5,angle_deg=0.)
    return g,m


def test_exact_75mm_edge_no_straight():
    g,m=geometry();b,f=rectangular_joint(m,g,(0,-.45));r=screen_port(b,f,(0,-.45),(0,1),.4,.5,.5,.075,.075,[10,20,32])
    assert r['all_below_basic_minimum']
    assert [x['signed_margin_mm'] for x in r['diameters']]==pytest.approx([-5,-10,-16])
    assert all(x['max_straight_mm']==0 for x in r['diameters'])
    assert r['ec2_design_eligibility']=='NÃO'


def test_centered_longer_projection_only_necessary():
    g,m=geometry(0);b,f=rectangular_joint(m,g,(0,0));r=screen_port(b,f,(0,0),(0,1),.4,.5,.5,.075,.075,[20])
    assert r['diameters'][0]['max_straight_mm']==pytest.approx(440)
    assert r['diameters'][0]['meets_basic_minimum']
    assert r['ec2_design_eligibility']=='NÃO'


def test_rotated_translation_invariant():
    b=box(-.65,-.65,.65,.65);f=box(-.2,-.575,.2,-.325);p=np.array([0.,-.45]);u=np.array([.15,1.]);a=.47;R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);c=np.array([200.,-80.]);
    def s(B,F,P,U):return screen_port(B,F,P,U,.4,.5,.5,.075,.075,[10,25])
    base=s(b,f,p,u);r=s(translate(rotate(b,a,origin=(0,0),use_radians=True),*c),translate(rotate(f,a,origin=(0,0),use_radians=True),*c),R@p+c,R@u)
    assert [x['signed_margin_mm'] for x in r['diameters']]==pytest.approx([x['signed_margin_mm'] for x in base['diameters']],abs=1e-7)


@pytest.mark.parametrize('bad',['offset','size','shape','outside'])
def test_invalid_registry(bad):
    g,m=geometry();p=(0,-.45)
    if bad=='offset': p=(0,0)
    elif bad=='size': m['B']=1.5
    elif bad=='shape':g['column_shape']='circular'
    else: g['column_offset_y']=-.8;p=(0,-.8)
    with pytest.raises(ValueError):rectangular_joint(m,g,p)


@pytest.mark.parametrize('bad',['height','direction','diameter','repeat','empty'])
def test_invalid_port(bad):
    g,m=geometry();b,f=rectangular_joint(m,g,(0,-.45));args=[b,f,(0,-.45),(0,1),.4,.5,.5,.075,.075,[20]]
    if bad=='height':args[5]=.6
    elif bad=='direction':args[3]=(0,0)
    elif bad=='diameter':args[9]=[0]
    elif bad=='repeat':args[9]=[20,20]
    else:args[9]=[]
    with pytest.raises(ValueError):screen_port(*args)


def fixture():
    g,m=geometry();coords={'1':dict(x=0.,y=-.45),'2':dict(x=-2.,y=-.45),'3':dict(x=2.,y=-.45),'4':dict(x=0.,y=2.)}
    reg=[dict(name='F',kind='isolated',nodes=['1'],geometry=g)]
    bs=[dict(name='B'+str(k),start='F',end='O'+str(k),start_node='1',end_node=str(k),b=.4,h=.5) for k in (2,3,4)]
    cfg=sign_network_sources(dict(members=[m],beams=bs),reg,coords)
    p=dict(foundation_registry=reg,node_coordinates=coords,geometry=g)
    common=dict(reference_version=VERSION,reference_code_digest=CODE_DIGEST,input_sha256='source',projection_sha256='projection');xy=np.array([0.,-.45]);origin=np.zeros(3);rows=[];sec=[]
    for case in ('one','two'):
        inc=[];sw={}
        for k,b in zip((2,3,4),bs):
            v=np.array([coords[str(k)]['x'],coords[str(k)]['y']])-xy;v/=np.linalg.norm(v);n=np.array([-v[1],v[0]]);P=np.array([[*(xy+i*n*.4/(2*np.sqrt(3))),j*.5/(2*np.sqrt(3))] for i in (-1,1) for j in (-1,1)]);F=np.array([[k,1.,2.]]*4);Q=np.r_[xy,0.];W=np.r_[F.sum(axis=0),np.cross(P-Q,F).sum(axis=0)];T=np.r_[W[:3],W[3:]+np.cross(Q-origin,W[:3])];
            inc.append(dict(beam=b['name'],side='A',xy_m=xy.tolist(),force_moment_at_node=W.tolist(),at_origin=T.tolist()));sw[b['name']+'/A']=T.tolist();sec.append(dict(member='F',case=case,beam=b['name'],side='A',source_wrench=W.tolist(),xyz_m=P.tolist(),forces_kN=F.tolist()))
        rows.append(dict(member='F',case=case,kind='ELU',passed=True,origin_xyz_m=origin.tolist(),incident_beams=inc,source_wrenches=sw))
    eq=dict(common,rows=rows);cont=dict(common,joints=[dict(member='F',node='1',beams=['B2','B3'],sides=['A','A'],states=[dict(case=c) for c in ('one','two')])]);return p,cfg,eq,cont,sec,'source'


def test_archive_crosswalk_json():
    r=run(*fixture());assert r['count_wrenches']==6;assert r['joints'][0]['variants']==2
    assert len(r['joints'][0]['ports'])==3;json.dumps(r,allow_nan=False)


@pytest.mark.parametrize('bad',['source','case','repeat','wrench','point','extra','missing','signature'])
def test_archive_rejects_bad_inputs(bad):
    a=list(deepcopy(fixture()))
    if bad=='source':a[5]='other'
    elif bad=='case':a[2]['rows'].pop()
    elif bad=='repeat':a[4].append(a[4][0])
    elif bad=='wrench':a[4][0]['source_wrench'][0]+=1
    elif bad=='point':a[4][0]['xyz_m'][0][0]+=.01
    elif bad=='extra':a[4].append(dict(a[4][0],case='extra'))
    elif bad=='missing':a[2]['rows'][0]['incident_beams'].pop()
    else:a[0]['node_coordinates']['2']['x']=-3.
    with pytest.raises((ValueError,KeyError)):run(*a)
