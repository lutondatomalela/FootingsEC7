import pytest
from footingsec7.r03c_beam_nm import screen_beams
from footingsec7.r03c_section_resistance import Material

MAT=Material(20,435,33000,200000,2.9)
OPT={'V':{'A':dict(As_face_mm2=1000,axis_mm=60),'B':dict(As_face_mm2=2000,axis_mm=60)}}


def project(pairs):
    rows=[]
    for i,(n,m) in enumerate(pairs):
        rows.append(dict(kind='ELU',case=str(i),tag='g',factor=1,
            beams={'V':[-n,0,12,0,m,0,n,0,12,0,-m,0]}))
    beam=dict(name='V',b=.4,h=.6,clear_length=4)
    return dict(components=[dict(analysis=dict(variants=rows,beam_geometry=[beam]))])


def test_non_extreme_pair_controls():
    meshes={'a':project([(0,180),(800,0),(300,90)]),'b':project([(0,180),(800,0),(300,150)])}
    v=screen_beams(meshes,OPT,MAT,25)['V']
    a=v['candidates']['A']
    assert a['states']==18 and not a['within_nm']
    t=a['governing']
    assert (t['mesh'],t['case'],t['x_m'])==('b','2',2)
    assert t['actions']['My']==pytest.approx(-162)
    assert a['moment_ratio']==pytest.approx(162/149.24,rel=.001)
    assert v['least_area_nm']=='B' and not v['design_eligible']


def test_outside_axial_capacity():
    v=screen_beams({'a':project([(2200,0)])},OPT,MAT,25)['V']
    assert v['least_area_nm'] is None
    assert all(c['moment_ratio'] is None and c['invalid_states']==3 for c in v['candidates'].values())


@pytest.mark.parametrize('bad',[{}, {'X':OPT['V']},{'V':{}},
    {'V':{'bad':dict(axis_mm=301,As_face_mm2=1000)}}])
def test_bad_input(bad):
    with pytest.raises(ValueError):
        screen_beams({'a':project([(0,0)])},bad,MAT,25)


@pytest.mark.parametrize('auto',[False,True])
def test_real_study_beam(tmp_path,auto):
    pytest.importorskip('openseespy.opensees')
    from test_r03c_study import synthetic_study
    from footingsec7.r03c_study import run_study,write_outputs
    from openpyxl import load_workbook
    p,s=synthetic_study()
    p['node_coordinates']['2']=dict(x=6,y=0)
    reg=p['foundation_registry']
    reg.append(dict(reg[0],name='Q',nodes=['2']))
    beam=dict(name='V',start='P',end='Q',start_node='1',end_node='2',b=.4,h=.6)
    reg.append(dict(kind='network',name='PQ',network=dict(beams=[beam])))
    rows=p['reaction_table']['rows']
    rows.extend([dict(row,node='2',FZ=row['FZ']*.7) for row in rows])
    s['mesh_sets']['m']=[dict(names=['P','Q'],step=.3)]
    s['beam_nm']={'V':{'auto':dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20)}} if auto else OPT
    if auto:s['beam_nm']['V']['auto'].update(biaxial_divisions=4,search_limit=3,double_layer=True)
    data=run_study(p,s)
    v=data['summary']['beam_nm']['V']
    check=v['candidates'][v['least_area_nm'] if auto else 'A']
    assert check['states']>=2 and not data['design_eligible']
    write_outputs(data,tmp_path/'results')
    wb=load_workbook(tmp_path/'results'/'R03C_resultados.xlsx',read_only=True)
    try:
        assert len(list(wb['Vigas Síntese'].values))==2
        table=list(wb['Vigas N-My'].values)
        assert len(table)==(2 if auto else 3)
        if auto:assert table[1][15]==pytest.approx(check['top']['area_mm2'])
        if auto:
            assert len(list(wb['Vigas Vz-T'].values))==4
            assert len(list(wb['Vigas Vy-Vz-T'].values))>=3
            assert len(list(wb['Vigas N-My-Mz'].values))==2
            assert len(list(wb['Vigas ELS'].values))==9
            assert len(list(wb['Vigas Camadas'].values))>=3
            assert len(list(wb['Vigas Seleção'].values))==1+len(v['search']['attempts'])
            assert v['service']['checks']['top_wk_QP']['trace']['kind']=='ELS_QP'
            assert v['service']['checks']['bottom_sigma_s_C']['trace']['kind']=='ELS_C'
            assert len(list(wb['Vigas reserva ELU'].values))==2
            assert not v['vt']['design_eligible']
        else:assert 'Vigas Vz-T' not in wb.sheetnames
        assert table[1][11]==pytest.approx(check['governing']['actions']['My'])
    finally:
        wb.close()


def automatic(m,**kwargs):
    config=dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20)
    config.update(kwargs)
    return screen_beams({'a':project([(0,m)])},{'V':{'auto':config}},MAT,25,fyk=500)['V']


def test_signed_my_swaps_reinforcement():
    for m,face in [(180,'bottom'),(-180,'top')]:
        v=automatic(m)
        c=v['candidates'][v['least_area_nm']]
        assert c[face]['diameter_mm']==20 and c[face]['count']==3
        assert c['governing']['actions']['My']*m<0
        for key in ('bottom','top'):
            layer=c[key]
            assert layer['pitch_mm']>=100
            assert layer['area_mm2']>=layer['minimum_mm2']
            assert layer['axis_mm']==50+layer['diameter_mm']/2


def test_catalogue_and_geometry_limits():
    assert automatic(10,cover_mm=160)['status']=='no_feasible_layout'
    assert automatic(3000)['status']=='no_passing_layout'
    assert '32' not in automatic(10,diameters=[16,32])['least_area_nm']
    assert '32' in automatic(10,diameters=[32])['least_area_nm']
    for kw in [dict(min_pitch_mm=99),dict(diameters=[40]),dict(aggregate_mm=-1)]:
        with pytest.raises(ValueError):
            automatic(20,**kw)


def coupled(pairs):
    p=project([(0,m) for m,t in pairs])
    for (_,t),row in zip(pairs,p['components'][0]['analysis']['variants']):
        end=row['beams']['V']
        end[3],end[9]=-t,t
    cfg={'V':{'auto':dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20)}}
    v=screen_beams({'a':p},cfg,MAT,25,fyk=500,fck=30)['V']
    return v['candidates'][v['least_area_nm']],v['vt']


def test_reserve_and_directional_shift():
    c,v=coupled([(180,20)])
    r=c['reserve']
    assert c['bottom']['count']==2 and c['bottom']['diameter_mm']==25
    assert 2*(r['max_per_side_mm2']+r['max_per_horizontal_face_mm2'])==pytest.approx(
        v['torsion']['additional_longitudinal_T_mm2'])
    assert r['side_detail_pending']
    assert r['governing']['demand_kNm']==pytest.approx(192)
    assert r['governing']['ratio']>c['moment_ratio']
    rev,_=coupled([(-192,-20)])
    assert rev['top']==c['bottom']


def test_reserve_never_pairs_unrelated_maxima():
    c,_=coupled([(180,0),(20,20)])
    assert c['bottom']['diameter_mm']==20
    assert c['reserve']['governing']['trace']['case']=='0'
    assert c['reserve']['governing']['torsion_per_horizontal_face_mm2']==0
    assert c['reserve']['max_per_side_mm2']>0


def test_shear_increment_capped_by_own_span():
    c,_=coupled([(0,0)])
    s=c['reserve']['largest_shift']
    assert 0<s['shift_kNm']<=s['limit_kNm']==12
    assert s['trace']['x_m']==0
    assert c['reserve']['governing']['demand_kNm']==12


def search_beam(limit, mz=0, **extra):
    p=project([(0,10),(0,45),(0,20)])
    variants=p['components'][0]['analysis']['variants']
    for row,kind in zip(variants,['ELU','ELS_C','ELS_QP']):
        row['kind']=kind
    variants[0]['beams']['V'][5]=mz
    variants[0]['beams']['V'][11]=-mz
    cfg=dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20,search_limit=limit,**extra)
    limits=dict(sigma_c_C=18,sigma_c_QP=13.5,sigma_s_C=250,wk_QP=.4)
    return screen_beams({'a':p},{'V':{'auto':cfg}},MAT,25,fyk=500,fck=30,limits=limits)['V']


def test_service_reselection():
    v=search_beam(10)
    assert v['search']['selected']==v['least_area_nm']=='Sup. 3Ø12 / Inf. 3Ø16'
    assert v['search']['attempts'][0]['failures']==['ELS']
    assert v['service']['status']=='screening_only' and v['cage_vt']['links']
    assert not v['design_eligible']


def test_search_without_solution():
    for v,status in [(search_beam(2),'limit_reached'),(search_beam(10,diameters=[12]),'exhausted')]:
        assert v['search']['selected'] is None and v['search']['status']==status
        assert v['status']=='combined_not_demonstrated'
        assert v['service']['status']=='limit_exceeded'
    with pytest.raises(ValueError):
        search_beam(True)


def test_biaxial_reselection():
    v=search_beam(12,75,biaxial_divisions=2)
    assert any(a['failures']==['N-My-Mz'] for a in v['search']['attempts'])
    assert v['search']['selected']==v['least_area_nm']
    assert v['biaxial']['status']=='sampled_equilibrium'
    assert v['service']['status']=='screening_only'


def test_skip_biaxial_only_for_rejected_alternatives(monkeypatch):
    from footingsec7 import r03c_beam_biaxial as module
    real=module.audit
    calls=[]
    def record(rows,dims,beam,*args):
        calls.append(beam['least_area_nm'])
        return real(rows,dims,beam,*args)
    monkeypatch.setattr(module,'audit',record)
    v=search_beam(10,35,biaxial_divisions=2)
    attempts=v['search']['attempts']
    assert calls==[attempts[0]['label'],v['search']['selected']]
    assert all(t['biaxial_skipped'] and 'ELS' in t['failures'] for t in attempts[1:-1])
    assert not attempts[-1]['biaxial_skipped']
    v=search_beam(2,35,biaxial_divisions=2)
    assert v['search']['selected'] is None and v['biaxial']['checked']>0
