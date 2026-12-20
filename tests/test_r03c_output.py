from types import SimpleNamespace
import numpy as np
import pytest
from footingsec7.r03c_output import beam_stations,summarize_analysis


def test_beam_internal_station_and_signed_extrema():
    # q=6 kN/m, span 4 m: Vz=-12+6x; My=-12x+3x^2.
    e=[0,0,12,0,0,0,0,0,12,0,0,0]
    r=beam_stations(e,4,.4,.6,25,1);assert [x for x,v in r]==pytest.approx([0,2,4]);assert r[1][1][4]==pytest.approx(-12)
    e[-1]=1
    with pytest.raises(ValueError,match='equilibrium'):beam_stations(e,4,.4,.6,25,1)


def test_explicit_report_limits_and_provenance():
    plan=SimpleNamespace(pads={'A':{}},beams=[])
    rows=[dict(case=str(i),kind=k,tag='t',factor=1,pads={'A':dict(qmax_kPa=q,settle_mm=s)},beams={},applied_wrench=[10,0,-100,0,0,0]) for i,(k,q,s) in enumerate([('ELU',500,5),('ELS_C',350,5),('ELS_QP',200,15)])]
    p=dict(components=[dict(names=['A'],analysis=dict(variants=rows,beam_geometry=[]))])
    a=summarize_analysis(plan,{'m':p},pressure_CAR_kPa=400,pressure_ELU_kPa=600,settlement_QP_mm=25,soil_mu=.5,concrete_weight=25)
    assert a['pads']['A']['pressure_ELU_kPa']['utilization']==pytest.approx(5/6);assert a['pads']['A']['settlement_QP_mm']['case']=='2';assert a['sliding']['A']['friction_ratio']['value']==pytest.approx(.2)
    assert not a['design_eligible'] and not a['da1_qualified']


def test_beam_extrema_keep_same_section_and_variant():
    from footingsec7.r03c_output import COMPONENTS
    beam=dict(name='V',clear_length=4,b=.4,h=.6)
    plan=SimpleNamespace(pads={'A':{}},beams=[beam])
    rows=[]
    for i,kind in enumerate(('ELU','ELU','ELS_C','ELS_QP')):
        n=100 if i==1 else 10
        m=20 if i==1 else 0
        end=[-n,-2,12,-3,-m,-4,n,2,12,3,m,-4]
        rows.append(dict(case=str(i),kind=kind,tag='g',factor=1,beams={'V':end},
                         pads={'A':dict(qmax_kPa=100,settle_mm=1)},applied_wrench=[0,0,-100,0,0,0]))
    project=dict(components=[dict(names=['A'],analysis=dict(variants=rows,beam_geometry=[beam]))])
    summary=summarize_analysis(plan,{'grid':project},pressure_CAR_kPa=400,
        pressure_ELU_kPa=600,settlement_QP_mm=25,soil_mu=.5,concrete_weight=25)
    group=summary['beams']['V']['ELU']
    assert group['N_max']['case']=='1'
    r=group['My_min']
    assert r['case']=='0' and r['x_m']==pytest.approx(2)
    assert [r['actions'][c] for c in COMPONENTS]==pytest.approx([10,2,0,3,-12,0])
    for key,v in group.items():
        assert v['actions'][key.split('_')[0]]==v['value']
    from footingsec7.r03c_study import tables
    zero=dict(excavation_m3=0,blinding_m3=0,concrete_m3=0,formwork_m2=0)
    data=dict(summary=summary,regions={},local={},scope='test',pending=[],
              quantities=dict(pad=zero,beam=zero,total=zero))
    def exported():
        return next(v for v in tables(data)['Vigas'] if v[1:3]==['ELU','My_min'])
    assert exported()[8:]==pytest.approx([10,2,0,3,-12,0,1])
    del r['actions'],r['weight_factor']
    assert exported()[8:]==[None]*7
