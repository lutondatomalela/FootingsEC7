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
