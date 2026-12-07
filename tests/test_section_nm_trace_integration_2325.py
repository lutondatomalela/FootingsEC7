import pytest
from types import SimpleNamespace
from footingsec7.section_nm import attach_nm
from footingsec7.data import Materials


def test_attached_nm_never_credits_union_or_missing_bars():
    trace=dict(status='TRAÇO CONSISTENTE — POR VERIFICAR',width_complete=True,width_intersected_m=.5,N_tension_kN=10.,M_bottom_kNm=20.,local_6d=[-10,0,20,0,20,0])
    row=dict(member='P',physical_element='P',normal_global=[1,0],local_trace=trace)
    other={**row,'physical_element':'U'}
    case=SimpleNamespace(kind='ELU',status='VERIFICAR',horizontal_audit={'complementary_partitions':[row,other]})
    r=SimpleNamespace(cases=[case],design_screen=[dict(element='P',section='x — ambas',As_provided=1000,d_mm=420,complete=False)])
    attach_nm(r,{'members':[dict(name='P',h=.5)]},Materials(fck=30))
    assert row['local_nm']['status'].startswith('COMPARAÇÃO')
    assert not row['local_nm']['candidate_complete']
    assert other['local_nm']['status']=='POR VERIFICAR' and 'Placa unida' in other['local_nm']['reason']
