from copy import deepcopy
import pytest
from footingsec7.local_trace_comparison import compare_components,compare_series,COMPONENTS


def run(n, values=None):
    v = [1.,2.,3.,4.,5.,6.] if values is None else values
    t=dict(status='TRAÇO CONSISTENTE — POR VERIFICAR',width_complete=True,
           components=list(COMPONENTS),side=-1,width_requested_m=.26,width_intersected_m=.26,
           interface_length_m=2.,max_local_edge_m=.26/n,local_6d=v,dual_local_6d=v,full_6d=v)
    cut=dict(status='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR',local_trace=t,member='P',id='C',
             physical_element='P',origin_global=[0.,0.],normal_global=[0.,1.],length_m=2.)
    mesh=dict(contact_policy='Contact3D',physical_plates={'P':dict(elements=n*10,area_m2=4.,fingerprint=str(n))})
    return dict(version='x',scenario='A',input_sha256='example',trace_divisions=n,status='NÃO OK',mesh=mesh,
                cases=[dict(case='302',kind='ELS_QP',contact='Contact3D',cuts=[cut])])


def test_two_transitions_and_no_recommendation():
    d=compare_series([run(16),run(8),run(12)])
    assert d['two_transitions_stable'] is True
    assert d['mesh_recommended'] is False
    assert all(r['status']=='NÃO OK' for r in d['runs'])


def test_signed_comparison_absolute_floor():
    a=compare_components([.004,1.,1.,0.,0.,0.],[-.004,-1.,1.06,0.,0.,0.])
    assert [x['accepted'] for x in a]==[True,False,False,True,True,True]
    assert a[0]['limit']==.01


def test_only_one_stable_transition_is_insufficient():
    d=compare_series([run(8,[1.,2.,3.,4.,5.,6.]),run(12,[2.,2.,3.,4.,5.,6.]),run(16,[2.,2.,3.,4.,5.,6.])])
    assert not d['two_transitions_stable']
    assert d['transitions'][1]['local_accepted']


@pytest.mark.parametrize('change',['case','contact','geometry','fingerprint','width','edge','nan','depth','dual'])
def test_fail_closed(change):
    a,b,c=run(8),run(12),run(16);cut=c['cases'][0]['cuts'][0];t=cut['local_trace']
    if change=='case':c['cases'][0]['case']='303'
    elif change=='contact':c['cases'][0]['contact']='other'
    elif change=='geometry':cut['origin_global']=[0.,1.]
    elif change=='fingerprint':c['mesh']['physical_plates']['P']['fingerprint']='12'
    elif change=='width':t['width_complete']=False
    elif change=='edge':t['max_local_edge_m']=.26/8
    elif change=='nan':t['local_6d']=[1.,2.,3.,4.,5.,float('nan')]
    elif change=='depth':c['refinement_depth_m']=.13
    else:t['dual_local_6d']=[2.,2.,3.,4.,5.,6.]
    if change=='dual':assert not compare_series([a,b,c])['two_transitions_stable']
    else:
        with pytest.raises(ValueError):compare_series([a,b,c])
