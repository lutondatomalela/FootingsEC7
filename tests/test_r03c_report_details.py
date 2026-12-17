import pytest
from footingsec7.r03c_report_details import face_checks,cage_rows


def test_face_governing_concomitant_and_layer_area():
    q=lambda value,N,case:dict(value=value,N=N,M=10,variant=case,cut=5)
    f=lambda value,N,case:dict(detail=dict(faces={'X inf':dict(checks={'NM':q(value,N,case)})}))
    r=dict(selected='c',cage={'X inf':[dict(phi_mm=16,spacing_mm=100,depth_mm=58)]},governing_by_mesh={'a':f(.8,100,0),'b':f(.9,200,1)})
    d=dict(regions={'P':r},variant_catalogue=[('a','ELU','x',1),('b','ELU','x',1)],parameters=dict(sigma_c_C=18,sigma_c_QP=13.5,sigma_s_C=400,wk_QP=.4))
    a=face_checks(d,'P');assert len(a)==1 and a[0]['mesh']=='b' and a[0]['N']==200 and a[0]['case']=='b'
    assert cage_rows(r)[0][-1]==pytest.approx(2010.619298)
    r['selected']=None;assert face_checks(d,'P')==[]
