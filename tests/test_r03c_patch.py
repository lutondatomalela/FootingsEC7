import json
from copy import deepcopy
import pytest
from openpyxl import load_workbook
from footingsec7 import r03c_study as study
from footingsec7.r03c_results_gui import load_result
from test_r03c_study import synthetic_study

@pytest.fixture(scope="module")
def result():
    pytest.importorskip("openseespy.opensees")
    return study.run_study(*synthetic_study())

def test_failed_pdf_allows_retry(result,tmp_path,monkeypatch):
    def fail(*args):
        raise OSError("PDF unavailable")
    path=tmp_path/"result"
    with monkeypatch.context() as mp:
        mp.setattr(study,"write_memo",fail)
        with pytest.raises(OSError):
            study.write_outputs(result,path)
    assert not path.exists()
    study.write_outputs(result,path)
    assert len(list(path.iterdir()))==4

@pytest.mark.parametrize("damage", ["missing","extra","index","nonfinite"])
def test_invalid_map_rejected_before_display(result,tmp_path,damage):
    d=deepcopy(result)
    part=d['visuals']['parts'][0]
    values=part['fields']['pressure_CAR_kPa']
    if damage=="missing":values.pop()
    if damage=="extra":values.append(0.)
    if damage=="index":part['faces'][0][0]=-1
    if damage=="nonfinite":values[0]=float("nan")
    path=tmp_path/"bad.json"
    path.write_text(json.dumps(study._json_value(d)),encoding="utf-8")
    with pytest.raises(ValueError):
        load_result(path)

def test_governing_trace_and_filters(result,tmp_path):
    study.write_outputs(result,tmp_path/'out')
    wb=load_workbook(tmp_path/'out/R03C_resultados.xlsx')
    try:
        ws=wb['Condicionantes']
        assert ws.auto_filter.ref=='A1:I4'
        for row,key in zip(list(ws.values)[1:],('pressure_CAR_kPa','pressure_ELU_kPa','settlement_QP_mm')):
            ref=result['summary']['pads'][row[0]][key]
            assert row[3:6]==pytest.approx([ref[k] for k in ('value','limit','utilization')])
            assert row[6:]==tuple(ref[k] for k in ('case','variant','mesh'))
    finally:
        wb.close()
    assert 'Condicionantes' in (tmp_path/'out/R03C_sintese.html').read_text(encoding='utf-8')
