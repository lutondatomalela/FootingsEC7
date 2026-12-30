import pytest
from footingsec7.inputs import (CalculationError, reaction_rows_from_matrix,
                                reaction_rows_from_file, reaction_rows_from_text)

HEAD='Node;Case;FX (N);FY (kN);FZ;MX (N.m);MY (kN.m);MZ'
ROW='101;12;1000;1000;1,5;1000;1000;500Nmm'

@pytest.mark.parametrize('sep',[';', '\t'])
@pytest.mark.parametrize('encoding',['utf-8-sig','utf-16','cp1252'])
def test_delimited_units(tmp_path,sep,encoding):
    f=tmp_path/'reacoes.csv'
    f.write_text(('\n'+HEAD+'\n'+ROW+'\n'+ROW).replace(';',sep),encoding=encoding)
    rows=reaction_rows_from_file(str(f))
    assert len(rows)==2
    for r in rows:
        assert (r.node,r.case)==('101','12')
        assert [r.FX,r.FY,r.FZ,r.MX,r.MY,r.MZ]==pytest.approx([1,1000,1.5,1,1000,.0005])

def test_no_read_ahead_after_bad_cell():
    def records():
        yield HEAD.split(';')
        yield []
        yield ROW.split(';')
        yield ROW.replace('1,5','NaN').split(';')
        raise AssertionError('read beyond invalid row')
    with pytest.raises(CalculationError,match='Linha 4, nó 101'):
        reaction_rows_from_matrix(records())

def test_quoted_decimal():
    assert reaction_rows_from_text(HEAD+'\n'+ROW.replace('1,5','"1,5"'))[0].FZ==1.5

def test_xlsx_numeric_and_invalid(tmp_path):
    import openpyxl
    f=tmp_path/'table.xlsx'
    book=openpyxl.Workbook()
    sheet=book.active
    sheet.append(HEAD.split(';'))
    sheet.append([101,12,1000,1000,1.5,1000,1000,0])
    book.save(f)
    row=reaction_rows_from_file(str(f))[0]
    assert (row.FX,row.FY,row.MX,row.MY)==(1,1000,1,1000)
    sheet.append([101,13,True,1000,1.5,1000,1000,0])
    book.save(f)
    with pytest.raises(CalculationError,match='Linha 3'):
        reaction_rows_from_file(str(f))

@pytest.mark.parametrize('multiple',[False,True])
def test_excel_active_sheet_sparse_and_units(tmp_path,multiple):
    import openpyxl
    book=openpyxl.Workbook()
    if multiple:
        book.active.append(['unrelated'])
        book.create_sheet()
        book.active=1
    sheet=book.active
    sheet.append(HEAD.split(';'))
    sheet.append(['001','A',1000,None,1.5,1000,1000,0])
    sheet.append([])
    sheet.append(['002','B',2000,0,2.5,2000,2000,1])
    path=tmp_path/'reações.xlsx'
    book.save(path)
    rows=reaction_rows_from_file(str(path))
    assert [(r.node,r.case,r.FX,r.FY,r.MX) for r in rows]==[('001','A',1,0,1),('002','B',2,0,2)]

def test_excel_dimensionless_single_pass(tmp_path,monkeypatch):
    import openpyxl
    if openpyxl.__version__!='3.1.5':
        pytest.skip('Adapter only for 3.1.5')
    from openpyxl.worksheet._read_only import ReadOnlyWorksheet
    def forbidden(*args):
        raise AssertionError('Unexpected dimensions scan')
    monkeypatch.setattr(ReadOnlyWorksheet,'_get_size',forbidden)
    book=openpyxl.Workbook(write_only=True)
    sheet=book.create_sheet()
    sheet.append(HEAD.split(';'))
    sheet.append(ROW.split(';'))
    path=tmp_path/'stream.xlsx'
    book.save(path)
    assert reaction_rows_from_file(str(path))[0].FZ==1.5

def test_excel_fallback(tmp_path,monkeypatch):
    import openpyxl
    book=openpyxl.Workbook()
    book.active.append(HEAD.split(';'))
    book.active.append(ROW.split(';'))
    path=tmp_path/'fallback.xlsx'
    book.save(path)
    monkeypatch.setattr(openpyxl,'__version__','other')
    assert reaction_rows_from_file(str(path))[0].MX==1
