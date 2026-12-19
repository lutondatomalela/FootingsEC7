import json,os
from footingsec7.data import VERSION
from zipfile import ZipFile
from pathlib import Path
import pytest
from validacao.package_r03c_preview import ROOT_FILES,AUDIT,EXAMPLES,package,verify


def test_allowlist_and_integrity(tmp_path):
    p=tmp_path/'source';p.mkdir()
    for n in ROOT_FILES+AUDIT+EXAMPLES:
        f=p/n;f.parent.mkdir(exist_ok=True,parents=True);f.write_bytes(b'MZ synthetic' if n.endswith('.exe') else b'placeholder')
    (p/'synthetic-project.json').write_text(json.dumps(dict(project_name='Synthetic R03C',foundation_registry=[{}])),encoding='utf-8')
    m=p/'footingsec7';m.mkdir()
    for n in ('r03c_study','r03c_gui','r03c_memo','r03c_results_gui','r03c_project','r03c_contact'):(m/(n+'.py')).write_text('# test',encoding='utf-8')
    root=Path(__file__).resolve().parents[1]
    for path in ('footingsec7/data.py','Launcher.cs','install_public.ps1',
                 'Iniciar_FootingsEC7_Windows.bat','MANUAL_R03C.md','README_R03C.txt'):
        (p/path).write_bytes((root/path).read_bytes())
    launcher=p/'FootingsEC7.exe'
    launcher.write_bytes(b'MZ'+('FootingsEC7 0.0.0 base runtime ready').encode('utf-16le'))
    with pytest.raises(ValueError,match='FootingsEC7.exe'):
        package(p,tmp_path/'stale.zip','a'*40)
    assert not (tmp_path/'stale.zip').exists()
    if os.environ.get('FOOTINGSEC7_TEST_EXE')=='1':
        launcher.write_bytes((root/'FootingsEC7.exe').read_bytes())
    else:
        launcher.write_bytes(b'MZ'+f'FootingsEC7 {VERSION} base runtime ready'.encode('utf-16le'))
    (m/'private.json').write_text('{}',encoding='utf-8');(p/'private.npz').write_bytes(b'private')
    z=tmp_path/'out.zip';r=package(p,z,'a'*40)
    assert r['files']>10 and verify(z)
    with ZipFile(z) as f:
        assert 'footingsec7/private.json' not in f.namelist() and 'private.npz' not in f.namelist()
        assert 'examples/synthetic-project.json' in f.namelist()
        meta=json.loads(f.read('BUILD.json'))
        assert meta['design_eligible'] is False and meta['program_version']==VERSION
        assert meta['channel']=='R03C_V'+VERSION.upper().replace('.','_').replace('-','_')
    with pytest.raises(FileExistsError):package(p,z,'a'*40)


def test_study_from_extracted_package(tmp_path):
    """Test packaged Python sources, with no development tree on PYTHONPATH."""
    import shutil
    import subprocess
    import sys
    from openpyxl import load_workbook
    from test_r03c_study import synthetic_study

    pytest.importorskip('openseespy.opensees')
    root=Path(__file__).resolve().parents[1]
    stage=tmp_path/'stage'
    shutil.copytree(root/'footingsec7', stage/'footingsec7',
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    for name in ROOT_FILES+AUDIT:
        target=stage/name
        target.parent.mkdir(exist_ok=True,parents=True)
        if name=='FootingsEC7.exe' and os.environ.get('FOOTINGSEC7_TEST_EXE')!='1':
            # Format fixture only. Linux executes the Python entry point.
            target.write_bytes(b'MZ'+f'FootingsEC7 {VERSION} base runtime ready'.encode('utf-16le'))
        else:
            shutil.copyfile(root/name,target)
    for name,obj in zip(EXAMPLES,synthetic_study()):
        (stage/name).write_text(json.dumps(obj),encoding='utf-8')
    archive=tmp_path/'study.zip'
    package(stage,archive,'b'*40)
    shutil.rmtree(stage)
    extracted=tmp_path/'Instalação de teste'
    with ZipFile(archive) as z:
        assert {n for n in z.namelist() if n.endswith('.json')}=={
            'BUILD.json', *('examples/'+n for n in EXAMPLES)}
        z.extractall(extracted)
    env=os.environ.copy()
    env.pop('PYTHONPATH',None)
    output=tmp_path/'Resultados ç'
    cmd=[sys.executable,'-B',str(extracted/'FootingsEC7.py'),'--r03c-study',
         *(str(extracted/'examples'/n) for n in EXAMPLES),str(output)]
    run=subprocess.run(cmd,cwd=tmp_path,env=env,capture_output=True,timeout=90)
    assert run.returncode==0,(run.stdout,run.stderr)
    data=json.loads((output/'R03C_resultados.json').read_text(encoding='utf-8'))
    assert data['program_version']==VERSION and data['design_eligible'] is False
    assert (output/'R03C_memoria_estudo.pdf').read_bytes().startswith(b'%PDF')
    assert VERSION in (output/'R03C_sintese.html').read_text(encoding='utf-8')
    wb=load_workbook(output/'R03C_resultados.xlsx',read_only=True)
    try:
        assert len(list(wb['Verificações'].values))==21
    finally:
        wb.close()
