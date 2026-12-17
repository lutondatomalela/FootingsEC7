import json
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
    (m/'private.json').write_text('{}',encoding='utf-8');(p/'private.npz').write_bytes(b'private')
    z=tmp_path/'out.zip';r=package(p,z,'a'*40)
    assert r['files']>10 and verify(z)
    with ZipFile(z) as f:
        assert 'footingsec7/private.json' not in f.namelist() and 'private.npz' not in f.namelist()
        assert 'examples/synthetic-project.json' in f.namelist()
        assert json.loads(f.read('BUILD.json'))['design_eligible'] is False
    with pytest.raises(FileExistsError):package(p,z,'a'*40)
