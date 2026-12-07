"""External engine path and version guards; real native validation is in CI."""
import pytest
from footingsec7 import opensees_runtime as runtime

def test_external_engine_fixed_directory(tmp_path, monkeypatch):
    monkeypatch.setenv('LOCALAPPDATA', str(tmp_path))
    assert runtime.external_engine_dir() == tmp_path/'FootingsEC7'/'engine'/'3.8.0.0'

def test_external_engine_requires_absolute_localappdata(monkeypatch):
    monkeypatch.setenv('LOCALAPPDATA','relative')
    with pytest.raises(RuntimeError, match='LOCALAPPDATA'):
        runtime.external_engine_dir()

def test_external_engine_missing_distribution(tmp_path):
    with pytest.raises(RuntimeError, match='openseespy'):
        runtime._validate_external_engine(tmp_path)

def test_external_engine_requires_native_extension(tmp_path):
    for name in ('openseespy','openseespywin'):
        pkg=tmp_path/name
        pkg.mkdir()
        (pkg/'__init__.py').write_text('',encoding='utf-8')
        meta=tmp_path/(name+'-3.8.0.0.dist-info')
        meta.mkdir()
        (meta/'METADATA').write_text('Name: '+name+'\nVersion: 3.8.0.0\n',encoding='utf-8')
    with pytest.raises(RuntimeError, match='Extensão nativa'):
        runtime._validate_external_engine(tmp_path)
    (tmp_path/'openseespywin'/'opensees.pyd').touch()
    assert runtime._validate_external_engine(tmp_path) == tmp_path.resolve()

def test_source_runtime_does_not_change_path(monkeypatch):
    monkeypatch.setattr(runtime.sys, 'frozen',False,raising=False)
    assert runtime.prepare_external_engine() is None
