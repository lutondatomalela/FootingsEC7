"""Testes de mensagens de diagnóstico, sem falsificar execução de OpenSeesPy."""
import importlib
import pytest
from footingsec7 import opensees_runtime as runtime
from footingsec7.foundation_network import NetworkError,NetworkPad,NetworkBeam,NetworkLoad
from footingsec7.network_opensees3d import solve_network_opensees


def test_real_opensees_import_works_here():
    pytest.importorskip('openseespy.opensees')
    ops=runtime.load_opensees()
    assert callable(ops.model)


def test_missing_dll_produces_repair_instructions(monkeypatch):
    def bad_import(name):
        assert name=='openseespy.opensees'
        raise RuntimeError('Failed to import openseespy on Windows: DLL load failed while importing opensees')
    monkeypatch.setattr(runtime.importlib,'import_module',bad_import)
    monkeypatch.setattr(runtime.sys,'platform','win32')
    with pytest.raises(RuntimeError,match='Instalar_OpenSeesPy_Windows.bat') as caught:
        runtime.load_opensees()
    assert 'O cálculo 3D NÃO foi executado' in str(caught.value)
    assert 'DLL load failed' in str(caught.value)
    assert 'Python em utilização:' in str(caught.value)


def test_network_never_reports_solved_if_import_fails(monkeypatch):
    def broken(): raise RuntimeError('Windows: DLL load failed; Python incompatível')
    monkeypatch.setattr('footingsec7.network_opensees3d.load_opensees',broken)
    pads=[NetworkPad('A',0,0,2,2,15000),NetworkPad('B',5,0,2,2,15000)]
    beams=[NetworkBeam('A','B',.35,.50)]
    loads=[NetworkLoad('A','101','ELU',100),NetworkLoad('B','101','ELU',200)]
    with pytest.raises(NetworkError, match='DLL load failed'):
        solve_network_opensees('bad',pads,beams,loads,nx=4,ny=4)
