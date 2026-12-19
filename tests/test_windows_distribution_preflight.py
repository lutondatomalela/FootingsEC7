from pathlib import Path
import re
from footingsec7.data import VERSION
ROOT=Path(__file__).resolve().parents[1]

def test_readiness_only_after_requested_motor():
    s=(ROOT/'install_public.ps1').read_text()
    assert s.index('Remove-Item -LiteralPath $marker') < s.index('Run-Base @(')
    assert s.index(f"'FootingsEC7 {VERSION} base runtime ready'") > s.index('import openseespy.opensees')
    assert 'dev.2 base runtime ready' not in s

def test_batch_gate_and_exit_code():
    s=(ROOT/'Iniciar_FootingsEC7_Windows.bat').read_text()
    assert s.index('footings-ready.txt')<s.index('FootingsEC7.py')
    assert 'set "RESULT=%ERRORLEVEL%"' in s and 'exit /b %RESULT%' in s
    assert (ROOT/'Diagnosticar_OpenSeesPy_Windows.bat').is_file()
    assert 'findstr /x /l' in s and f'FootingsEC7 {VERSION} base runtime ready' in s
    assert f'File.ReadAllText(ready).Trim() != "FootingsEC7 {VERSION} base runtime ready"' in (ROOT/'Launcher.cs').read_text(encoding='utf-8')

def test_pinned_motor_lock():
    s=(ROOT/'opensees-windows-lock.txt').read_text()
    assert re.findall(r'^(opensees\w+)==3\.8\.0\.0 --hash=sha256:([a-f0-9]{64})$',s,re.M)==[
        ('openseespy','ce6a43503b737025f763a87bebacb1cc2fbd82a156982647e9e014a11b85fdbd'),
        ('openseespywin','ee0f48317582641cf06347fe0babd34a230823b56397603c9b5b2d3b96089b73')]


def test_launcher_accepts_study_options_without_fixed_argument_count():
    launcher=(ROOT/'Launcher.cs').read_text(encoding='utf-8')
    assert 'args.Length > 0 && args[0] == "--r03c-study"' in launcher
    assert 'smoke ? "python.exe" : "pythonw.exe"' in launcher
    assert 'return child.ExitCode' in launcher


def test_package_rejects_mixed_versions():
    import pytest
    from validacao.package_r03c_preview import build_version
    from footingsec7.r03c_study import SCOPE
    paths=('footingsec7/data.py','Launcher.cs','install_public.ps1',
           'Iniciar_FootingsEC7_Windows.bat','MANUAL_R03C.md','README_R03C.txt')
    files={p:(ROOT/p).read_bytes() for p in paths}
    files['FootingsEC7.exe']=b'MZ'+f'FootingsEC7 {VERSION} base runtime ready'.encode('utf-16le')
    assert build_version(files)==VERSION
    assert f'v{VERSION} ' in SCOPE
    for p in paths:
        changed={**files,p:files[p].replace(VERSION.encode(),b'0.0.0')}
        with pytest.raises(ValueError):
            build_version(changed)
