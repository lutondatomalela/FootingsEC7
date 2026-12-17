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
    assert f'File.ReadAllText(ready).Trim() != "FootingsEC7 {VERSION} base runtime ready"' in (ROOT/'Launcher.cs').read_text()

def test_pinned_motor_lock():
    s=(ROOT/'opensees-windows-lock.txt').read_text()
    assert re.findall(r'^(opensees\w+)==3\.8\.0\.0 --hash=sha256:([a-f0-9]{64})$',s,re.M)==[
        ('openseespy','ce6a43503b737025f763a87bebacb1cc2fbd82a156982647e9e014a11b85fdbd'),
        ('openseespywin','ee0f48317582641cf06347fe0babd34a230823b56397603c9b5b2d3b96089b73')]
