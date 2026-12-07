"""Diagnóstico autónomo das dependências nativas e benchmark real OpenSees.

Usar o MESMO Python com que se abre FootingsEC7. Saída não aprova GEO/EC2.
"""
from __future__ import annotations
import importlib.metadata as md
import platform
import struct
import subprocess
import sys

# Isolado num subprocesso: falha de DLL, ou falha grave nativa, não destrói GUI.
BENCHMARK = r"""
import math
import openseespy.opensees as ops
ops.wipe()
try:
    E=30.e6; I=0.01; L=4.; P=20.; A=0.12
    ops.model('basic','-ndm',2,'-ndf',3)
    ops.node(1,0.,0.); ops.node(2,L,0.)
    ops.fix(1,1,1,1); ops.geomTransf('Linear',1)
    ops.element('elasticBeamColumn',1,1,2,A,E,I,1)
    ops.timeSeries('Linear',1); ops.pattern('Plain',1,1)
    ops.load(2,0.,-P,0.)
    ops.constraints('Plain');ops.numberer('Plain');ops.system('BandGeneral')
    ops.test('NormUnbalance',1.e-12,25);ops.algorithm('Linear')
    ops.integrator('LoadControl',1.0);ops.analysis('Static')
    if ops.analyze(1)!=0:raise RuntimeError('A viga nao convergiu')
    got=ops.nodeDisp(2)[1]
    expected=-P*L**3/(3*E*I)
    if not math.isclose(got,expected,rel_tol=1.e-5,abs_tol=1.e-10):
       raise RuntimeError(f'Falha benchmark: {got} != {expected}')
    print(f'OPENSees_OK versao={ops.version()} uy={got:.10g} ref={expected:.10g}')
finally:ops.wipe()
"""


def diagnose() -> int:
    print('FootingsEC7 — Diagnóstico OpenSeesPy real')
    print('Python:', sys.version.replace('\n',' '))
    print('Executável:',sys.executable)
    print('Sistema:',platform.platform())
    print('Arquitectura:',struct.calcsize('P')*8,'bits')
    for pkg in ('openseespy','openseespywin','openseespylinux'):
        try: version=md.version(pkg)
        except md.PackageNotFoundError: version='não instalado'
        print(pkg+':',version)
    if sys.platform=='win32' and (sys.version_info[:2]!=(3,12) or struct.calcsize('P')*8!=64):
        print('AVISO: utilizar Python 3.12 x64 para esta distribuição Windows.')
    print('A executar ensaio nativo num subprocesso...')
    try:
        result=subprocess.run([sys.executable,'-c',BENCHMARK],
             capture_output=True,text=True,timeout=35)
    except (OSError, subprocess.TimeoutExpired) as exc:
        print('FALHA ao lançar ensaio:',exc)
        return 2
    print('stdout:',result.stdout.strip() or '(vazio)')
    if result.returncode==0 and 'OPENSees_OK' in result.stdout:
        print('RESULTADO: MOTOR DISPONÍVEL; benchmark de viga aprovado.')
        return 0
    print('stderr:',result.stderr.strip()[-3500:] or '(vazio)')
    print('RESULTADO: INDISPONÍVEL — não executar redes 3D.')
    if sys.platform=='win32':
        print('Reparação: Instalar_OpenSeesPy_Windows.bat (Python 3.12 x64).')
        print('Se persistir: instalar/actualizar MS Visual C++ Redistributable x64.')
    return 2

if __name__=='__main__':
    raise SystemExit(diagnose())
