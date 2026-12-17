"""Synthetic runtime audit, not a certificate of structural or Windows qualification.
Run in a fresh extracted distribution. Linux preview cannot issue Windows PASS.
"""
import argparse
import importlib.metadata as md
import json
from pathlib import Path
import platform
import struct
import sys
import tempfile
import traceback
from threading import Event


def parallel_probe(root):
    from footingsec7.foundation_network import NetworkPad, NetworkBeam, NetworkLoad
    from footingsec7.network_opensees3d import solve_network_opensees
    from footingsec7.calculation_progress import calculation_progress, CalculationCancelled
    pads=[NetworkPad('A',0,0,2,2,16000,h=.65),NetworkPad('B',5,0,2,2,16000,h=.65)]
    beams=[NetworkBeam('A','B',.4,.75)]
    loads=[NetworkLoad(p.name,c,k,n,My_kNm=m) for p in pads for c,k,n,m in
           [('101','ELU',300.,12.),('302','ELS_QP',200.,15.),('303','ELS_QP',210.,0.)]]
    kw=dict(nx=4,ny=4,self_weight_factor=0.,recover_plate_sections=True)
    def require(condition, message):
        if not condition: raise RuntimeError(message)
    a=solve_network_opensees('probe',pads,beams,loads,**kw)
    cache=root/'cache normal'
    b=solve_network_opensees('probe',pads,beams,loads,**kw,case_workers=2,response_checkpoint_dir=cache)
    require(len(a.cases)==3 and all(c.status=='VERIFICAR' for c in a.cases),'Serial analysis failed')
    require(a.cases==b.cases and a.status==b.status,'Serial/parallel mismatch')
    c=solve_network_opensees('probe',pads,beams,loads,**kw,case_workers=2,response_checkpoint_dir=cache)
    require(c.cases==b.cases and c.mesh_audit['response_checkpoint']['reused']==3,'Cache reuse failed')
    stop=Event(); cancelled=root/'cache cancelada'
    def monitor(stage,*args):
        if stage=='Análise MEF paralela':stop.set()
    try:
        with calculation_progress(monitor,stop):
            solve_network_opensees('probe',pads,beams,loads,**kw,case_workers=2,response_checkpoint_dir=cancelled)
    except CalculationCancelled:pass
    else:raise RuntimeError('Cancellation not observed')
    require(not list(cancelled.glob('*.json.gz')),'Unexpected partial response after cancellation')
    retry=solve_network_opensees('probe',pads,beams,loads,**kw,case_workers=2,response_checkpoint_dir=cancelled)
    require(retry.cases==a.cases,'Retry mismatch')
    return {'serial_parallel':'PASS','variants':3,'cache_reuse':3,'cancel_retry':'PASS'}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--linux-preview',action='store_true');p.add_argument('--no-engine',action='store_true');a=p.parse_args()
    if a.output.exists():p.error('Choose a new output file; preserve previous evidence.')
    record=dict(status='FAIL',windows_qualified=False,platform=platform.platform(),python=sys.version,architecture=struct.calcsize('P')*8,executable=sys.executable)
    try:
        native=sys.platform=='win32' and sys.version_info[:2]==(3,12) and struct.calcsize('P')==8 and platform.machine().upper() in ('AMD64','X86_64')
        preview=a.linux_preview and sys.platform.startswith('linux')
        if not (native or preview):raise RuntimeError('Requires native Windows x64 Python 3.12; Linux preview is explicit.')
        from footingsec7.runtime_smoke import run_runtime_smoke
        record['packages']={name:md.version(name) for name in ('numpy','scipy','shapely','openpyxl','reportlab','Pillow')}
        with tempfile.TemporaryDirectory(prefix='FootingsEC7 validação ') as tmp:
            root=Path(tmp);out=root/'runtime.json'
            code=run_runtime_smoke(out,require_engine=not a.no_engine)
            record['runtime']=json.loads(out.read_text(encoding='utf-8'))
            if code:raise RuntimeError('Runtime smoke failed')
            if not a.no_engine:
                record['parallel']=parallel_probe(root)
                if native:
                    for name in ('openseespy','openseespywin'):
                        if md.version(name)!='3.8.0.0':raise RuntimeError('Unexpected engine version: '+name)
            record['status']='PASS_LINUX_PREVIEW' if preview else 'PASS_WINDOWS_SMOKE_ONLY'
    except Exception:
        record['error']=traceback.format_exc()
    a.output.write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
    print(record['status']);return 0 if record['status'].startswith('PASS_') else 1

if __name__=='__main__':
    from multiprocessing import freeze_support
    freeze_support();raise SystemExit(main())
