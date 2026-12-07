"""Smoke test of the actual bundled runtime; not an EC2/EC7 qualification."""
from pathlib import Path
import json
import math
import platform
import tempfile
import traceback


def run_runtime_smoke(output):
    record={'status':'FAIL','platform':platform.platform()}
    try:
        from .data import VERSION,tk
        from .opensees_runtime import load_opensees
        import shapely
        import openpyxl
        from reportlab.pdfgen import canvas
        record['version']=VERSION
        ops=load_opensees();record['opensees']=ops.version()
        ops.wipe()
        try:
            ops.model('basic','-ndm',2,'-ndf',3)
            ops.node(1,0.,0.);ops.node(2,4.,0.);ops.fix(1,1,1,1)
            ops.geomTransf('Linear',1)
            ops.element('elasticBeamColumn',1,1,2,.12,30e6,.01,1)
            ops.timeSeries('Linear',1);ops.pattern('Plain',1,1);ops.load(2,0.,-20.,0.)
            ops.constraints('Plain');ops.numberer('Plain');ops.system('BandGeneral')
            ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
            if ops.analyze(1)!=0:raise RuntimeError('OpenSees: falta de convergência')
            actual=ops.nodeDisp(2,2);expected=-20*4**3/(3*30e6*.01)
            if not math.isclose(actual,expected,rel_tol=1e-6):raise RuntimeError('OpenSees: benchmark incompatível')
            record['beam_displacement_m']=actual
        finally:ops.wipe()
        root=tk.Tk();root.withdraw()
        try:
            path=Path(__file__).parent
            icon=tk.PhotoImage(file=str(path/'FootingsEC7_icon.png'));root.iconphoto(True,icon)
            if platform.system()=='Windows':root.iconbitmap(str(path/'FootingsEC7.ico'))
            root.update_idletasks();record['tk_icon']='OK'
        finally:root.destroy()
        from shapely.geometry import box
        assert math.isclose(box(0,0,2,2).union(box(1,1,3,3)).area,7)
        with tempfile.TemporaryDirectory() as tmp:
            x=Path(tmp)/'smoke.xlsx';wb=openpyxl.Workbook();wb.active['A1']=42;wb.save(x)
            check=openpyxl.load_workbook(x,read_only=True)
            try:assert check.active['A1'].value==42
            finally:check.close()
            p=Path(tmp)/'smoke.pdf';pdf=canvas.Canvas(str(p));pdf.drawString(10,10,'FootingsEC7');pdf.save()
            assert p.read_bytes().startswith(b'%PDF')
        record['exports']='OK';record['status']='PASS'
    except Exception:
        record['error']=traceback.format_exc()
    Path(output).write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
    return 0 if record['status']=='PASS' else 1
