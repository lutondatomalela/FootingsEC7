"""Escrita sequencial de folhas volumosas, mantendo o template e as restantes folhas.

As folhas de detalhe são estritamente dados (sem fórmulas), usando tipos OOXML
inlineStr/n/b e os estilos definidos pelo próprio workbook openpyxl.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED
from xml.sax.saxutils import escape
from shutil import copyfileobj
import re
import os
from datetime import datetime
from openpyxl.compat.strings import safe_string
from openpyxl.utils import get_column_letter
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE


def _cell(ref,value,text_style,num_style):
    if value is None:return ''
    if isinstance(value,bool):return f'<c r="{ref}" s="{text_style}" t="b"><v>{int(value)}</v></c>'
    if isinstance(value,(int,float)):
        return f'<c r="{ref}" s="{num_style if isinstance(value,float) else text_style}" t="n"><v>{safe_string(value)}</v></c>'
    if isinstance(value,datetime):value=value.isoformat()
    v=str(value)
    if len(v)>32767:raise ValueError(f'Célula {ref} excede o limite XLSX de 32767 caracteres; não foram truncados dados.')
    if ILLEGAL_CHARACTERS_RE.search(v):raise ValueError(f'Carácter XML inválido na célula {ref}.')
    return f'<c r="{ref}" s="{text_style}" t="inlineStr"><is><t xml:space="preserve">{escape(v)}</t></is></c>'


def save_streamed_workbook(wb,path,specs):
    """Grava atomicamente; não materializa células de detalhe em RAM."""
    path=Path(path).resolve()
    with TemporaryDirectory(prefix='footings_xlsx_',dir=path.parent) as tmp:
        template=Path(tmp)/'template.xlsx'; final=Path(tmp)/'complete.xlsx'
        wb.save(template)
        sheets={f'xl/worksheets/sheet{wb.worksheets.index(ws)+1}.xml':(ws,rows,ncols,ts,ns)
                for ws,rows,ncols,ts,ns in specs}
        with ZipFile(template) as src, ZipFile(final,'w',compression=ZIP_DEFLATED,compresslevel=3,allowZip64=True) as dst:
            for info in src.infolist():
                if info.filename not in sheets:
                    with src.open(info) as r,dst.open(info.filename,'w',force_zip64=True) as w:copyfileobj(r,w)
                    continue
                ws,rows,ncols,ts,ns=sheets[info.filename]
                xml=src.read(info).decode('utf-8')
                head,tail=xml.split('</sheetData>',1)
                head=head.split('<row r="4"',1)[0]
                letters=[get_column_letter(i) for i in range(1,ncols+1)]
                spool=Path(tmp)/'rows.xml';last=3
                with spool.open('wb',buffering=1024*1024) as f:
                    for i,values in enumerate(rows,4):
                        if i>1048576:raise ValueError(f'{ws.title}: limite de linhas XLSX excedido; exportação cancelada sem truncar.')
                        if len(values)!=ncols:raise ValueError(f'{ws.title}: largura de registo incoerente.')
                        cells=''.join(_cell(f'{letter}{i}',v,ts,ns) for letter,v in zip(letters,values))
                        f.write(f'<row r="{i}">{cells}</row>'.encode('utf-8'));last=i
                end=f'{letters[-1]}{last}'
                head=re.sub(r'<dimension ref="[^"]*"\s*/>',f'<dimension ref="A1:{end}"/>',head,count=1)
                tail=re.sub(r'<autoFilter ref="[^"]*"',f'<autoFilter ref="A3:{end}"',tail,count=1)
                with dst.open(info.filename,'w',force_zip64=True) as w:
                    w.write(head.encode());
                    with spool.open('rb') as r:copyfileobj(r,w,1024*1024)
                    w.write(('</sheetData>'+tail).encode())
                spool.unlink()
        os.replace(final,path)
