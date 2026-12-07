"""Presentation and atomic export helpers; never calculate or approve results."""
from pathlib import Path
from tempfile import mkstemp
from math import isfinite
import os
import re
import unicodedata

RESULT_COLUMNS=('name','type','state','q','w','M','V','T','detail')
STATES=('Todos','NÃO OK','BLOQUEADO','VERIFICAR','OK')


def normalized(value):
    return ''.join(c for c in unicodedata.normalize('NFKD',str(value).casefold()) if not unicodedata.combining(c))


def _natural(v):
    return tuple((1,int(t)) if t.isdigit() else (0,t) for t in re.split(r'(\d+)',normalized(v)))


def visible_rows(records, query='', state='Todos', column='name', descending=False):
    """Records are (stable identity, job key, presentation row). Missing last."""
    if column not in RESULT_COLUMNS:raise ValueError('Coluna desconhecida.')
    tokens=normalized(query).split()
    items=[r for r in records if (state=='Todos' or r[2]['state']==state) and all(t in normalized(' '.join(str(r[2].get(k,'')) for k in ('name','type','state','detail'))+' '+str(r[1])) for t in tokens)]
    numeric=column in ('q','w','M','V','T')
    def missing(r):
        x=r[2].get(column)
        return x is None or (numeric and (not isinstance(x,(int,float)) or not isfinite(x)))
    present=[r for r in items if not missing(r)]
    present.sort(key=lambda r:r[2][column] if numeric else _natural(r[2][column]),reverse=descending)
    return present+[r for r in items if missing(r)]


def row_counts(records):
    counts={s:0 for s in STATES[1:]}
    for _,_,row in records:
        state=row['state'];counts[state]=counts.get(state,0)+1
    return counts


class ExportCancelled(Exception):pass


def atomic_export(exporter,result,path,cancel=None):
    """Write in target directory and replace only after success, never truncate old file.

    Cancellation is cooperative: it discards a completed temporary output.
    It does not interrupt ReportLab/openpyxl mid-write.
    """
    target=Path(path)
    if cancel is not None and cancel.is_set():raise ExportCancelled('Exportação cancelada.')
    fd,tmp=mkstemp(prefix='.'+target.stem+'-',suffix=target.suffix,dir=target.parent)
    os.close(fd)
    try:
        exporter(result,tmp)
        if cancel is not None and cancel.is_set():raise ExportCancelled('Exportação cancelada.')
        if not Path(tmp).stat().st_size:raise IOError('O exportador não produziu conteúdo.')
        os.replace(tmp,target)
    finally:
        Path(tmp).unlink(missing_ok=True)
