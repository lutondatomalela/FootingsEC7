"""Leitura auditável de cargas *por metro* exportadas do modelo global.

Um ID do ficheiro é apenas um identificador de resultado: não se pode deduzir
uma parede, a sua orientação nem um núcleo exclusivamente das ações por metro.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from pathlib import Path
from collections import defaultdict
import csv
import io
import math
import re
from typing import Any

from .inputs import _read_csv_text, _normalise_case_id

FIELDS = ("FX", "FY", "FZ", "MX", "MY", "MZ")


class LinearReactionError(ValueError):
    pass


@dataclass(frozen=True)
class LinearReaction:
    node: str
    case: str
    FX: float
    FY: float
    FZ: float
    MX: float
    MY: float
    MZ: float
    source_line: int = 0


@dataclass
class LinearReactionCatalog:
    rows: list[LinearReaction] = field(default_factory=list)
    skipped: dict[str, list[str]] = field(default_factory=dict)
    source: str = ""
    all_cases: set[str] = field(default_factory=set)
    # nodes with missing/invalid cases cannot silently supply a truncated design envelope

    @property
    def by_node(self) -> dict[str, list[LinearReaction]]:
        result: dict[str, list[LinearReaction]] = defaultdict(list)
        for row in self.rows:
            result[row.node].append(row)
        return dict(result)

    @property
    def eligible(self) -> dict[str, list[LinearReaction]]:
        return {node: rr for node, rr in self.by_node.items()
                if node not in self.skipped and {r.case for r in rr} == self.all_cases}


def _parse_scalar(token: Any) -> float:
    s = str(token if token is not None else "").strip().replace("\u00a0", "").replace(" ", "")
    if not s or s.upper() in ("N/A", "NAN", "-", "--", "#N/A", "INF", "-INF"):
        raise LinearReactionError(f"Ação em falta: {token!r}")
    if "," in s and "." in s:
        s = s.replace(".", "").replace(",", ".") if s.rfind(",") > s.rfind(".") else s.replace(",", "")
    else:
        s = s.replace(",", ".")
    try: value = float(s)
    except ValueError: raise LinearReactionError(f"Ação inválida: {token!r}") from None
    if not math.isfinite(value):
        raise LinearReactionError(f"Ação não finita: {token!r}")
    return value


def parse_linear_reactions(text: str, source: str = "") -> LinearReactionCatalog:
    if not text or not text.strip():
        raise LinearReactionError("Tabela vazia.")
    sample=text.splitlines()[0]
    sep=";" if ";" in sample else "\t" if "\t" in sample else ","
    data=csv.reader(io.StringIO(text), delimiter=sep)
    header=next(data,None)
    if not header or len(header)<7:
        raise LinearReactionError("Esperado: Node/Case e seis colunas FX, FY, FZ, MX, MY, MZ por metro.")
    norm=[re.sub(r"\s+", "", str(h).upper()) for h in header]
    if "NODE/CASE" not in norm[0]:
        raise LinearReactionError("A primeira coluna deve identificar Node/Case.")
    for col,name,unit in zip(norm[1:7],FIELDS,("KN/M",)*3+("KNM/M",)*3):
        # Nunca aceitar KN/M como substring de KN/M² nem KNM/M como substring
        # de uma unidade de carregamento diferente: mudaria as resultantes.
        canonical = col.replace("·", "").replace(".", "")
        accepted = {f"{name}({unit})", f"{name}[{unit}]"}
        if canonical not in accepted:
            raise LinearReactionError(
                f"Cabeçalho {name}: esperado exatamente {name} ({unit.lower()}); "
                "não misture reações nodais, por área ou por metro."
            )
    result=LinearReactionCatalog(source=source)
    seen=set()
    for line_number,rec in enumerate(data,2):
        if not rec or not any(str(v).strip() for v in rec):continue
        first=str(rec[0]).strip()
        match=re.match(r"^([^/\s]+)\s*/\s*([^\s(]+)",first)
        if not match:
            raise LinearReactionError(f"Linha {line_number}: identificador Node/Case inválido: {first!r}.")
        node,case=match.group(1),_normalise_case_id(match.group(2))
        key=(node,case)
        result.all_cases.add(case)
        if key in seen:
            result.skipped.setdefault(node,[]).append(f"combinação {case} repetida (linha {line_number})")
            continue
        seen.add(key)
        if len(rec)<7:
            result.skipped.setdefault(node,[]).append(f"linha {line_number}: menos de seis ações")
            continue
        try: values=[_parse_scalar(v) for v in rec[1:7]]
        except LinearReactionError as exc:
            result.skipped.setdefault(node,[]).append(f"linha {line_number}, combinação {case}: {exc}")
            continue
        result.rows.append(LinearReaction(node,case,*values,source_line=line_number))
    if not result.all_cases:raise LinearReactionError("Não foram encontradas combinações.")
    for node,rr in result.by_node.items():
        missing=result.all_cases - {r.case for r in rr}
        if missing and node not in result.skipped:
            result.skipped[node]=[f"faltam {len(missing)} combinações: {', '.join(sorted(missing)[:8])}"]
    return result


def load_linear_reactions(path: str) -> LinearReactionCatalog:
    p=Path(path)
    if p.suffix.lower()==".csv":
        text,_enc=_read_csv_text(str(p))
        return parse_linear_reactions(text,p.name)
    if p.suffix.lower()==".xlsx":
        try:from openpyxl import load_workbook
        except ImportError:raise LinearReactionError("A importação XLSX exige openpyxl.") from None
        wb=load_workbook(str(p),read_only=True,data_only=True)
        try:
            buf=io.StringIO();w=csv.writer(buf,delimiter=";")
            for row in wb.active.iter_rows(values_only=True):w.writerow(row)
            return parse_linear_reactions(buf.getvalue(),p.name)
        finally:wb.close()
    raise LinearReactionError("Formato não suportado; importe CSV ou XLSX.")


def suggested_groups(catalog: LinearReactionCatalog, coords: dict[str,dict[str,Any]], max_gap: float=3.0) -> list[dict[str,Any]]:
    """Propostas conservadoras por proximidade XY; NÃO identifica topologia de paredes.

    Isolados tornam-se candidatos a sapata corrida; conjuntos não colineares
    tornam-se candidatos a núcleo. Um grupo colinear continua a ser 'indeterminado'.
    """
    eligible=catalog.eligible
    if not coords:
        return [{"ids":[n],"hint":"Corrida candidata — geometria não disponível"} for n in eligible]
    ids=[n for n in eligible if n in coords and all(k in coords[n] for k in ("x","y"))]
    parent={n:n for n in ids}
    def root(n):
        while parent[n]!=n:
            parent[n]=parent[parent[n]];n=parent[n]
        return n
    for i,n in enumerate(ids):
        for m in ids[i+1:]:
            a,b=coords[n],coords[m]
            if math.hypot(float(a["x"])-float(b["x"]),float(a["y"])-float(b["y"]))<=max_gap:
                parent[root(m)]=root(n)
    groups=defaultdict(list)
    for n in ids:groups[root(n)].append(n)
    out=[]
    for members in groups.values():
        xs=[float(coords[n]["x"]) for n in members];ys=[float(coords[n]["y"]) for n in members]
        noncol=False
        if len(members)>=3:
            x0,y0=xs[0],ys[0]
            noncol=any(abs((xs[i]-x0)*(ys[j]-y0)-(ys[i]-y0)*(xs[j]-x0))>0.01
                        for i in range(1,len(xs)) for j in range(i+1,len(xs)))
        hint=("Possível núcleo — confirmar paredes" if noncol else
              "Corrida candidata" if len(members)==1 else "Grupo próximo — tipologia indeterminada")
        out.append({"ids":members,"hint":hint})
    for n in eligible:
        if n not in ids:out.append({"ids":[n],"hint":"Corrida candidata — sem coordenadas"})
    return out


def convert_line_case(row: LinearReaction,kind:str,compression_positive:bool=True,
                      invert_transverse:bool=False):
    """Conversão explícita para o referencial de cálculo (+N compressão).

    O ficheiro exportado pode adotar sinal de reação diferente; não se infere
    a convenção pelo sinal de FZ, que pode variar com a combinação.
    """
    from .extended import LineCase
    factor=-1.0 if invert_transverse else 1.0
    return LineCase(row.case,kind,row.FZ*(1 if compression_positive else -1),
                    row.FX*factor,row.FY*factor,row.MX*factor,row.MY*factor,row.MZ*factor)
