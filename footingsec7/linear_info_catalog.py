"""Lê um cadastro opcional de fundações (INFO_SAPATAS.txt).

Os nós são identificadores de resultados; não definem, por si, o traçado das
paredes nem o comprimento tributário de uma reação por metro.
"""
from __future__ import annotations
import re
from pathlib import Path


def _expand_node_list(raw: str) -> list[str]:
    out: list[str] = []
    for part in re.split(r'[\s,;]+', raw.strip()):
        if not part:
            continue
        match = re.fullmatch(r'(\d+)\s*para\s*(\d+)',part,re.I)
        if match:
            a,b=map(int,match.groups())
            if b<a or b-a>10000:
                raise ValueError(f'Intervalo de nós inválido: {part}')
            out.extend(str(n) for n in range(a,b+1))
        elif part.isdigit():
            out.append(part)
        else:
            raise ValueError(f'Identificador de nó não reconhecido: {part}')
    return list(dict.fromkeys(out))


def parse_foundation_info(text: str) -> list[dict]:
    """Extrai apenas sapatas corridas e de núcleo independentes.

    Exclui lotes de vigas em que a descrição menciona uma sapata de núcleo
    como apoio partilhado. Não atribui comprimentos nem coordenadas a paredes.
    """
    out: list[dict] = []
    for block in re.split(r'(?=Lote de sapatas\s+[\w.]+\s*\-)', text, flags=re.I):
        header=re.search(r'^Lote de sapatas\s+([\w.]+)\s*-\s*([^\n]+)',block,re.I|re.M)
        if not header:
            continue
        description=header.group(2)
        lower=description.casefold()
        if 'sapata corrida' in lower and 'viga de equilíbrio' not in lower:
            kind='strip'
        elif ('sapata de núcleo' in lower or 'sapata de nucleo' in lower) and ' + ' not in lower:
            kind='core'
        else:
            continue
        label=re.search(r'^\s*-->\s*([^\n]+)',block,re.M)
        nodes=re.search(r'^\s*nodes\s*:\s*([^\n]+)',block,re.I|re.M)
        if not label or not nodes:
            continue
        names=[v.strip() for v in label.group(1).split(',') if v.strip()]
        parsed=_expand_node_list(nodes.group(1))
        if len(names)!=1 or not parsed:
            continue
        out.append(dict(name=names[0],kind=kind,nodes=parsed,
                        hint=description.strip(),source=f'INFO_SAPATAS: lote {header.group(1)}'))
    return out


def load_foundation_info(path: str | Path) -> list[dict]:
    p=Path(path)
    for encoding in ('utf-8-sig','utf-16','cp1252'):
        try:
            return parse_foundation_info(p.read_text(encoding=encoding))
        except UnicodeError:
            pass
    raise ValueError(f'Não foi possível interpretar o ficheiro: {p.name}')


def find_adjacent_foundation_info(csv_path: str | Path) -> Path | None:
    folder=Path(csv_path).parent
    matches=sorted(folder.glob('*INFO_SAPATAS.txt'))
    return matches[0] if len(matches)==1 else None
