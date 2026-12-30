"""FootingsEC7: módulo inputs (v1.14.0)."""
from __future__ import annotations
import argparse
import csv
import html
import io
import json
import copy
import math
import os
import re
import sys
import tempfile
import zipfile
import traceback
import webbrowser
import threading
import queue
from functools import lru_cache
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple
from types import SimpleNamespace
import numpy as np
from .data import tk, ttk, filedialog, messagebox, simpledialog

from .data import ActionSet, CalculationError, ReactionRow, ReactionTableConfig

def _validate_positive(name: str, value: float, allow_zero: bool = False) -> None:
    if not math.isfinite(value):
        raise CalculationError(f"{name}: valor não finito.")
    if allow_zero:
        if value < 0:
            raise CalculationError(f"{name}: deve ser >= 0.")
    elif value <= 0:
        raise CalculationError(f"{name}: deve ser > 0.")


def _rect_gauss_grid(B: float, L: float, order: int = 26) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    nodes, weights = np.polynomial.legendre.leggauss(order)
    xs = nodes * B / 2.0
    ys = nodes * L / 2.0
    wx = weights * B / 2.0
    wy = weights * L / 2.0
    xg, yg = np.meshgrid(xs, ys, indexing="xy")
    wg = np.outer(wy, wx)
    return xg.ravel(), yg.ravel(), wg.ravel()


def _clip_polygon_halfplane(
    polygon: Sequence[Tuple[float, float]], a: float, b: float, c: float
) -> List[Tuple[float, float]]:
    def f(pt: Tuple[float, float]) -> float:
        return a + b * pt[0] + c * pt[1]

    output: List[Tuple[float, float]] = []
    for i, current in enumerate(polygon):
        previous = polygon[i - 1]
        fc = f(current)
        fp = f(previous)
        current_inside = fc >= -1e-12
        previous_inside = fp >= -1e-12
        if current_inside:
            if not previous_inside:
                t = fp / (fp - fc)
                output.append(
                    (previous[0] + t * (current[0] - previous[0]), previous[1] + t * (current[1] - previous[1]))
                )
            output.append(current)
        elif previous_inside:
            t = fp / (fp - fc)
            output.append(
                (previous[0] + t * (current[0] - previous[0]), previous[1] + t * (current[1] - previous[1]))
            )
    return output


def _polygon_area(poly: Sequence[Tuple[float, float]]) -> float:
    if len(poly) < 3:
        return 0.0
    return 0.5 * abs(
        sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))
    )







def round_up(value: float, increment: float) -> float:
    return math.ceil((value - 1e-12) / increment) * increment



# -----------------------------------------------------------------------------
# Importação e tratamento de reacções
# -----------------------------------------------------------------------------


_HEADER_ALIASES: Dict[str, str] = {
    "NODECASE": "NODECASE", "NODECASEID": "NODECASE", "NODECASECOMB": "NODECASE",
    "NODE": "NODE", "NO": "NODE", "NODO": "NODE", "NÓ": "NODE",
    "CASE": "CASE", "COMB": "CASE", "COMBINATION": "CASE", "COMBINACAO": "CASE", "CASO": "CASE",
    "FX": "FX", "FY": "FY", "FZ": "FZ", "MX": "MX", "MY": "MY", "MZ": "MZ",
}


def _normalise_header(value: Any) -> str:
    text = str(value or "").strip().upper()
    text = text.replace("ÇÃO", "CAO").replace("Ç", "C").replace("Ã", "A").replace("Á", "A").replace("Ó", "O")
    text = re.sub(r"\([^)]*\)", "", text)
    text = re.sub(r"\[[^]]*\]", "", text)
    text = re.sub(r"[^A-Z0-9]+", "", text)
    return _HEADER_ALIASES.get(text, text)


def _parse_number(value: Any, *, expected: str | None = None,
                  header_factor: float = 1.0) -> float:
    """Converte reações para kN / kN.m sem mascarar NaN nem unidades incompatíveis.

    Células sem sufixo utilizam a unidade explicitada no cabeçalho. Se a
    célula tiver unidade própria, esta prevalece, evitando dupla conversão.
    """
    if value is None or value == "":
        return 0.0  # Compatibilidade com componentes não preenchidas = 0.
    if isinstance(value, bool):
        raise CalculationError(f"Valor booleano numa reação: {value!r}.")
    if isinstance(value, (int, float)):
        number = float(value)
        factor = header_factor
    else:
        source = str(value).strip().replace("\u00a0", "").replace(" ", "")
        if not source or source in {"-", "--"}:
            return 0.0
        suffix = re.search(r"(?i)(k?n(?:[.·]?m{1,2})?)$", source)
        unit = suffix.group(1).lower().replace(".", "").replace("·", "") if suffix else ""
        numeric = source[:suffix.start()] if suffix else source
        if not numeric:
            raise CalculationError(f"Valor numérico inválido na tabela de reações: {value!r}")
        if "," in numeric and "." in numeric:
            numeric = (numeric.replace(".", "").replace(",", ".") if
                       numeric.rfind(",") > numeric.rfind(".") else numeric.replace(",", ""))
        elif "," in numeric:
            numeric = numeric.replace(",", ".")
        try:
            number = float(numeric)
        except ValueError as exc:
            raise CalculationError(f"Valor numérico inválido na tabela de reações: {value!r}") from exc
        factors = {"force": {"kn": 1.0, "n": 0.001},
                   "moment": {"knm": 1.0, "nm": 0.001,
                              "knmm": 0.001, "nmm": 1.0e-6}}
        if unit and expected and unit not in factors[expected]:
            raise CalculationError(f"Unidade {unit!r} incompatível com {expected}: {value!r}.")
        if unit and not expected:
            raise CalculationError("Unidade de reação sem componente identificada.")
        factor = factors[expected][unit] if unit else header_factor
    number *= factor
    if not math.isfinite(number):
        raise CalculationError(f"Reação não finita (NaN ou infinito): {value!r}.")
    return number


def _header_reaction_factor(title: Any, key: str) -> float:
    """Reconhece unidades da coluna; todas as operações usam kN / kN.m."""
    raw = str(title or "").strip()
    unit_match = re.search(r"[([\]]\s*([^()\[\]]+)\s*[)\]]", raw)
    if not unit_match:
        return 1.0  # Formato legado sem unidade explícita.
    unit = unit_match.group(1).strip().lower().replace(" ", "").replace("·", "").replace(".", "")
    if key in {"FX", "FY", "FZ"}:
        allowed = {"kn": 1.0, "n": 0.001}
    else:
        allowed = {"knm": 1.0, "nm": 0.001,
                   "knmm": 0.001, "nmm": 1.0e-6}
    if unit not in allowed:
        raise CalculationError(f"Cabeçalho {key}: unidade {unit_match.group(1)!r} desconhecida; "
                               "utilize kN/kN.m ou unidades N/N.m explicitamente declaradas.")
    return allowed[unit]


def _normalise_case_id(value: Any) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    try:
        number = float(text.replace(",", "."))
        if number.is_integer():
            return str(int(number))
    except ValueError:
        pass
    return text


def _parse_node_case(value: Any) -> Tuple[str, str, str]:
    label = str(value or "").strip()
    if not label:
        return "", "", ""
    match = re.match(r"^\s*([^/]+?)\s*/\s*([^\s(]+)", label)
    if match:
        return match.group(1).strip(), _normalise_case_id(match.group(2)), label

    # Alguns programas copiam o nó e a combinação separados apenas por espaços.
    # Esta alternativa só é aceite quando o segundo campo contém um identificador
    # numérico. Assim, linhas descritivas como «ELU Avb Ok» não são confundidas
    # com uma linha de reacções.
    parts = re.split(r"\s+", label, maxsplit=1)
    if len(parts) > 1 and re.search(r"\d", parts[1]):
        return parts[0].strip(), _normalise_case_id(parts[1]), label
    return "", "", label


_NUMERIC_TOKEN_RE = re.compile(
    r"[-+]?(?:\d+(?:[.,]\d*)?|[.,]\d+)(?:[Ee][-+]?\d+)?"
)


def _parse_reaction_line_loose(line: str, line_number: int = 0) -> Optional[ReactionRow]:
    """Lê uma linha de reacções alinhada por espaços ou com colunas auxiliares.

    É comum a cópia a partir de programas de cálculo incluir colunas de estado,
    por exemplo «ELU Avb Ok», que não constam do cabeçalho exportado. A leitura
    flexível identifica primeiro ``nó/combinação`` e depois os seis primeiros
    valores numéricos correspondentes a FX, FY, FZ, MX, MY e MZ. Texto auxiliar
    antes ou depois desses valores é ignorado.
    """
    raw = str(line or "").strip()
    if not raw:
        return None
    if _normalise_header(raw).startswith("NODECASE"):
        return None

    match = re.match(r"^\s*(?P<node>[^/\s]+)\s*/\s*(?P<case>[^\s(]+)(?P<rest>.*)$", raw)
    if not match:
        return None

    node = match.group("node").strip()
    case = _normalise_case_id(match.group("case"))
    rest = match.group("rest")

    # As etiquetas entre parênteses — (C), (CQC), etc. — não pertencem aos
    # valores das acções e podem conter números em algumas aplicações.
    numeric_region = re.sub(r"\([^)]*\)", " ", rest)
    tokens = _NUMERIC_TOKEN_RE.findall(numeric_region)
    if not tokens:
        return None
    if len(tokens) < 6:
        prefix = f"Linha {line_number}: " if line_number else ""
        raise CalculationError(
            prefix + "foram identificados menos de seis valores numéricos "
            "para FX, FY, FZ, MX, MY e MZ."
        )

    if len(tokens) != 6:
        prefix = f"Linha {line_number}: " if line_number else ""
        raise CalculationError(prefix + f"foram encontrados {len(tokens)} valores numéricos para seis "
                               "componentes; a associação não é inequívoca. Exporte CSV/XLSX com cabeçalho.")
    values = [_parse_number(token, expected=("force" if i < 3 else "moment"))
              for i, token in enumerate(tokens)]
    return ReactionRow(
        node=node,
        case=case,
        label=raw,
        FX=values[0],
        FY=values[1],
        FZ=values[2],
        MX=values[3],
        MY=values[4],
        MZ=values[5],
    )


def _detect_table_rows_from_text(text: str) -> List[List[str]]:
    lines = [line.rstrip("\r") for line in text.splitlines() if line.strip()]
    if not lines:
        raise CalculationError("A área de transferência não contém uma tabela.")
    if any("\t" in line for line in lines[:3]):
        return [line.split("\t") for line in lines]
    if any(";" in line for line in lines[:3]):
        return list(csv.reader(io.StringIO("\n".join(lines)), delimiter=";"))
    try:
        dialect = csv.Sniffer().sniff("\n".join(lines[:8]), delimiters=",;\t|")
        return list(csv.reader(io.StringIO("\n".join(lines)), dialect))
    except csv.Error:
        return [re.split(r"\s{2,}", line.strip()) for line in lines]


def reaction_rows_from_matrix(matrix: Iterable[Sequence[Any]]) -> List[ReactionRow]:
    rows = ((i, row) for i, row in enumerate(matrix, 1)
            if any(v is not None and str(v).strip() for v in row))
    header = next(rows, (0, None))[1]
    if header is None:
        raise CalculationError("A tabela de reacções deve conter cabeçalho e pelo menos uma linha de dados.")
    titles = header
    headers = [_normalise_header(v) for v in titles]
    index: Dict[str, int] = {}
    unit_factors: Dict[str, float] = {}
    for i, header in enumerate(headers):
        if header in {"NODECASE", "NODE", "CASE", "FX", "FY", "FZ", "MX", "MY", "MZ"}:
            if header in index:
                raise CalculationError(f"Coluna duplicada {header}: risco de trocar componentes da reação.")
            index[header] = i
            if header in {"FX", "FY", "FZ", "MX", "MY", "MZ"}:
                unit_factors[header] = _header_reaction_factor(titles[i], header)
    if "NODECASE" not in index and not ({"NODE", "CASE"} <= set(index)):
        raise CalculationError("Não foi identificada a coluna 'Node/Case' nem as colunas separadas 'Node' e 'Case'.")
    missing = [name for name in ("FX", "FY", "FZ", "MX", "MY", "MZ") if name not in index]
    if missing:
        raise CalculationError("Faltam colunas na tabela de reacções: " + ", ".join(missing))

    result: List[ReactionRow] = []
    # Cache only text within this import. Keep units in the key and never
    # merge numeric zeros, signed zeros or booleans from Excel.
    cached_text = lru_cache(maxsize=2048)(_parse_number)
    def component(value, *, expected, header_factor):
        parse = cached_text if isinstance(value, str) else _parse_number
        return parse(value, expected=expected, header_factor=header_factor)

    for line_number, raw in rows:
        padded = raw if len(raw) >= len(headers) else list(raw) + [""] * (len(headers) - len(raw))
        first_cell = str(padded[0] if padded else "").strip()
        # Exportações do Robot podem anexar, após a tabela de reacções, blocos
        # de controlo globais («Case ...», «Sum of val.», «Precision», etc.).
        # Estes blocos não representam reacções nodais e devem ser ignorados.
        if re.match(
            r"^(?:case\s+|sum\s+of\s+|check\s+val\.?|precision\b)",
            first_cell,
            flags=re.IGNORECASE,
        ):
            continue
        if "NODECASE" in index:
            node, case, label = _parse_node_case(padded[index["NODECASE"]])
        else:
            node = str(padded[index["NODE"]] or "").strip()
            case = _normalise_case_id(padded[index["CASE"]])
            label = f"{node}/ {case}"
        if not node or not case:
            # Cabeçalhos repetidos, separadores e linhas de estado são ignorados.
            continue
        try:
            values = [
                component(padded[index["FX"]], expected='force', header_factor=unit_factors["FX"]),
                component(padded[index["FY"]], expected='force', header_factor=unit_factors["FY"]),
                component(padded[index["FZ"]], expected='force', header_factor=unit_factors["FZ"]),
                component(padded[index["MX"]], expected='moment', header_factor=unit_factors["MX"]),
                component(padded[index["MY"]], expected='moment', header_factor=unit_factors["MY"]),
                component(padded[index["MZ"]], expected='moment', header_factor=unit_factors["MZ"]),
            ]
            parsed = ReactionRow(
                node=node, case=case, label=label,
                FX=values[0], FY=values[1], FZ=values[2],
                MX=values[3], MY=values[4], MZ=values[5],
            )
        except CalculationError as exc:
            # Nunca remapear silenciosamente as seis colunas após uma falha:
            # uma leitura flexível poderia converter outro número em força.
            raise CalculationError(f"Linha {line_number}, nó {node}, combinação {case}: {exc}") from exc
        result.append(parsed)
    if not result:
        raise CalculationError("Não foram encontradas linhas de reacções válidas.")
    return result


def reaction_rows_from_text(text: str) -> List[ReactionRow]:
    # Para tabelas alinhadas apenas por espaços, a leitura directa por linha é
    # mais robusta do que inferir separadores. Este caminho também tolera texto
    # auxiliar como «ELU Avb Ok».
    from itertools import islice, chain
    source = (line for line in io.StringIO(str(text or ""), newline="") if line.strip())
    sample = list(islice(source, 3))
    if any("\t" in line for line in sample):
        return reaction_rows_from_matrix(line.rstrip("\r\n").split("\t") for line in chain(sample, source))
    if any(";" in line for line in sample):
        return reaction_rows_from_matrix(csv.reader(chain(sample, source), delimiter=";"))
    lines = [line.rstrip("\r\n") for line in chain(sample, source)]
    if not lines:
        raise CalculationError("A área de transferência não contém uma tabela.")

    if not any("\t" in line or ";" in line for line in lines[:3]):
        # Na leitura por espaços os nomes das colunas não têm posições seguras
        # para efetuar conversão; evitar interpretar N como kN.
        first_line = lines[0]
        for symbol in ("FX", "FY", "FZ", "MX", "MY", "MZ"):
            found = re.search(rf"(?i)\b{symbol}\s*\(([^)]+)\)", first_line)
            if found and _header_reaction_factor(f"{symbol}({found.group(1)})", symbol) != 1.0:
                raise CalculationError("Tabela sem delimitadores com unidades diferentes de kN/kN.m: "
                                       "exporte CSV ou XLSX para garantir a conversão de unidades.")
        loose_rows: List[ReactionRow] = []
        loose_error: Optional[Exception] = None
        for line_number, line in enumerate(lines[1:], start=2):
            try:
                parsed = _parse_reaction_line_loose(line, line_number)
            except CalculationError as exc:
                loose_error = exc
                break
            if parsed is not None:
                loose_rows.append(parsed)
        if loose_rows and loose_error is None:
            return loose_rows
        if loose_error is not None:
            raise loose_error

    return reaction_rows_from_matrix(_detect_table_rows_from_text(text))


# -----------------------------------------------------------------------------
# Coordenadas globais dos nós (Robot: Node;X (m);Y (m);Z (m);Support)
# -----------------------------------------------------------------------------

def node_coordinates_from_text(text: str) -> Dict[str, Dict[str, Any]]:
    """Lê coordenadas globais com validação estrita; ignora apenas o terminador '*'.

    Os eixos globais não são confundidos com o referencial local da sapata.
    Todas as coordenadas e dimensões são em metros.
    """
    table = csv.reader(io.StringIO(text), delimiter=';')
    try:
        header = next(table)
    except StopIteration as exc:
        raise CalculationError('Ficheiro de coordenadas vazio.') from exc
    titles = [_normalise_header(x) for x in header]
    if not all(key in titles for key in ('NODE','X','Y','Z')):
        raise CalculationError('Coordenadas: são necessárias as colunas Node; X (m); Y (m); Z (m); Support.')
    fields = {key:titles.index(key) for key in ('NODE','X','Y','Z')}
    support_idx = titles.index('SUPPORT') if 'SUPPORT' in titles else None
    results: Dict[str, Dict[str, Any]] = {}
    for lineno, row in enumerate(table, start=2):
        if not any(str(x).strip() for x in row):
            continue
        first = str(row[fields['NODE']]).strip() if len(row)>fields['NODE'] else ''
        if first == '*' and not any(x.strip() for x in row[1:]):
            continue
        if not first:
            raise CalculationError(f'Coordenadas, linha {lineno}: identificador do nó vazio.')
        if not first.isdigit():
            raise CalculationError(f'Coordenadas, linha {lineno}: nó inválido {first!r}.')
        node = str(int(first))
        if node in results:
            raise CalculationError(f'Coordenadas, linha {lineno}: nó duplicado {node}.')
        coords={}
        for axis in ('X','Y','Z'):
            i=fields[axis]
            raw=row[i].strip() if i<len(row) else ''
            if not raw:
                raise CalculationError(f'Coordenadas, nó {node}: {axis} em falta.')
            try:
                coords[axis.lower()]=float(raw.replace(' ', '').replace(',','.'))
            except ValueError as exc:
                raise CalculationError(f'Coordenadas, nó {node}: {axis} inválido {raw!r}.') from exc
            if not math.isfinite(coords[axis.lower()]):
                raise CalculationError(f'Coordenadas, nó {node}: {axis} não finito.')
        support = row[support_idx].strip() if support_idx is not None and len(row)>support_idx else ''
        results[node] = {**coords, 'support':support}
    if not results:
        raise CalculationError('O ficheiro não contém nós válidos.')
    return results


def node_coordinates_from_file(path: str) -> Dict[str, Dict[str, Any]]:
    text, _encoding = _read_csv_text(path)
    return node_coordinates_from_text(text)


def supports_from_global_nodes(
    identifiers: Sequence[str], coordinates: Dict[str, Dict[str, Any]],
    geometries: Dict[str, Tuple[float,float,str]],
    z_tolerance_m: float = 0.02,
) -> Tuple[List['ColumnSupport'], Dict[str,float]]:
    """Converte coordenadas globais em locais, sem inventar rotação nem secções.

    Referencial local alinhado com os eixos globais XY; origem na média dos nós.
    É necessário fornecer explicitamente bx/ly/shape para cada nó.
    """
    from .extended import ColumnSupport  # local para evitar ciclo de importação
    nodes=[str(n).strip() for n in identifiers]
    if len(nodes)!=2 or nodes[0]==nodes[1]:
        raise CalculationError('A sapata dupla exige exatamente dois nós diferentes.')
    missing=[n for n in nodes if n not in coordinates]
    if missing:
        raise CalculationError('Nós sem coordenadas: '+', '.join(missing))
    src=[coordinates[n] for n in nodes]
    if math.dist((src[0]['x'],src[0]['y']),(src[1]['x'],src[1]['y']))<=1e-6:
        raise CalculationError('Os dois pilares têm coordenadas em planta coincidentes.')
    if abs(src[0]['z']-src[1]['z'])>z_tolerance_m:
        raise CalculationError('Nós com cotas Z diferentes: confirme o nível de fundação e o sistema de referência.')
    origin={'x':(src[0]['x']+src[1]['x'])/2.,
            'y':(src[0]['y']+src[1]['y'])/2.,
            'z':(src[0]['z']+src[1]['z'])/2.}
    supports=[]
    for n,c in zip(nodes,src):
        if n not in geometries:
            raise CalculationError(f'Nó {n}: defina a secção antes de criar a sapata dupla.')
        bx,ly,shape=geometries[n]
        if shape not in ('rectangular','circular') or min(bx,ly)<=0 or not all(math.isfinite(v) for v in (bx,ly)):
            raise CalculationError(f'Nó {n}: secção de pilar inválida.')
        supports.append(ColumnSupport(n, c['x']-origin['x'], c['y']-origin['y'], bx,
                                      bx if shape=='circular' else ly, shape))
    return supports, origin


def _read_csv_text(path: str) -> Tuple[str, str]:
    """Lê CSV exportados por aplicações correntes, incluindo UTF-16 do Robot.

    A detecção por BOM é prioritária. Na ausência de BOM são testadas codificações
    usuais, rejeitando leituras com caracteres NUL que indiquem UTF-16 mal lido.
    """
    raw = Path(path).read_bytes()
    if not raw:
        raise CalculationError("O ficheiro CSV está vazio.")

    bom_candidates: List[Tuple[bytes, str]] = [
        (b"\xff\xfe", "utf-16"),
        (b"\xfe\xff", "utf-16"),
        (b"\xef\xbb\xbf", "utf-8-sig"),
    ]
    for bom, encoding in bom_candidates:
        if raw.startswith(bom):
            try:
                return raw.decode(encoding), encoding
            except UnicodeDecodeError as exc:
                raise CalculationError(
                    f"O CSV possui marca {encoding}, mas não pôde ser descodificado."
                ) from exc

    last_error: Optional[Exception] = None
    for encoding in ("utf-8-sig", "utf-8", "cp1252", "latin-1", "utf-16-le", "utf-16-be"):
        try:
            decoded = raw.decode(encoding)
            if "\x00" in decoded and not encoding.startswith("utf-16"):
                continue
            return decoded, encoding
        except UnicodeDecodeError as exc:
            last_error = exc
    raise CalculationError(f"Não foi possível determinar a codificação do CSV: {last_error}")


def _open_reaction_book(path):
    """Read single-sheet exports once, including rows beyond stale dimensions."""
    import openpyxl
    if openpyxl.__version__ != '3.1.5':
        return openpyxl.load_workbook(path, read_only=True, data_only=True)

    # Version-specific adapter. Keep cell decoding, styles, dates and shared
    # strings in openpyxl. Never patch global reader classes.
    from openpyxl.reader.excel import ExcelReader
    from openpyxl.worksheet._read_only import ReadOnlyWorksheet

    class StreamingSheet(ReadOnlyWorksheet):
        def _get_size(self):
            # For dimensionless sheets the default probe scans all rows.
            self.reset_dimensions()

    class ReactionReader(ExcelReader):
        def read_worksheets(self):
            if len(self.parser.sheets) != 1:
                return super().read_worksheets()
            entries = list(self.parser.find_sheets())
            if len(entries) != 1:
                raise CalculationError("O livro não contém uma folha de reações válida.")
            sheet, rel = entries[0]
            if not rel.Type.endswith('/worksheet') or rel.target not in self.valid_files:
                raise CalculationError("A folha de reações não é uma tabela válida.")
            ws = StreamingSheet(self.wb, sheet.name, rel.target, self.shared_strings)
            ws.sheet_state = sheet.state
            self.wb._sheets.append(ws)

    reader = ReactionReader(path, read_only=True, data_only=True)
    try:
        reader.read()
        return reader.wb
    except Exception:
        reader.archive.close()
        raise


def reaction_rows_from_file(path: str) -> List[ReactionRow]:
    suffix = Path(path).suffix.lower()
    if suffix == ".xlsx":
        try:
            wb = _open_reaction_book(path)
        except ImportError as exc:
            raise CalculationError("A importação XLSX requer openpyxl: pip install openpyxl") from exc
        try:
            ws = wb.active
            return reaction_rows_from_matrix(ws.iter_rows(values_only=True))
        finally:
            wb.close()
    if suffix == ".csv":
        text, _encoding = _read_csv_text(path)
        return reaction_rows_from_text(text)
    raise CalculationError("Formato não suportado. Utilize .xlsx ou .csv.")


def parse_case_spec(spec: str) -> set[str]:
    result: set[str] = set()
    text = str(spec or "").strip()
    if not text:
        return result
    for token in re.split(r"[,;\s]+", text):
        token = token.strip()
        if not token:
            continue
        match = re.fullmatch(r"(-?\d+)\s*-\s*(-?\d+)", token)
        if match:
            start, end = int(match.group(1)), int(match.group(2))
            if abs(end - start) > 10000:
                raise CalculationError("Intervalo de combinações excessivamente extenso.")
            step = 1 if end >= start else -1
            result.update(str(v) for v in range(start, end + step, step))
        else:
            result.add(_normalise_case_id(token))
    return result


def reaction_to_action(row: ReactionRow, config: ReactionTableConfig) -> ActionSet:
    N = row.FZ if config.fz_compression_sign == "positive" else -row.FZ
    sign = -1.0 if config.invert_transverse_and_moments else 1.0
    return ActionSet(
        name=f"Nó {row.node} — combinação {row.case}",
        N=N,
        Hx=sign * row.FX,
        Hy=sign * row.FY,
        Mx=sign * row.MX,
        My=sign * row.MY,
        Mz=sign * row.MZ,
        node=row.node,
        case=row.case,
    )


def selected_reaction_rows(config: ReactionTableConfig) -> List[ReactionRow]:
    return [row for row in config.rows if row.active and str(row.node) == str(config.selected_node)]


# -----------------------------------------------------------------------------
# Motor EC7
# -----------------------------------------------------------------------------


