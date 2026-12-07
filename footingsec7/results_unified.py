"""Vista transversal de resultados: não altera o motor nem os critérios de segurança.

Cada tipologia é traduzida para o mesmo esquema: estado, combinações,
verificações e limitações. Nunca promove uma pré-análise MEF a EC2/EC7 OK.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class ResultRow:
    combination: str
    group: str
    check: str
    status: str
    value: str
    reference: str
    note: str


@dataclass(frozen=True)
class ResultOverview:
    name: str
    typology: str
    status: str
    combinations: int
    failed: int
    pending: int
    checks: tuple[ResultRow, ...]
    warnings: tuple[str, ...]
    method: str


def _status(value: object) -> str:
    v = str(value or '').upper()
    if v in ('NÃO OK', 'NAO OK', 'ERRO'):
        return 'NÃO OK'
    if v == 'OK':
        return 'OK'
    return 'VERIFICAR'


def summarize(result: Any, typology: str) -> ResultOverview:
    """Normaliza resultados isolados, agrupados, extensos ou do conjunto.

    A visualização não infere segurança a partir da presença de dados MEF.
    """
    if typology == 'network':
        rows=[]
        for c in result.cases:
            rows.append(ResultRow(str(c.case),'Contacto 3D','Controlo numérico',c.status,'—','EC2/EC7 pendentes',str(c.reason)))
            for name,v in c.horizontal_audit.get('els_pressure',{}).items():
                rows.append(ResultRow(str(c.case),'Geotecnia por σadm',name+' — pressão em serviço',v['status'],f"{v['q_kPa']:.3f} / {v['limit_kPa']:.3f} kPa",'Critério σadm introduzido',v.get('source','')))
            for v in c.horizontal_audit.get('geo_checks',[]):
                rows.append(ResultRow(str(c.case),'GEO/ELS',v['element']+' — '+v['check'],_status(v['status']),f"{v['effect']} / {v['limit']} {v['unit']}",v.get('reference',''),v.get('note','')))
        return ResultOverview(result.name,'Conjunto de fundações',result.status,len(result.cases),
            sum(c.status=='NÃO OK' for c in rows),sum(c.status in ('VERIFICAR','BLOQUEADO') for c in rows),
            tuple(rows),tuple(result.warnings),result.method)
    if typology == 'strap':
        name = result.model.name
        label = 'Sapata + viga de equilíbrio + sapata'
        raw_checks = [(f'{c.case} / {c.combination}', ch) for c in result.cases for ch in c.checks]
        combos = {(str(c.case), str(c.combination)) for c in result.cases}
        status = _status(result.status)
        method = 'Análise preliminar 1D e MEF 3D experimental (quando executado)'
    elif typology == 'isolated':
        name = result.project.foundation_name or 'Sapata isolada'
        label = 'Sapata isolada'
        raw_checks = [(getattr(ch, 'case', 'Geral'), ch) for ch in result.checks]
        combos = {(str(x.get('case', '')), str(x.get('combination', ''))) for x in
                  getattr(result, 'bearing', ()) if isinstance(x, dict)}
        status = _status(result.overall_status)
        method = 'Cálculo EC7/EC2 da sapata isolada'
    elif typology == 'extended':
        name = result.project.name
        label = {'combined': 'Sapata dupla', 'strip': 'Sapata corrida',
                 'core': 'Fundação de núcleo'}.get(result.project.kind, 'Fundação')
        raw_checks = [(getattr(ch, 'case', 'Geral'), ch) for ch in result.checks]
        combos = {(str(getattr(c, 'case', '')), str(getattr(c, 'combination', '')))
                  for c in result.cases}
        status = _status(result.status)
        method = 'Modelo geotécnico/estrutural condicionado por tipologia'
    else:
        raise ValueError(f'Tipologia de resultados desconhecida: {typology}')
    rows = []
    for combination, ch in raw_checks:
        v = getattr(ch, 'value', None)
        unit = getattr(ch, 'unit', '')
        valuestr = '—' if v is None else f'{float(v):.3f} {unit}'.strip()
        rows.append(ResultRow(str(combination), str(ch.group), str(ch.name),
                              _status(ch.status) if str(ch.status) not in ('INFORMATIVO', 'NÃO APLICÁVEL')
                              else str(ch.status), valuestr,
                              str(getattr(ch, 'reference', '')),
                              str(getattr(ch, 'note', ''))))
    failures = sum(ch.status == 'NÃO OK' for ch in rows)
    pending = sum(ch.status == 'VERIFICAR' for ch in rows)
    return ResultOverview(name, label, status, len(combos), failures, pending,
                          tuple(rows), tuple(getattr(result, 'warnings', ())), method)


def exceptional_settlements(result: Any) -> list[str]:
    """Deteção apenas diagnóstica: NÃO estabelece limites normativos EC7.

    Assentamentos muito superiores à altura de uma sapata são fisicamente
    incompatíveis com a hipótese de pequenas deformações do submodelo.
    """
    if not hasattr(result, 'model'):
        return []
    heights = (1000. * result.model.h_edge, 1000. * result.model.h_inner)
    notes=[]
    for c in result.cases:
        s = getattr(c, 'ssi', None)
        if s is None:
            continue
        if max(abs(s.w_edge_mm), abs(s.w_inner_mm)) > min(heights):
            notes.append(f'{c.case}: assentamento calculado superior à espessura da sapata; '
                         'rever ks, unidades e domínio de pequenas deformações.')
    return notes
