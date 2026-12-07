"""Release-gate EC7/EC2 por caso *efetivo* e por secção física (v1.88.7).

Este módulo verifica somente consistência, cobertura, integridade referencial e
aritmética de evidências apresentadas; NÃO calcula capacidades normativas,
não valida a autenticidade dos documentos nem qualifica por si uma fundação.

Todos os casos esperados no manifesto têm de ter uma linha de evidência para
cada estado limite aplicável (ou justificação de NA permitida). Não se permite
atribuir a todos os casos o resultado favorável da envolvente de um caso só.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from math import isfinite
from collections.abc import Mapping
import re

from .qualification_gate import (
    GEO_ELU, GEO_ELS, EC2_STR, EC2_ELS, REGIAO_D,
    RELEASE, ALL_CHECKS, COMBINATIONS, DOCUMENTAL_CHECKS, ALLOWED_NA,
)

_HEX64 = re.compile(r"^[0-9a-fA-F]{64}$")
_PER_CASE = tuple(code for code in ALL_CHECKS if code not in RELEASE)


def _applicable(code: str) -> tuple[str, ...]:
    if code in ('GEO_C1_CAPACIDADE', 'GEO_C1_DESLIZAMENTO'):
        return ('DA1-C1',)
    if code in ('GEO_C2_CAPACIDADE', 'GEO_C2_DESLIZAMENTO'):
        return ('DA1-C2',)
    if code in GEO_ELS or code in EC2_ELS:
        return ('ELS',)
    return ('DA1-C1','DA1-C2')


def _reference(value, min_length=8):
    return isinstance(value,str) and len(value.strip())>=min_length and 'POR DEFINIR' not in value.upper() and 'PREENCHER' not in value.upper()


def _finite(raw):
    if isinstance(raw,bool):return None
    try:
        x=float(raw)
        return x if isfinite(x) else None
    except (TypeError,ValueError,OverflowError):return None


def _sha(raw):return isinstance(raw,str) and bool(_HEX64.fullmatch(raw))


@dataclass(frozen=True)
class StrictIssue:
    code: str
    combination: str
    case_id: str
    section_id: str
    reason: str


@dataclass(frozen=True)
class StrictQualification:
    project: str
    foundation: str
    status: str
    expected_records: int
    accepted_records: int
    blockers: tuple[StrictIssue,...]
    notes: tuple[str,...] = (
        'Auditoria de cobertura/referências e limites: NÃO é cálculo independente de EC7/EC2.',
        'Hashes declarados são comparados entre registos, mas NÃO autenticam ficheiros externos.',
        'Ações de cada combinação e secções físicas requerem verificação pelo projetista.',
        'Mesmo sem bloqueios, requer validação física independente e revisão profissional.',
    )

    def to_dict(self):return asdict(self)


def evaluate_strict_manifest(data:Mapping) -> StrictQualification:
    """Auditoria fail-closed da cobertura de resultados por caso e secção.

    Esquema (obrigatório):
      project, foundation
      combinations: {DA1-C1: {expected_case_ids: [..], calculated_case_ids: [..],
        reference: str, case_sha256: {case_id: hex64}}, ...}
      sections: [identificador físico...]
      case_checks: {code: [{combination,case_id,section_id,case_sha256,
        status,reference,method,source,unit,effect,resistance}, ...]}
      release_checks: {code: {status:'OK',verified:true,reviewer,reference}, ...}

    Para verificações documentais por caso: verified=true, reviewer, reference
    sem effect/resistance. A não aplicabilidade NA é proibida excepto no
    subconjunto explícito de ALLOWED_NA, com justificação técnica rastreável.
    """
    if not isinstance(data,Mapping):raise ValueError('Qualificação estrita: manifesto deve ser objeto.')
    for key in ('project','foundation'):
        if not _reference(data.get(key),1):raise ValueError(f'Qualificação estrita: {key} em falta.')
    issues=[]; accepted=0; expected=0
    def fail(code,combo='',case='',section='',why=''):
        issues.append(StrictIssue(str(code),str(combo),str(case),str(section),str(why)))

    combos=data.get('combinations')
    expected_by_combo={}
    digests_by_combo={}
    if not isinstance(combos,Mapping):combos={}
    for combo in COMBINATIONS:
        info=combos.get(combo)
        if not isinstance(info,Mapping):
            fail('COMB',combo,why='Combinação em falta.');continue
        wanted=info.get('expected_case_ids');calculated=info.get('calculated_case_ids')
        if (not isinstance(wanted,list) or not wanted or not isinstance(calculated,list)
            or not calculated or any(not isinstance(x,str) or not x.strip() for x in wanted+calculated)
            or len(set(wanted))!=len(wanted) or len(set(calculated))!=len(calculated)):
            fail('COMB',combo,why='Listas de casos inválidas, vazias ou duplicadas.');continue
        expected_by_combo[combo]=tuple(wanted)
        if set(wanted)!=set(calculated):
            fail('COMB',combo,why='Casos calculados diferem dos esperados.')
        if not _reference(info.get('reference')):
            fail('COMB',combo,why='Origem das combinações não rastreável.')
        digests=info.get('case_sha256')
        if not isinstance(digests,Mapping) or set(digests)!=set(wanted) or not all(_sha(x) for x in digests.values()):
            fail('COMB',combo,why='SHA-256 de entrada em falta/inválido para pelo menos um caso.')
        else:digests_by_combo[combo]=digests

    sections=data.get('sections')
    if (not isinstance(sections,list) or not sections or
        any(not isinstance(s,str) or not s.strip() for s in sections) or
        len(set(sections))!=len(sections)):
        fail('SECTIONS',why='Secções físicas ausentes, inválidas ou duplicadas.')
        sections=[]
    checks=data.get('case_checks')
    if not isinstance(checks,Mapping):checks={}
    for unknown in sorted(set(checks)-set(_PER_CASE)):
        fail(unknown,why='Verificação desconhecida ou documental de release colocada em case_checks.')
    for code in _PER_CASE:
        records=checks.get(code)
        if not isinstance(records,list):records=[]
        keyed={}
        for row in records:
            if not isinstance(row,Mapping):
                fail(code,why='Registo não é objeto.');continue
            combo=row.get('combination');case=row.get('case_id');section=row.get('section_id')
            if not all(isinstance(x,str) and x.strip() for x in (combo,case,section)):
                fail(code,why='Registo sem combinação/caso/secção física.');continue
            key=(combo,case,section)
            if key in keyed:fail(code,*key,why='Resultado duplicado.');continue
            keyed[key]=row
            if combo not in _applicable(code) or case not in expected_by_combo.get(combo,()) or section not in sections:
                fail(code,*key,why='Resultado para combinação, caso ou secção fora do âmbito.')
        for combo in _applicable(code):
            for case in expected_by_combo.get(combo,()):
                for section in sections:
                    expected+=1
                    row=keyed.get((combo,case,section))
                    if row is None:
                        fail(code,combo,case,section,'Resultado em falta.');continue
                    origin=row.get('reference');method=row.get('method');source=row.get('source')
                    if not _reference(origin) or not _reference(method,6) or not _reference(source):
                        fail(code,combo,case,section,'Método, proveniência ou referência técnica ausente.');continue
                    digest=digests_by_combo.get(combo,{}).get(case)
                    if not digest or row.get('case_sha256')!=digest:
                        fail(code,combo,case,section,'Hash de ações não corresponde ao caso esperado.');continue
                    state=row.get('status')
                    if state=='NA':
                        if code not in ALLOWED_NA or not _reference(row.get('justification'),15):
                            fail(code,combo,case,section,'NA proibida/sem fundamentação.');continue
                    elif state!='OK':
                        fail(code,combo,case,section,'Verificação sem estado OK/NA.');continue
                    elif code in DOCUMENTAL_CHECKS:
                        if row.get('verified') is not True or not _reference(row.get('reviewer'),5):
                            fail(code,combo,case,section,'Falta revisão documental por caso/secção.');continue
                    else:
                        effect=_finite(row.get('effect'));resistance=_finite(row.get('resistance'))
                        if effect is None or resistance is None or effect<0 or resistance<=0:
                            fail(code,combo,case,section,'Procura/resistência inválida.');continue
                        if not _reference(row.get('unit'),1):
                            fail(code,combo,case,section,'Unidade da comparação não declarada.');continue
                        if effect>resistance*(1+1e-12):
                            fail(code,combo,case,section,'EL excedido — Ed > Rd.');continue
                    accepted+=1
    release=data.get('release_checks')
    if not isinstance(release,Mapping):release={}
    for unknown in sorted(set(release)-set(RELEASE)):
        fail(unknown,why='Requisito de release desconhecido.')
    for code in RELEASE:
        expected+=1
        row=release.get(code)
        if not isinstance(row,Mapping) or row.get('status')!='OK' or row.get('verified') is not True or \
           not _reference(row.get('reviewer'),5) or not _reference(row.get('reference')):
            fail(code,why='Evidência de release, referência ou revisão obrigatória ausente.');continue
        accepted+=1
    if not expected_by_combo:
        fail('COMB',why='Nenhum caso ELU/ELS válido declarado.')
    return StrictQualification(data['project'],data['foundation'],
        'EVIDÊNCIA RASTREÁVEL — REVISÃO INDEPENDENTE OBRIGATÓRIA' if not issues else
        'BLOQUEADO — QUALIFICAÇÃO POR CASO/SECÇÃO INCOMPLETA',
        expected,accepted,tuple(issues))
