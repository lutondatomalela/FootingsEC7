"""Matriz EC7/EC2 por fundação e combinação — auditoria de cobertura, nunca certificação.

Sem dados completos não se escreve 'VERIFICA'. O dimensionamento é de elevada
responsabilidade: exigir cálculos reproduzíveis, documentos e revisão independente.
O estado 'EVIDÊNCIA COMPLETA — REVISÃO HUMANA OBRIGATÓRIA' NÃO é aprovação da obra.
"""
from __future__ import annotations
from dataclasses import dataclass,asdict
from math import isfinite
from typing import Mapping,Sequence

# Requisitos da 1.ª geração EC7 (DA1) e EC2 (referência explícita).
# Se um estado limite não se aplicar, a não aplicabilidade deve ser
# documentada com justificação técnica e referência verificável.
GEO_ELU=('GEO_C1_CAPACIDADE','GEO_C2_CAPACIDADE',
         'GEO_C1_DESLIZAMENTO','GEO_C2_DESLIZAMENTO',
         'GEO_ESTABILIDADE_GLOBAL','GEO_UPL','GEO_HYD')
GEO_ELS=('ELS_ASSENTAMENTO_TOTAL','ELS_ASSENTAMENTO_DIFERENCIAL',
         'ELS_ROTACAO','ELS_PRESSOES_CONTACTO')
EC2_STR=('STR_N_MY_MZ','STR_CORTE_X','STR_CORTE_Y',
         'STR_PUNCOAMENTO','STR_ANCORAGEM','STR_ARMADURA_MINIMA','STR_PORMENORIZACAO')
EC2_ELS=('ELS_FENDILHACAO','ELS_DEFORMACAO')
REGIAO_D=('D_CARGAS_6D','D_TOPOLOGIA','D_ESCORAS','D_NOS',
          'D_TIRANTES','D_ANCORAGENS','D_ARMADURA_TRANSVERSAL',
          'D_FENDILHACAO_SPLITTING','D_COMPATIBILIDADE','D_CAMPO_TENSOES')
RELEASE=('PROVENIENCIA_SOLO','ANEXO_NACIONAL','CONVERGENCIA',
         'VALIDACAO_INDEPENDENTE','CONTROLO_WINDOWS','REVISAO_PROJETISTA')
ALL_CHECKS=GEO_ELU+GEO_ELS+EC2_STR+EC2_ELS+REGIAO_D+RELEASE
COMBINATIONS=('DA1-C1','DA1-C2','ELS')
DOCUMENTAL_CHECKS=frozenset(RELEASE+('D_TOPOLOGIA','D_ARMADURA_TRANSVERSAL',
    'D_FENDILHACAO_SPLITTING','D_COMPATIBILIDADE','D_CAMPO_TENSOES','STR_PORMENORIZACAO'))
ALLOWED_NA={'GEO_ESTABILIDADE_GLOBAL','GEO_UPL','GEO_HYD',
            'STR_PUNCOAMENTO','ELS_ASSENTAMENTO_DIFERENCIAL',
            'ELS_FENDILHACAO','ELS_DEFORMACAO'}


@dataclass(frozen=True)
class QualificationItem:
    code:str
    scope:str
    status:str
    reason:str
    evidence_reference:str|None
    ratio:float|None=None


@dataclass(frozen=True)
class QualificationReport:
    status:str
    project:str
    foundation:str
    checks:tuple[QualificationItem,...]
    complete:int
    blockers:int
    notes:tuple[str,...]=(
        'Matriz de evidências; não executa automaticamente todas as verificações EC7 e EC2.',
        'Relatórios e avaliações apenas podem integrar cálculos independentes, coerentes e revistos.',
        'A satisfação dos campos não equivale a aprovação nem dispensa engenheiro responsável.',
    )
    def to_dict(self):return asdict(self)


def _finite_number(raw):
    try:
        if isinstance(raw,bool):return None
        f=float(raw)
        return f if isfinite(f) else None
    except (ValueError,TypeError,OverflowError):return None


def evaluate_qualification_manifest(data:Mapping)->QualificationReport:
    if not isinstance(data,Mapping):raise ValueError('Qualificação: manifest deve ser objeto JSON.')
    for key in ('project','foundation'):
        if not isinstance(data.get(key),str) or not data[key].strip():
            raise ValueError(f'Qualificação: {key} obrigatório.')
    defined=data.get('checks',{})
    if not isinstance(defined,Mapping):raise ValueError('Qualificação: checks deve ser objeto.')
    if set(defined)-set(ALL_CHECKS):raise ValueError('Qualificação: verificações desconhecidas: '+str(sorted(set(defined)-set(ALL_CHECKS))))
    # Explicit origins required even for an otherwise favourable numerical check.
    rows=[]
    combinations=data.get('combinations')
    for combo in COMBINATIONS:
        if not isinstance(combinations,Mapping) or not isinstance(combinations.get(combo),Mapping):
            rows.append(QualificationItem('COMB_'+combo,'COBERTURA DE AÇÕES','PENDENTE',
                'Lista das combinações e origem das ações ausentes.',None))
            continue
        info=combinations[combo]
        ref=info.get('reference')
        required=info.get('expected_case_ids')
        calculated=info.get('calculated_case_ids')
        if not isinstance(ref,str) or len(ref.strip())<8 or not isinstance(required,list) or not required or \
           not isinstance(calculated,list) or not calculated or any(not isinstance(v,str) or not v.strip() for v in required+calculated) or \
           len(set(required))!=len(required) or len(set(calculated))!=len(calculated):
            rows.append(QualificationItem('COMB_'+combo,'COBERTURA DE AÇÕES','BLOQUEADO',
                'Referência, casos esperados e calculados são obrigatórios e sem duplicados.',ref if isinstance(ref,str) else None))
            continue
        missing=sorted(set(required)-set(calculated))
        unexpected=sorted(set(calculated)-set(required))
        if missing or unexpected:
            rows.append(QualificationItem('COMB_'+combo,'COBERTURA DE AÇÕES','BLOQUEADO',
                f'Casos ausentes: {missing}. Casos imprevistos: {unexpected}.',ref))
            continue
        rows.append(QualificationItem('COMB_'+combo,'COBERTURA DE AÇÕES','EVIDÊNCIA DECLARADA',
            f'{len(required)} casos declarados; conferir a origem das ações e fatores.',ref))
    for key in ALL_CHECKS:
        block=defined.get(key)
        category=('EC7 ELU' if key in GEO_ELU else 'EC7 ELS' if key in GEO_ELS else
                  'EC2 STR' if key in EC2_STR else 'EC2 ELS' if key in EC2_ELS else
                  'EC2 REGIÃO D' if key in REGIAO_D else 'RELEASE')
        if not isinstance(block,Mapping):
            rows.append(QualificationItem(key,category,'PENDENTE','Evidência ausente.',None));continue
        state=block.get('status')
        origin=block.get('reference')
        if not isinstance(origin,str) or len(origin.strip())<8:
            rows.append(QualificationItem(key,category,'BLOQUEADO','Referência rastreável ausente/incompleta.',None));continue
        if state=='NA':
            why=block.get('justification')
            if key not in ALLOWED_NA or not isinstance(why,str) or len(why.strip())<15:
                rows.append(QualificationItem(key,category,'BLOQUEADO',
                    'Não aplicabilidade não permitida ou não fundamentada.',origin));continue
            rows.append(QualificationItem(key,category,'NA JUSTIFICADA',why,origin));continue
        if state!='OK':
            rows.append(QualificationItem(key,category,'BLOQUEADO',
                str(block.get('note') or 'Verificação não concluída.'),origin));continue
        if key in DOCUMENTAL_CHECKS:
            if block.get('verified') is not True or not isinstance(block.get('reviewer'),str) or len(block['reviewer'].strip())<5:
                rows.append(QualificationItem(key,category,'BLOQUEADO',
                    'Documento/revisão independente não confirmados.',origin));continue
            rows.append(QualificationItem(key,category,'EVIDÊNCIA DECLARADA',
                'Documento declarado; confirmar autenticidade e âmbito da revisão.',origin))
            continue
        # Verificações numéricas: procura e limite demonstrados (ambos positivos ou nulos conforme natureza).
        ed=_finite_number(block.get('effect'))
        rd=_finite_number(block.get('resistance'))
        if ed is None or rd is None or ed<0 or rd<=0:
            rows.append(QualificationItem(key,category,'BLOQUEADO',
                'Valores finitos de procura e limite positivo obrigatórios.',origin));continue
        if not isinstance(block.get('method'),str) or len(block['method'].strip())<6:
            rows.append(QualificationItem(key,category,'BLOQUEADO',
                'Método de cálculo e base normativa em falta.',origin));continue
        if ed>rd*(1+1e-12):
            rows.append(QualificationItem(key,category,'NÃO CONFORME',
                'Procura superior ao limite.',origin,ed/rd));continue
        # Summary evidence does not assert that reference or geometry were verified.
        rows.append(QualificationItem(key,category,'EVIDÊNCIA DECLARADA',
            'Resultado declarado; conferir cálculo, documentos e hipóteses.',origin,ed/rd))
    blocks=sum(r.status not in ('EVIDÊNCIA DECLARADA','NA JUSTIFICADA') for r in rows)
    complete=len(rows)-blocks
    return QualificationReport(
        'EVIDÊNCIA COMPLETA — REVISÃO HUMANA OBRIGATÓRIA' if blocks==0 else 'NÃO APTO — EVIDÊNCIA INCOMPLETA',
        data['project'],data['foundation'],tuple(rows),complete,blocks)
