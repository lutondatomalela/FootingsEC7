"""Auditoria de rastreabilidade DA1, NÃO recria combinações a partir de reações.

Combinacões independentes C1 (A1/M1) e C2 (A2/M2) têm de ser exportadas
pelo modelo estrutural e identificadas pelo projetista. IDs diferentes não
certificam a origem; ações idênticas podem ser fisicamente possíveis, mas
exigem esclarecimento e impedem uma triagem com falsa confiança.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite
from .inputs import parse_case_spec


@dataclass(frozen=True)
class Da1ProvenanceAudit:
    mode: str
    status: str
    c1_cases: tuple[str,...]
    c2_cases: tuple[str,...]
    documentation: str
    identical_pairs: tuple[tuple[str,str],...]
    details: str


def audit_da1_provenance(cfg, nodes: tuple[str,str]) -> Da1ProvenanceAudit:
    mode=str(cfg.ec7_mode)
    docs=str(getattr(cfg,'da1_generation_reference','') or '').strip()
    c1=tuple(sorted(parse_case_spec(cfg.c1_cases)))
    c2=tuple(sorted(parse_case_spec(cfg.c2_cases)))
    if mode!='explicit_da1':
        return Da1ProvenanceAudit(mode,'NÃO INDEPENDENTE',c1,c2,docs,(),
           'ELU genéricas ou lista C2 não certificam DA1-A1/A2 independentes.')
    if not c1 or not c2 or set(c1)&set(c2):
        return Da1ProvenanceAudit(mode,'CLASSIFICAÇÃO INCOMPLETA',c1,c2,docs,(),
           'É obrigatório indicar C1 e C2 disjuntas para ambos os nós.')
    mapping={}
    duplicates=[]
    for r in cfg.rows:
        if not r.active:
            continue
        key=(str(r.node),str(r.case))
        if key in mapping:
            duplicates.append(key)
        mapping[key]=r
    if duplicates:
        summary=', '.join(f'{n}/{k}' for n,k in sorted(set(duplicates))[:6])
        return Da1ProvenanceAudit(mode,'REAÇÕES DUPLICADAS',c1,c2,docs,(),
            'Há mais de uma reação ativa para o mesmo nó/caso ('+summary+'). '
            'O programa não pode escolher silenciosamente qual utilizar.')
    required=[(n,k) for n in nodes for k in (*c1,*c2)]
    if any(k not in mapping for k in required):
        return Da1ProvenanceAudit(mode,'AÇÕES EM FALTA',c1,c2,docs,(),
           'Faltam reações ativas da(s) combinação(ões) e nó(s).')
    try:
        all_forces=[float(getattr(mapping[key],fld))
                    for key in required for fld in ('FX','FY','FZ','MX','MY','MZ')]
    except (ValueError,TypeError,OverflowError,AttributeError):
        all_forces=[]
    if len(all_forces)!=len(required)*6 or not all(isfinite(v) for v in all_forces):
        return Da1ProvenanceAudit(mode,'AÇÕES INVÁLIDAS',c1,c2,docs,(),
           'Existe uma reação obrigatória com componente não numérica, infinita ou NaN. '
           'Não é possível auditar a proveniência DA1.')
    def signature(case):
        return tuple(float(getattr(mapping[(n,case)],fld))
                     for n in nodes for fld in ('FX','FY','FZ','MX','MY','MZ'))
    pairs=[]
    for a in c1:
        for b in c2:
            left,right=signature(a),signature(b)
            if all(isfinite(x) and isfinite(y) and abs(x-y)<=1.e-9*max(1.,abs(x),abs(y))
                   for x,y in zip(left,right)):
                pairs.append((a,b))
    if pairs:
        return Da1ProvenanceAudit(mode,'AÇÕES COINCIDENTES',c1,c2,docs,tuple(pairs),
          'Existem pares C1/C2 com reações iguais nos dois pilares. '
          'Confirmar a origem dos coeficientes e combinações antes de usar GEO.')
    return Da1ProvenanceAudit(mode,'IDENTIFICADAS — CONFERIR ORIGEM',c1,c2,docs,(),
      ('Referência declarada: '+docs+'. ' if docs else
       'Referência de geração A1/A2 não fornecida. ')+
      'As duas listas são distintas, mas a classificação manual não demonstra '
      'que as ações tenham sido fatoradas como A1/M1 e A2/M2.')
