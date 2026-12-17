"""Auditoria documental de entradas para estudos EC7/EC2, sem alterar resultados.

Rejeita dados provisórios declarados e o uso de tensão admissível nula como
substituto de caracterização geotécnica. Não infere uma resistência do terreno.
"""
from __future__ import annotations
from dataclasses import asdict,dataclass
from math import isfinite
from typing import Mapping


@dataclass(frozen=True)
class ProjectInputAudit:
    status:str
    project:str
    blockers:tuple[str,...]
    observations:tuple[str,...]
    def to_dict(self):return asdict(self)


def audit_project_inputs(project:Mapping)->ProjectInputAudit:
    if not isinstance(project,Mapping):raise ValueError('Projeto: JSON deve ser objeto.')
    title=str(project.get('project_name') or '').strip()
    if not title:raise ValueError('Projeto: project_name obrigatório.')
    soil=project.get('soil')
    blocks=[];notes=[]
    if not isinstance(soil,Mapping):
        blocks.append('EC7: bloco soil ausente.')
    else:
        mode=soil.get('geotechnical_input_mode','parameters')
        state=('sls' if mode=='sigma_adm' else soil.get('limit_state','sls'))
        if mode in ('sigma_adm','limit'):
            sls=state=='sls'
            source=str(soil.get('sigma_adm_source' if sls else 'q_rd_source') or '').strip()
            value=soil.get('sigma_adm_kpa' if sls else 'q_rd_kpa')
            try:v=float(value)
            except (TypeError,ValueError,OverflowError):v=float('nan')
            if not isfinite(v) or v<=0:
                blocks.append('EC7: '+('σadm' if sls else 'qRd')+' não é positiva e finita.')
            if not source or any(x in source.casefold() for x in ('por definir','hipótese','hipotese','ensaio fictício','ensaio ficticio')):
                (notes if sls else blocks).append('EC7: falta fonte geotécnica documentada de '+('σadm; comparação numérica mantém-se válida para o limite introduzido.' if sls else 'qRd.'))
            if not sls and soil.get('q_rd_scope') not in ('C1','C2','both'):
                blocks.append('EC7: qRd não tem âmbito DA1-C1/C2 definido.')
            if sls and soil.get('estimated_elu_enabled') is True:
                blocks.append('EC7: qRd estimado por hipótese expressa do projetista, sem validação geotécnica independente.')
            notes.append('EC7: tensão limite não demonstra a segurança integral.')
        elif mode!='parameters':
            blocks.append('EC7: método de cálculo geotécnico desconhecido.')
        else:
            notes.append('EC7: verificar proveniência dos parâmetros característicos do terreno.')
        if mode=='parameters' and soil.get('analysis_mode')=='both':
            notes.append('EC7: análise drenada e não drenada requer parâmetros característicos e perfis fundamentados.')
    for key in ('actions_c1','actions_c2','actions_sls'):
        d=project.get(key)
        if not d or not isinstance(d,(list,tuple,dict)):
            blocks.append(f'Ações: {key} ausente/vazio; não se pode validar todas as combinações.')
        else:
            notes.append(f'Ações: {key} existe; a origem das ações e fatores ainda precisa de auditoria independente.')
    note=str(project.get('notes') or '').casefold()
    if any(marker in note for marker in ('pré-análise','pre-analise','provisóri','não dimensionad','pendente')):
        blocks.append('Geometria/dados declarados provisórios nas notas do projeto; não qualificados para dimensionamento final.')
    if not project.get('foundation_registry'):
        blocks.append('Não há registo explícito de tipologias/fundações.')
    if not project.get('materials'):
        blocks.append('EC2: materiais não declarados.')
    return ProjectInputAudit('NÃO APTO — ENTRADAS PENDENTES' if blocks else 'ENTRADAS DECLARADAS — A VALIDAR',
                title,tuple(blocks),tuple(notes))
