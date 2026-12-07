"""Matriz de evidências de cálculo para viga de equilíbrio e duas sapatas.

Não realiza uma verificação normativa. Distingue integridade dos resultados
MEF de evidência de resistência/ELS/combinações. Falha em segurança: nenhum
resultado 'coerente' se converte em aprovação regulamentar.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from math import isfinite
from typing import Any


@dataclass(frozen=True)
class Evidence:
    area: str
    case: str
    status: str
    evidence: str
    next_step: str


@dataclass(frozen=True)
class ReleaseAudit:
    status: str
    scope: str
    evidence: tuple[Evidence, ...]
    blockers: int
    verified_numeric: int

    def to_dict(self) -> dict:
        return asdict(self)


def audit_strap_release(result: Any) -> ReleaseAudit:
    """Audita resultados *presentes*; não assume que foram calculados todos os casos.

    O estado é sempre NÃO APTO enquanto subsistirem EC2/EC7 e validações
    independentes pendentes. Não exige atributos opcionais de versões anteriores.
    """
    entries: list[Evidence] = []
    def put(area, case, status, evidence, next_step):
        entries.append(Evidence(area, case, status, evidence, next_step))

    cases = list(getattr(result, 'cases', ()) or ())
    failures = [(str(c.case), str(c.combination), str(ch.name))
                for c in cases for ch in getattr(c, 'checks', ())
                if str(getattr(ch, 'status', '')).upper() in ('NÃO OK','NAO OK','ERRO')]
    if failures:
        first = '; '.join('/'.join(row) for row in failures[:4])
        put('Não conformidades', '—', 'ALERTA',
            f'{len(failures)} verificações com estado NÃO OK. Primeiras: {first}',
            'Rever os casos desfavoráveis, as hipóteses e os critérios antes do projeto.')
    selected = {str(getattr(c, 'case', '')) for c in cases}
    model = result.model
    if not cases:
        put('Âmbito', '—', 'NÃO DEMONSTRADO', 'Não há combinações calculadas.',
            'Executar combinações ELU e ELS relevantes.')
    else:
        kinds = {str(getattr(c, 'kind', '')).upper() for c in cases}
        if not any(k.startswith('ELS') for k in kinds):
            put('Âmbito', '—', 'NÃO DEMONSTRADO', 'Sem resultados ELS nesta seleção.',
                'Executar as combinações ELS independentes e relevantes.')
        if 'ELU' not in kinds:
            put('Âmbito', '—', 'NÃO DEMONSTRADO', 'Sem resultados ELU nesta seleção.',
                'Executar as combinações ELU relevantes.')

    provenance = getattr(result, 'da1_provenance_audit', None)
    if provenance is None:
        put('DA1', '—', 'NÃO DEMONSTRADO', 'Sem auditoria à proveniência A1/A2.',
            'Importar ações C1 e C2 independentes e registar a origem.')
    else:
        status = str(provenance.status)
        # Identificadores e reações diferentes não provam fatores de ação corretos.
        put('DA1', '—', 'POR VALIDAR', f'{status}. {provenance.details}',
            'Confirmar documentalmente as combinações A1/M1 e A2/M2, por origem de ação.')

    fem_engine = str(getattr(model, 'ssi_engine', '')).startswith('experimental_3d')
    soil_source = str(getattr(model, 'contact_source', '') or '').strip()
    if fem_engine:
        if not soil_source:
            put('Solo', '—', 'NÃO DEMONSTRADO', 'Fonte do contacto geotécnico em falta.',
                'Identificar estudo geotécnico e fundamento de ks/kt/μ.')
        elif any(x in soil_source.lower() for x in ('hipótes', 'hipotes', 'ensaio', 'didát', 'didat')):
            put('Solo', '—', 'POR VALIDAR', 'Fonte de parâmetros declara hipótese/ensaio.',
                'Substituir por caracterização geotécnica aplicável.')
        else:
            put('Solo', '—', 'POR VALIDAR', 'Origem declarada: '+soil_source[:160],
                'Confirmar o estudo geotécnico, sensibilidade e âmbito dos parâmetros.')
    else:
        put('MEF 3D', '—', 'NÃO DEMONSTRADO', 'Motor espacial experimental não selecionado.',
            'Executar e validar modelo 3D onde for necessário.')

    for c in cases:
        ident=f'{c.case}/{c.combination}'
        fem=getattr(c, 'opensees_3d', None)
        if fem_engine:
            if fem is None or not fem.executed:
                put('MEF 3D', ident, 'NÃO DEMONSTRADO',
                    'Análise 3D não executada para esta combinação.',
                    'Executar a combinação no OpenSeesPy e rever a origem dos esforços.')
            else:
                f=getattr(fem, 'global_force_error_kN', None)
                m=getattr(fem, 'global_moment_error_kNm', None)
                total=abs(getattr(c, 'R_edge', 0.))+abs(getattr(c, 'R_inner', 0.))
                length=max(float(model.B_edge),float(model.L_edge),
                           float(model.B_inner),float(model.L_inner),1.)
                good=(f is not None and m is not None and len(f)==len(m)==3
                      and all(isfinite(float(v)) for v in (*f,*m)))
                tol_f=max(.05, .002*total)
                tol_m=max(.05, .002*total*length)
                if good and max(abs(v) for v in f)<=tol_f and max(abs(v) for v in m)<=tol_m:
                    put('Equilíbrio MEF', ident, 'CONSISTENTE',
                        f'Resíduos globais 6D dentro da tolerância: '
                        f'max|ΔF|={max(abs(v) for v in f):.4g} kN; '
                        f'max|ΔM|={max(abs(v) for v in m):.4g} kNm.',
                        'Ainda exige convergência de malha e validação independente.')
                else:
                    put('Equilíbrio MEF', ident, 'NÃO DEMONSTRADO',
                        'Resíduos globais 6D ausentes, inválidos ou excessivos.',
                        'Corrigir o modelo antes de utilizar esforços e pressões.')
                if str(c.kind).upper()=='ELU':
                    shells=getattr(fem, 'shell_forces_local', ())
                    if shells and len(shells)==getattr(fem,'mesh_shells',0) and all(
                        len(vec)==32 and all(isfinite(float(x)) for x in vec)
                        for _tag,_pad,vec in shells):
                        put('Esforços placas', ident, 'CONSISTENTE',
                            f'{len(shells)} placas com 32 resultantes Gauss por elemento.',
                            'Determinar esforços de secções críticas; validar convergência.')
                    else:
                        put('Esforços placas', ident, 'NÃO DEMONSTRADO',
                            'Resultantes ShellMITC4 não disponibilizadas em todas as placas.',
                            'Reexecutar extração antes de dimensionar.')

        if str(c.kind).upper()=='ELU':
            geo=getattr(c,'geo_review_3d',None)
            if geo is None or not getattr(geo,'pads',None):
                put('EC7 GEO', ident, 'NÃO DEMONSTRADO',
                    'Auditoria do contacto e capacidade por sapata não disponível.',
                    'Determinar solicitações de ambas as sapatas e resistência EC7.')
            else:
                put('EC7 GEO', ident, 'POR VALIDAR',
                    f'Auditoria {geo.status}; resultados de capacidade/deslizamento são triagens.',
                    'Fechar GEO com parâmetros e ações DA1 verificados.')
            pad=getattr(c, 'pad_design_3d', ()) or ()
            if len(pad)!=2:
                put('EC2 sapatas', ident, 'NÃO DEMONSTRADO',
                    'Falta a avaliação MEF de uma ou ambas as sapatas.',
                    'Dimensionar flexão, corte, punçoamento, ancoragens nas duas sapatas.')
            else:
                put('EC2 sapatas', ident, 'POR VALIDAR',
                    'Propostas de flexão não incluem fecho definitivo de corte/punçoamento/ancoragens.',
                    'Verificações EC2 completas das duas sapatas.')
            if getattr(c,'beam_design_3d',None) is None:
                put('EC2 viga/ligações', ident, 'NÃO DEMONSTRADO',
                    'Sem revisão EC2 3D da viga para esta combinação.',
                    'Dimensionar N-M-V-T, zonas D, nós e ancoragens.')
            else:
                put('EC2 viga/ligações', ident, 'POR VALIDAR',
                    'Esforços MEF/revisão parcial; regiões D e ancoragens não encerradas.',
                    'Concluir o dimensionamento das ligações e da viga.')
        elif str(c.kind).upper().startswith('ELS'):
            put('EC7 ELS', ident, 'POR VALIDAR',
                'Pressões e assentamentos do contacto são indicativos.',
                'Validar deformabilidade, efeitos de longo prazo e limites de serviço.')

    put('Convergência', '—', 'NÃO DEMONSTRADO',
        'O resultado não inclui certificado de convergência estrutural para todas as combinações.',
        'Executar malhas sucessivas e comparar resultantes nas secções físicas.')
    put('Revisão independente', '—', 'NÃO DEMONSTRADO',
        'Sem evidência de verificação externa integral das fundações e ligações.',
        'Confrontar cálculos EC2/EC7 com casos independentes e rever por engenheiro.')

    return ReleaseAudit(
        'NÃO APTO — VALIDAÇÃO INCOMPLETA',
        f'{len(cases)} resultados; {len(selected)} casos distintos — não assegura abrangência do projeto',
        tuple(entries),
        sum(e.status != 'CONSISTENTE' for e in entries),
        sum(e.status == 'CONSISTENTE' for e in entries),
    )
