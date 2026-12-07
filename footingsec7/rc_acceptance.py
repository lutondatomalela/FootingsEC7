"""Contrato de âmbito e ensaios de aceitação da candidata a lançamento.

É deliberadamente independente do selo 'OK' de verificações isoladas.
O contrato nunca transforma o sucesso do solver ou dos testes numa aprovação EC2/EC7.
O código não inventa dados geotécnicos, combinações ou observações de Windows.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from hashlib import sha256
import html
import json
import platform
from pathlib import Path
from typing import Any

from .data import VERSION, ProjectData
from .strap import StrapModel, calculate_strap


PROFILE = 'ANALISE_E_PRE_DIMENSIONAMENTO'
REQUIREMENTS: tuple[tuple[str, str, str], ...] = (
    ('EC7 GEO', 'Verificação geotécnica completa com caracterização real e parâmetros de cálculo', 'BLOCKED'),
    ('EC7 ELS', 'Assentamentos e deformações: comparação independente e critérios de serviço documentados', 'BLOCKED'),
    ('DA1', 'Exportações A1/A2 independentes, auditadas por ação e situação de projeto', 'BLOCKED'),
    ('EC2 SAPATAS', 'Flexão, corte, punçoamento, ancoragens e disposições construtivas validados', 'BLOCKED'),
    ('EC2 VIGA', 'Interação N-M-V-T e estados limites de serviço validados', 'BLOCKED'),
    ('EC2 LIGAÇÕES', 'STM real 3D, zonas nodais, tirantes e ancoragens justificadas', 'BLOCKED'),
    ('BENCHMARK EXTERNO', 'Comparação mecânica independente e revisão técnica de todas as tipologias', 'NOT_TESTED'),
    ('MALHA', 'Convergência de secções físicas e regiões D para todos os casos relevantes', 'BLOCKED'),
    ('FORMATOS', 'Paridade quantitativa entre PDF, HTML e XLSX em casos de referência', 'NOT_TESTED'),
    ('WINDOWS', 'Ensaio de aceitação do executável Windows numa instalação limpa', 'NOT_TESTED'),
    ('TIPOLOGIAS', 'Matriz completa de testes de aceitação por sapata isolada, dupla, corrida, núcleo e conjunto', 'NOT_TESTED'),
)

SCOPE = (
    ('Sapata isolada', 'Importação, cálculo e verificações indicadas na memória, sujeitas à revisão técnica'),
    ('Sapata dupla', 'Análise e resultados condicionados por modelo; sem aprovação EC2 completa'),
    ('Sapata corrida', 'Análise por faixa nas hipóteses explícitas; sem aprovação EC2 completa'),
    ('Fundação de núcleo', 'Análise condicionada por modelo; sem aprovação EC2 completa'),
    ('Duas sapatas + viga', 'MEF 3D, contacto e pré-dimensionamento; sem aprovação GEO/STR completa'),
)

@dataclass(frozen=True)
class AcceptanceCheck:
    code: str
    status: str
    evidence: str

@dataclass(frozen=True)
class AcceptanceReport:
    software_version: str
    profile: str
    status: str
    project_sha256: str
    project_name: str
    foundation: str
    scope: tuple[tuple[str, str], ...]
    environment: dict
    checks: tuple[AcceptanceCheck, ...]
    runs: tuple[dict, ...]
    limitations: tuple[str, ...]

    def to_dict(self) -> dict:
        return asdict(self)


def _read_model(project: ProjectData) -> StrapModel:
    entries = [e for e in project.foundation_registry if e.get('kind') == 'strap']
    if len(entries) != 1:
        raise ValueError(f'Ensaio exige exatamente uma viga de equilíbrio; encontradas {len(entries)}.')
    return StrapModel.from_dict(entries[0]['strap'])


def evaluate_project(raw: bytes, *, cases: tuple[tuple[str,str], ...],
                     execute_solver: bool = True) -> AcceptanceReport:
    """Aceitação reproduzível, com entradas imutáveis e casos pedidos explicitamente.

    'PASS' prova apenas a execução de um controlo numérico, nunca segurança EC2/EC7.
    Falhas de execução são registadas e não contadas como aprovação. A execução
    sem solver é uma avaliação documental, não uma simulação implícita.
    """
    data = json.loads(raw.decode('utf-8'))
    project = ProjectData.from_dict(data)
    model = _read_model(project)
    sha = sha256(raw).hexdigest()
    checks = [AcceptanceCheck(code, status, requirement) for code, requirement, status in REQUIREMENTS]
    checks.append(AcceptanceCheck('MODELO', 'PASS' if model.ssi_engine.startswith('experimental_3d') else 'BLOCKED',
                   f'Motor selecionado: {model.ssi_engine}; sem certificação geotécnica.'))
    equal_height = abs(float(model.beam_h) - float(model.h_edge)) < 1e-9 and abs(float(model.beam_h)-float(model.h_inner)) < 1e-9
    checks.append(AcceptanceCheck('GEOMETRIA VIGA', 'PASS' if equal_height else 'CHECK',
                 f'Viga {model.beam_b:.3f} x {model.beam_h:.3f} m; '
                 f'sapatas h={model.h_edge:.3f}/{model.h_inner:.3f} m. '
                 'Coincidência de alturas não verifica resistência da ligação.'))
    generic_soil = any(x in str(model.contact_source).lower() for x in ('hipótes', 'hipotes', 'ensaio','didát','didat'))
    checks.append(AcceptanceCheck('SOLO DE PROJETO', 'BLOCKED' if generic_soil or not model.contact_source else 'NOT_VERIFIED',
                'Parâmetros hipotéticos; não autorizar projeto real.' if generic_soil else
                'Requer confirmação externa do relatório geotécnico e sensibilidade de ks/kt/μ.'))

    recorded=[]
    if len(set(cases))!=len(cases):
        raise ValueError('Combinações de ensaio duplicadas.')
    if execute_solver:
        if not cases:
            raise ValueError('Sem casos selecionados para ensaio numérico.')
        for case, combination in cases:
            record = {'case':case, 'combination':combination,
                      'status':'NOT_EXECUTED', 'solver_executed':False}
            try:
                result = calculate_strap(model, project, only_case=(case, combination))
                selected=[c for c in result.cases if str(c.case)==str(case) and str(c.combination)==combination]
                if len(selected) != 1:
                    record['error']='Não foi gerada exatamente uma combinação correspondente.'
                else:
                    c=selected[0]
                    fem=getattr(c,'opensees_3d',None)
                    executed=bool(fem and fem.executed)
                    record.update(status='EXECUTED' if executed else 'NOT_EXECUTED',
                        solver_executed=executed,
                        foundation_status=str(result.status),
                        global_gate=str(result.release_audit.status),
                        geo_screen_only=True)
                    if executed:
                        # Conferir equilíbrio das seis resultantes antes de contar um ensaio como utilizável.
                        forces=tuple(float(x) for x in fem.global_force_error_kN)
                        moments=tuple(float(x) for x in fem.global_moment_error_kNm)
                        from math import isfinite
                        total=abs(float(c.R_edge))+abs(float(c.R_inner))
                        length=max(float(model.B_edge),float(model.L_edge),
                                   float(model.B_inner),float(model.L_inner),1.0)
                        valid_balance=(len(forces)==len(moments)==3 and
                            all(isfinite(x) for x in forces+moments) and
                            max(map(abs,forces))<=max(.05,.002*total) and
                            max(map(abs,moments))<=max(.05,.002*total*length))
                        record['numerical_balance_consistent']=valid_balance
                        if not valid_balance:
                            record['status']='NUMERIC_ISSUE'
                        record.update(mesh_shells=int(fem.mesh_shells),
                                      max_pressure_edge_kpa=float(fem.max_pressure_edge_kpa),
                                      max_pressure_inner_kpa=float(fem.max_pressure_inner_kpa),
                                      global_force_error_kN=list(fem.global_force_error_kN),
                                      global_moment_error_kNm=list(fem.global_moment_error_kNm))
                        if str(result.status).upper()=='OK' or 'NÃO APTO' not in result.release_audit.status:
                            record['status']='UNSAFE_APPROVAL'
            except Exception as exc:
                record['status']='ERROR'
                record['error']=f'{type(exc).__name__}: {str(exc)[:400]}'
            recorded.append(record)
        all_executed=bool(recorded) and all(x['status']=='EXECUTED' for x in recorded)
        checks.append(AcceptanceCheck('CASOS OPENSees', 'PASS' if all_executed else 'BLOCKED',
                     f'{sum(x["status"]=="EXECUTED" for x in recorded)}/{len(recorded)} casos executados; '
                     'convergência numérica não é aprovação EC2/EC7.'))
    else:
        checks.append(AcceptanceCheck('CASOS OPENSees', 'NOT_TESTED',
                       'Modo documental: OpenSeesPy não executado nesta auditoria.'))
    # Os requisitos críticos de engenharia NÃO podem ser removidos por sucesso numérico.
    return AcceptanceReport(VERSION, PROFILE, 'NÃO QUALIFICADO PARA RC — VALIDAÇÃO INCOMPLETA',
        sha, str(project.project_name), str(model.name), SCOPE,
        {'python':platform.python_version(), 'platform':platform.platform(),
         'opensees': _opensees_version() if execute_solver else 'NÃO TESTADO'},
        tuple(checks), tuple(recorded),
        ('Âmbito limitado: análise e pré-dimensionamento, sujeito a revisão por engenheiro.',
         'Proibido interpretar convergência numérica como aprovação EC2/EC7.',
         'Não foram declarados concluídos ensaios Windows, benchmarks externos ou paridade de relatórios.',
         'Apenas as combinações expressamente solicitadas constam desta execução.'))


def _opensees_version() -> str:
    try:
        import openseespy.opensees as ops
        return str(ops.version())
    except (ImportError, RuntimeError, OSError):
        return 'INDISPONÍVEL'


def to_html(report: AcceptanceReport) -> str:
    e=html.escape
    rows=''.join('<tr><td>'+e(c.code)+'</td><td>'+e(c.status)+'</td><td>'+e(c.evidence)+'</td></tr>' for c in report.checks)
    experiments=''.join('<tr><td>'+e(str(r['case']))+'</td><td>'+e(str(r['combination']))+'</td><td>'+e(r['status'])+'</td><td>'+e(str(r.get('max_pressure_edge_kpa','—')))+'</td><td>'+e(str(r.get('max_pressure_inner_kpa','—')))+'</td></tr>' for r in report.runs)
    return ('<!doctype html><html lang="pt"><head><meta charset="utf-8">'
      '<title>FootingsEC7 — qualificação para RC</title><style>'
      'body{font:12px "Courier New",monospace;color:#1c2c38;max-width:1250px;margin:32px auto;line-height:1.55}'
      'h1{font-size:22px}h2{font-size:15px;margin-top:30px}p{max-width:105ch}'
      'table{border-collapse:collapse;width:100%}th,td{border:1px solid #cfd9e0;padding:8px;text-align:left}'
      'th{background:#e9eff4}.warning{border-left:4px solid #a65a25;background:#faf4ec;padding:14px}'
      '@media print{body{margin:14px;font-size:10px}}</style></head><body>'
      '<h1>FootingsEC7 — Qualificação para Release Candidate</h1>'
      '<div class="warning"><b>'+e(report.status)+'</b><p>O cálculo é experimental. '
      'Nenhuma aprovação global EC2/EC7 foi emitida.</p></div>'
      '<p><b>Versão:</b> '+e(report.software_version)+' · <b>Fundação:</b> '+e(report.foundation)+'</p>'
      '<p><b>SHA-256 da entrada:</b> '+e(report.project_sha256)+'</p>'
      '<h2>Âmbito proposto (limitado)</h2><table><tr><th>Tipologia</th><th>Âmbito</th></tr>'+
      ''.join('<tr><td>'+e(n)+'</td><td>'+e(d)+'</td></tr>' for n,d in report.scope)+'</table>'
      '<h2>Critérios de aceitação</h2><table><tr><th>Área</th><th>Estado</th><th>Evidência / requisito</th></tr>'+rows+'</table>'
      '<h2>Casos executados nesta sessão</h2><table><tr><th>Caso</th><th>Família</th><th>Execução</th><th>qmax bordo (kPa)</th><th>qmax interior (kPa)</th></tr>'+experiments+'</table>'
      '<h2>Limitações</h2><p>'+e(' · '.join(report.limitations))+'</p>'
      '<p><b>Ambiente:</b> '+e(json.dumps(report.environment,ensure_ascii=False))+'</p></body></html>')
