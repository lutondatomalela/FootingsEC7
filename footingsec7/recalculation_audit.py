"""Auditoria não destrutiva antes de recalcular projetos FootingsEC7.

Não executa o dimensionamento e não classifica uma fundação como conforme EC7/EC2.
Fornece um identificador reproduzível do JSON de entrada e lista impedimentos
para a análise e documentação dos resultados de um recálculo posterior.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import shutil
from typing import Any

from .soil_limit import is_sls_limit, is_uls_limit, is_estimated_elu, estimated_elu_note
from .data import ProjectData, VERSION
from .inputs import parse_case_spec
from .project_export import list_exportable


def _parse_constant(text: str) -> None:
    raise ValueError(f'Valor JSON não finito ({text}).')


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _issue(issues: list[dict], code: str, severity: str, detail: str, foundation: str = '') -> None:
    issues.append(dict(code=code, severity=severity, foundation=foundation, detail=detail))


def audit_project_data(raw: dict[str, Any], *, input_name: str = '(em memória)',
                       input_sha256: str = '') -> dict[str, Any]:
    """Inspeciona um snapshot completo sem o modificar, mesmo quando contém histórico."""
    if not isinstance(raw, dict):
        raise ValueError('O projeto deve ser um objeto JSON.')
    project = ProjectData.from_dict(raw)
    issues: list[dict] = []
    registry = project.foundation_registry
    active_rows = [row for row in project.reaction_table.rows if row.active]
    by_node: dict[str, set[str]] = defaultdict(set)
    duplicates: Counter = Counter()
    for row in active_rows:
        duplicates[(row.node, row.case)] += 1
        by_node[str(row.node)].add(str(row.case))
        if not all(math.isfinite(v) for v in
                   (row.FX, row.FY, row.FZ, row.MX, row.MY, row.MZ)):
            _issue(issues, 'ACAO_NAO_FINITA', 'IMPEDIMENTO',
                   f'Nó {row.node}, caso {row.case}: ação não finita.')
    repeated = sorted((n, c, count) for (n, c), count in duplicates.items() if count > 1)
    if repeated:
        examples = ', '.join(f'{n}/{c} ({count}x)' for n, c, count in repeated[:10])
        _issue(issues, 'REACOES_DUPLICADAS', 'IMPEDIMENTO',
               f'{len(repeated)} pares nó/caso repetidos; exemplos: {examples}.')

    classes = {}
    specs = {
        'DA1_C1': project.reaction_table.c1_cases,
        'DA1_C2': project.reaction_table.c2_cases,
        'ELS_CAR': project.reaction_table.sls_cases,
        'ELS_FREQ': project.reaction_table.sls_frequent_cases,
        'ELS_QP': project.reaction_table.sls_quasi_permanent_cases,
    }
    available = set().union(*by_node.values()) if by_node else set()
    for group, spec in specs.items():
        try:
            cases = set(str(v) for v in parse_case_spec(spec)) if spec.strip() else set()
        except (ValueError, TypeError) as exc:
            _issue(issues, 'CLASSIFICACAO_INVALIDA', 'IMPEDIMENTO',
                   f'{group}: expressão de casos inválida: {exc}')
            cases = set()
        classes[group] = sorted(cases)
        missing = cases - available
        if active_rows and missing:
            _issue(issues, 'COMBINACAO_AUSENTE', 'IMPEDIMENTO',
                   f'{group}: combinações classificadas sem ações importadas: '
                   + ', '.join(sorted(missing)[:12]))
    if project.reaction_table.ec7_mode == 'all_both':
        _issue(issues, 'DA1_APROXIMADA', 'AVISO',
               'ELU genéricas avaliadas em ambas as combinações: não equivale a '
               'ações corretamente geradas para DA1-C1/C2.')
    elif active_rows and not (classes['DA1_C1'] or classes['DA1_C2']):
        _issue(issues, 'DA1_SEM_COBERTURA', 'AVISO',
               'As combinações C1/C2 devem ser confirmadas conforme o modo EC7 selecionado.')
    if not project.reaction_table.da1_generation_reference.strip():
        _issue(issues, 'DA1_SEM_PROVENIENCIA', 'AVISO',
               'Falta referência documental à geração das combinações de ações.')
    if active_rows and not (classes['ELS_CAR'] or classes['ELS_FREQ'] or classes['ELS_QP']):
        _issue(issues, 'ELS_SEM_CLASSIFICACAO', 'AVISO',
               'Não existem combinações ELS identificadas na tabela de reações.')

    if is_sls_limit(project.soil):
        try: sigma = float(project.soil.sigma_adm_kpa)
        except (TypeError, ValueError): sigma = float('nan')
        if not math.isfinite(sigma) or sigma <= 0:
            _issue(issues, 'SOLO_SEM_RESISTENCIA', 'IMPEDIMENTO',
                   'σadm não definido/positivo. GEO não pode ser aprovado.')
        elif not project.soil.sigma_adm_source.strip():
            _issue(issues, 'SOLO_SEM_FONTE', 'AVISO',
                   'σadm tem valor, mas não tem fonte geotécnica documentada.')
        if is_estimated_elu(project.soil):
            try: _issue(issues,'SOLO_QRD_ESTIMADO','AVISO',estimated_elu_note(project.soil))
            except ValueError as exc: _issue(issues,'SOLO_QRD_ESTIMADO_INVALIDO','IMPEDIMENTO',str(exc))
        _issue(issues, 'SOLO_SIGMA_ADM', 'AVISO',
               'Modo σadm condicionado: não constitui, isoladamente, verificação integral EC7.')
    elif is_uls_limit(project.soil):
        if not math.isfinite(project.soil.q_rd_kpa) or project.soil.q_rd_kpa<=0:
            _issue(issues, 'SOLO_QRD_INVALIDO', 'IMPEDIMENTO', 'qRd ELU não positivo ou não finito.')
        if not project.soil.q_rd_source.strip():
            _issue(issues, 'SOLO_QRD_SEM_FONTE', 'IMPEDIMENTO', 'Sem referência documentada para qRd.')
        if project.soil.q_rd_scope not in ('C1','C2','both'):
            _issue(issues, 'SOLO_QRD_SEM_AMBITO', 'IMPEDIMENTO', 'Defina o âmbito DA1-C1/C2 de qRd.')
        _issue(issues, 'SOLO_QRD_CONDICIONADO', 'AVISO',
               'Verificação parcial de pressão ELU com qRd fornecido; ELS e restantes verificações GEO pendentes.')
    else:
        for label, value in [('φk', project.soil.phi_k_deg),
                             ('cu,k', project.soil.cu_k),
                             ('γ não saturado', project.soil.gamma_unsat)]:
            if isinstance(value, bool) or not math.isfinite(float(value)):
                _issue(issues, 'SOLO_PARAMETRO_INVALIDO', 'IMPEDIMENTO',
                       f'{label}: parâmetro não finito.')
        _issue(issues, 'SOLO_VALIDACAO_EXTERNAMENTE', 'AVISO',
               'O programa não consegue demonstrar a proveniência dos parâmetros '
               'do terreno nem a sua adequação sem estudo geotécnico.')

    if not project.layers:
        _issue(issues, 'ELS_SEM_CAMADAS', 'AVISO',
               'Sem camadas declaradas para avaliação dos assentamentos.')

    used_nodes = set()
    linear_node_ids = {str(row.get('node')) for row in
                       project.linear_actions.get('rows', []) if isinstance(row, dict)}
    for entry in registry:
        name, kind = entry['name'], entry['kind']
        nodes = set(entry['nodes'])
        used_nodes.update(nodes)
        if not nodes.intersection(by_node) and not nodes.intersection(linear_node_ids):
            _issue(issues, 'FUNDAÇÃO_SEM_ACOES', 'AVISO',
                   'Não foram encontradas ações importadas para os nós associados.', name)
        if kind in ('strip', 'core'):
            ecc = entry.get('wall_axis_eccentricity')
            if ecc:
                dx, dy = float(ecc['dx_m']), float(ecc['dy_m'])
                if abs(dx) + abs(dy) > 1e-9 and not ecc['confirmed']:
                    _issue(issues, 'EXCENTRICIDADE_POR_CONFIRMAR', 'IMPEDIMENTO',
                           f'Excentricidade ({dx:.3f}, {dy:.3f}) m sem confirmação.', name)
                if ecc.get('actions_reference') == 'unverified':
                    _issue(issues, 'REFERENCIAL_DE_ACOES_PENDENTE', 'AVISO',
                           'O referencial dos momentos importados não foi confirmado.', name)
            elif entry.get('linear_paths'):
                _issue(issues, 'PAREDE_SEM_AUDITORIA_EXCENTRICIDADE', 'AVISO',
                       'Polilinhas físicas guardadas; confirmar offset nó–parede na GUI.', name)
        if kind == 'network':
            _issue(issues, 'REDE_EC2_EC7_PENDENTE', 'AVISO',
                   'Modelo OpenSeesPy não substitui verificações GEO/STR/ELS e regiões D.', name)
        if kind == 'strap':
            _issue(issues, 'VIGA_EQ_PRE_ANALISE', 'AVISO',
                   'Pré-análise do conjunto não representa qualificação EC2/EC7 integral.', name)
    missing_coords = sorted(n for n in used_nodes if n not in project.node_coordinates)
    if missing_coords:
        _issue(issues, 'COORDENADAS_A_CONFIRMAR', 'AVISO',
               f'{len(missing_coords)} nós do cadastro sem coordenadas globais; '
               'exemplos: '+', '.join(missing_coords[:15]))

    # A regra de exportação não pode ignorar alterações na excentricidade ou
    # nas reações lineares. O estado legado sem assinatura é explicitado.
    export_states = []
    for row in list_exportable(project):
        export_states.append({key: row[key] for key in
                              ('name', 'kind', 'nodes', 'last_status', 'eligibility', 'context')})
    changed = [r['name'] for r in export_states if r['eligibility'] == 'DADOS ALTERADOS']
    if changed:
        _issue(issues, 'RESULTADOS_DESATUALIZADOS', 'AVISO',
               f'{len(changed)} fundações com assinatura diferente da última '
               'execução; recalcular antes de exportar.')
    unsigned = [r['name'] for r in export_states
                if 'SEM ASSINATURA' in r['eligibility']]
    if unsigned:
        _issue(issues, 'HISTORICO_SEM_HASH', 'AVISO',
               f'{len(unsigned)} fundações com estado histórico sem assinatura verificável.')

    counts = Counter(e['kind'] for e in registry)
    hard = sum(i['severity'] == 'IMPEDIMENTO' for i in issues)
    result = {
        'audit_version': VERSION, 'input_file': input_name,
        'input_sha256': input_sha256,
        'project_name': project.project_name,
        'timestamp_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'status': 'IMPEDIMENTOS DE ENTRADA' if hard else 'PRONTO PARA RECÁLCULO CONTROLADO — NÃO APROVAÇÃO EC7/EC2',
        'summary': {
            'foundation_count': len(registry), 'by_type': dict(sorted(counts.items())),
            'active_reaction_rows': len(active_rows),
            'reaction_nodes': len(by_node), 'reaction_cases': len(available),
            'linear_reaction_rows': len(project.linear_actions.get('rows', [])),
            'coordinate_nodes': len(project.node_coordinates),
            'soil_mode': project.soil.geotechnical_input_mode,
            'ec7_mode': project.reaction_table.ec7_mode,
            'workspace_revision': (raw.get('_footings_workspace') or {}).get('revision'),
            'historical_results_changed': len(changed),
            'blockers': hard, 'warnings': len(issues)-hard,
            'cases_by_class': classes,
        },
        'issues': issues, 'foundation_status': export_states,
        'scope': 'Auditoria de dados/versão. Não executa FE, dimensionamento EC7/EC2 ou cálculo das armaduras.',
    }
    return result


def audit_project_file(path: str | Path) -> dict[str, Any]:
    source = Path(path)
    with source.open('r', encoding='utf-8-sig') as stream:
        raw = json.load(stream, parse_constant=_parse_constant)
    return audit_project_data(raw, input_name=source.name,
                              input_sha256=_sha256_file(source))


def render_audit_markdown(report: dict) -> str:
    summary = report['summary']
    counts = ', '.join(f'{key}: {value}' for key, value in summary['by_type'].items()) or 'sem cadastro'
    rows = [
        '# FootingsEC7 — Auditoria de entrada antes do recálculo',
        '', f"**Projeto:** {report['project_name']}",
        f"**Ficheiro:** `{report['input_file']}`",
        f"**SHA-256 do JSON original:** `{report['input_sha256']}`",
        f"**Versão do programa:** {report['audit_version']}",
        f"**Resultado:** {report['status']}", '',
        f"Cadastro: **{summary['foundation_count']}** fundações ({counts}).",
        f"Reações nodais ativas: **{summary['active_reaction_rows']}**, "
        f"em {summary['reaction_nodes']} nós; "
        f"reações lineares: **{summary['linear_reaction_rows']}**.",
        f"Impedimentos de entrada: **{summary['blockers']}**; "
        f"avisos: **{summary['warnings']}**.", '',
        '## Impedimentos e advertências', '',
    ]
    if not report['issues']:
        rows.append('Nenhuma advertência detetada na auditoria estática.')
    else:
        for item in report['issues']:
            prefix = f"{item['foundation']}: " if item['foundation'] else ''
            rows.append(f"- **{item['severity']} — {item['code']}:** {prefix}{item['detail']}")
    rows.extend(['', '## Procedimento de recálculo e discussão', '',
        '1. Preserve o ficheiro original; confirme a sua impressão digital SHA-256.',
        '2. Abra uma cópia do projeto na interface FootingsEC7; confirme as excentricidades físicas e o referencial dos momentos.',
        '3. Confirme os parâmetros geotécnicos, as classes de ações, o nível freático e os critérios de assentamento.',
        '4. Recalcule separadamente os elementos e conjuntos; não considere «VERIFICAR» como «OK».',
        '5. Exporte o projeto completo em ZIP e guarde também o JSON atualizado.',
        '6. Para auditoria posterior, forneça JSON atualizado, ZIP de resultados e este relatório.',
        '', '**Nota:** a presente auditoria não comprova a qualificação das regiões D nem a conformidade EC7/EC2.', ''])
    return '\n'.join(rows)


def write_audit_files(path: str | Path, directory: str | Path, *,
                      copy_input: bool = False) -> tuple[dict[str, Any], tuple[Path, ...]]:
    source = Path(path)
    report = audit_project_file(source)
    dest = Path(directory)
    dest.mkdir(parents=True, exist_ok=True)
    output_json = dest / '00_AUDITORIA_ENTRADA.json'
    output_md = dest / '00_AUDITORIA_ENTRADA.md'
    for path_out, content in (
        (output_json, json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)+'\n'),
        (output_md, render_audit_markdown(report))):
        path_out.write_text(content, encoding='utf-8')
    outputs = [output_json, output_md]
    if copy_input:
        # A cópia tem sempre nome diferente: não substitui o original.
        backup = dest / ('BACKUP_ENTRADA_' + source.stem + '_' + report['input_sha256'][:12] + source.suffix)
        if backup.resolve() == source.resolve():
            raise ValueError('Backup não pode substituir o ficheiro original.')
        if not backup.exists():
            shutil.copy2(source, backup)
        if _sha256_file(backup) != report['input_sha256']:
            backup.unlink(missing_ok=True)
            raise IOError('Cópia de segurança com assinatura diferente da origem.')
        outputs.append(backup)
    return report, tuple(outputs)
