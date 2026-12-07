"""Equilíbrio discreto de conjuntos de nós da placa, independente dos Gauss.

A fronteira é definida pela partição nodal dos elementos, não por um corte
contínuo na face da parede. Não constitui VEd, nem certificação EC2/EC7.
Sinais globais: Fz positivo para cima; momentos pela regra da mão direita.
"""
from __future__ import annotations
from math import hypot, isfinite
from dataclasses import asdict
from .core_plate_fem import CorePlateError, make_plate_mesh, project_signature


def _snapshot(p, result):
    if result.status != 'EXECUTADO — VERIFICAR':
        raise CorePlateError('Resultado MEF não executado; repita a análise.')
    if not result.project_signature or result.project_signature != project_signature(p):
        raise CorePlateError('Projeto alterado ou sem rastreabilidade; repita o MEF.')
    from .core_plate_fem import _case_rows
    kind,_ = _case_rows(p,result.case)
    if result.foundation != p.name or result.kind != kind:
        raise CorePlateError('Identificação de fundação/combinação incoerente.')
    if result.nodal_case != result.case:
        raise CorePlateError('Combinação das forças nodais incoerente; repita o MEF.')
    mesh = make_plate_mesh(p.B, p.L, result.nx, result.ny)
    if result.n_nodes != len(mesh.nodes) or result.n_shells != len(mesh.quads):
        raise CorePlateError('Dimensões da malha incoerentes.')
    if not result.nodal_actions or not result.shell_nodal_forces:
        raise CorePlateError('Resultado antigo sem forças nodais; repita o MEF.')
    if any(len(row) != 5 or not all(isfinite(v) for v in row) for row in result.nodal_actions):
        raise CorePlateError('Ações nodais inválidas.')
    actions = {row[0]: tuple(row[1:]) for row in result.nodal_actions}
    if len(actions) != len(result.nodal_actions) or set(actions) != {n.tag for n in mesh.nodes}:
        raise CorePlateError('IDs de ações nodais ausentes, repetidos ou inválidos.')
    try:
        forces = dict(result.shell_nodal_forces)
    except (ValueError, TypeError) as exc:
        raise CorePlateError('Formato das forças de elementos inválido.') from exc
    if len(forces) != len(result.shell_nodal_forces) or set(forces) != set(range(1, len(mesh.quads)+1)):
        raise CorePlateError('IDs de elementos ausentes, repetidos ou inválidos.')
    if any(len(v) != 24 or not all(isfinite(x) for x in v) for v in forces.values()):
        raise CorePlateError('Forças nodais ShellMITC4 inválidas.')
    return mesh, actions, forces


def _resultant(x, y, fz, mx, my, origin):
    return (fz, mx+(y-origin[1])*fz, my-(x-origin[0])*fz)


def audit_core_region(p, result, node_tags, *, name='Região nodal', origin=(0., 0.)):
    """Corpo livre discreto com TODAS as interfaces de um conjunto de nós.

    B = -sum(f_elemento) nos nós selecionados dos elementos atravessados.
    E = cargas aplicadas + reações do solo nos nós selecionados.
    Soma E+B deve fechar; elementos totalmente interiores têm resultante
    nula e são auditados separadamente. Também se verifica cada nó para
    detetar erros que se poderiam cancelar na soma regional.
    """
    mesh, actions, forces = _snapshot(p, result)
    return _audit(mesh, actions, forces, node_tags, name, origin)


def _audit(mesh, actions, forces, node_tags, name, origin):
    if len(origin) != 2 or not all(isfinite(v) for v in origin):
        raise CorePlateError('Origem dos momentos inválida.')
    ids = list(node_tags)
    if any(not isinstance(i, int) or isinstance(i, bool) for i in ids):
        raise CorePlateError('IDs de nós devem ser inteiros.')
    selected = set(ids)
    nodes = {n.tag: n for n in mesh.nodes}
    if not selected or len(selected) != len(ids) or not selected <= set(nodes):
        raise CorePlateError('Seleção de nós vazia, repetida ou fora da malha.')
    load = [0.]*3; soil = [0.]*3; boundary = [0.]*3; interior = [0.]*3
    scale = [0.]*3
    assembled = {i: [0.]*3 for i in selected}
    crossing = []; internal_ids = []; interface_contributions = []
    for i in sorted(selected):
        n = nodes[i]; N, mx, my, R = actions[i]
        l = _resultant(n.x, n.y, -N, mx, my, origin)
        r = _resultant(n.x, n.y, R, 0., 0., origin)
        for k in range(3):
            load[k] += l[k]; soil[k] += r[k]; scale[k] += abs(l[k])+abs(r[k])
    for eid, connectivity in enumerate(mesh.quads, 1):
        included = [tag in selected for tag in connectivity]
        if not any(included):
            continue
        is_internal = all(included)
        (internal_ids if is_internal else crossing).append(eid)
        contribution = [0.]*3
        for j, tag in enumerate(connectivity):
            if tag not in selected:
                continue
            v = forces[eid]; fz, mx, my = v[j*6+2], v[j*6+3], v[j*6+4]
            n = nodes[tag]
            rv = _resultant(n.x, n.y, fz, mx, my, origin)
            for k, value in enumerate((fz, mx, my)):
                assembled[tag][k] += value
            for k in range(3):
                if is_internal:
                    interior[k] += rv[k]
                else:
                    boundary[k] -= rv[k]
                    contribution[k] -= rv[k]
                    scale[k] += abs(rv[k])
        if not is_internal:
            interface_contributions.append({'element_id':eid,
                'selected_nodes':[i for i in connectivity if i in selected],
                'boundary_action':contribution})
    residual = [load[k]+soil[k]+boundary[k] for k in range(3)]
    tolerance = [1e-6+1e-8*v for v in scale]
    node_max = [0.]*3; node_bad = []
    for i in sorted(selected):
        N, mx, my, R = actions[i]
        ext = (-N+R, mx, my)
        res = [ext[k]-assembled[i][k] for k in range(3)]
        # Forces and couples have their own scales and units.
        limits = [1e-6+1e-8*v for v in (abs(N)+abs(R),abs(mx),abs(my))]
        if any(abs(v)>lim for v,lim in zip(res,limits)):
            node_bad.append({'node_id':i,'residual_Fz_Mx_My':res})
        for k in range(3):node_max[k] = max(node_max[k], abs(res[k]))
    closed = not node_bad and all(abs(residual[k])<=tolerance[k] and abs(interior[k])<=tolerance[k] for k in range(3))
    return {'name':name,'status':('EQUILÍBRIO DISCRETO FECHADO — VERIFICAR' if closed else 'RESÍDUO EXCESSIVO — REVER'),
        'numerically_closed':closed,'components':['Fz_kN','Mx_kNm','My_kNm'],
        'moment_origin_m':list(origin),'node_ids':sorted(selected),
        'nodal_tributary_area_m2':sum(nodes[i].area for i in selected),
        'applied':load,'soil':soil,'boundary':boundary,'residual':residual,
        'numerical_tolerance':tolerance,'interior_resisting_resultant':interior,
        'max_abs_nodal_residual':node_max,'unbalanced_nodes':node_bad,
        'crossing_element_ids':crossing,'internal_element_ids':internal_ids,
        'interface_contributions':interface_contributions,
        'notice':'Partição nodal: toda a fronteira contabilizada. Não é um corte físico nem VEd EC2.'}


def audit_core_regions(p, result):
    """Domínio, meias placas, quadrantes e partições pelos eixos das paredes."""
    mesh, actions, forces = _snapshot(p, result)
    all_ids = {n.tag for n in mesh.nodes}
    selections = [('Domínio completo',all_ids)]
    def pair(label, predicate):
        minus = {n.tag for n in mesh.nodes if predicate(n)}
        selections.extend([(label+' −',minus),(label+' +',all_ids-minus)])
    pair('X',lambda n:n.x<=1e-10)
    pair('Y',lambda n:n.y<=1e-10)
    for sx in (-1,1):
        for sy in (-1,1):
            ids={n.tag for n in mesh.nodes if (n.x<=1e-10)==(sx<0) and (n.y<=1e-10)==(sy<0)}
            selections.append((f'Quadrante X{sx:+d} Y{sy:+d}',ids))
    for i,w in enumerate(p.walls,1):
        length=hypot(w.x2-w.x1,w.y2-w.y1)
        nx=-(w.y2-w.y1)/length;ny=(w.x2-w.x1)/length
        pair(f'Parede {i} / {w.source_id} (eixo)',lambda n,nx=nx,ny=ny,w=w:
             nx*(n.x-w.x1)+ny*(n.y-w.y1)<=1e-10)
    reports=[]
    for name,ids in selections:
        if not ids:
            reports.append({'name':name,'status':'NÃO AVALIÁVEL — seleção vazia','numerically_closed':None,'node_ids':[]})
        else:
            reports.append(_audit(mesh,actions,forces,sorted(ids),name,(0.,0.)))
    return {'status':('RESÍDUOS EXCESSIVOS — REVER' if any(r['numerically_closed'] is False for r in reports)
                       else 'AUDITORIA DISCRETA — VERIFICAR'),
        'foundation':p.name,'case':result.case,'kind':result.kind,'mesh':[result.nx,result.ny],
        'project_signature':result.project_signature,'analysis_signature':result.analysis_signature,
        'node_geometry':[{'tag':n.tag,'x_m':n.x,'y_m':n.y,'tributary_area_m2':n.area} for n in mesh.nodes],
        'wall_geometry':[asdict(w) for w in p.walls],
        'regions':reports,
        'limitations':[
            'Auditoria do equilíbrio algébrico do mesmo modelo, independente da leitura de Gauss; não é benchmark externo.',
            'Partições nodais mudam com a malha. Não comparar estas resultantes como se fossem secções físicas fixas.',
            'Meias placas e quadrantes incluem todas as suas interfaces; não atribuir a resultante a um único corte de parede.',
            'Não verifica convergência local, corte EC2, punçoamento, regiões D, ancoragens ou GEO/ELS.']}
