"""Cadastro único das fundações: associação de resultados e reutilização geométrica.

Não infere capacidade resistente nem valida um modelo a partir da sua representação.
"""
from __future__ import annotations
from dataclasses import asdict, replace
from datetime import datetime
import math
from typing import Any, Dict, Iterable, List, Mapping, Optional, Tuple

from .data import Geometry, validate_foundation_registry
from .strap import StrapModel


def unique_name(proposed: str, used: set[str]) -> str:
    base = (proposed or 'Sapata').strip()
    if base.casefold() not in used:
        used.add(base.casefold())
        return base
    n = 2
    while f'{base}_{n}'.casefold() in used:
        n += 1
    name = f'{base}_{n}'
    used.add(name.casefold())
    return name


def reconcile_isolated(
    entries: List[Dict[str, Any]],
    results: Mapping[str, Any],
    names: Optional[Mapping[str, str]] = None,
    source: str = 'calculo',
) -> Tuple[List[Dict[str, Any]], Dict[str, str]]:
    """Atualiza sapatas isoladas por ID de nó, sem duplicar nem tocar noutras tipologias.

    Os ``results`` são CalculationResult por nó. São usados somente os casos
    calculados com sucesso. O estado registado é HISTÓRICO, nunca aprovação
    automática de uma fundação que tenha sido editada depois.
    """
    entries = validate_foundation_registry(entries)
    mapping = dict(names or {})
    by_node = {}
    for i, item in enumerate(entries):
        if item['kind'] == 'isolated':
            node = item['nodes'][0]
            if node in by_node:
                raise ValueError(f'O nó {node} está repetido em duas sapatas isoladas. Resolva os duplicados no cadastro.')
            by_node[node] = i
    used = {e['name'].casefold() for e in entries}
    stamp = datetime.now().isoformat(timespec='seconds')
    for node, r in results.items():
        node = str(node)
        geo = asdict(r.project.geometry)
        if node in by_node:
            item = entries[by_node[node]]
            name = item['name']
            changed = item.get('geometry') != geo
            item['geometry'] = geo
            if changed:
                item.pop('calculation', None)
        else:
            name = unique_name(mapping.get(node) or r.project.foundation_name or f'S{node}', used)
            item = {'name': name, 'kind': 'isolated', 'nodes': [node], 'geometry': geo}
            entries.append(item)
            by_node[node] = len(entries)-1
        mapping[node] = name
        item['calculation'] = {
            'status': str(r.overall_status), 'source': source,
            'timestamp': stamp, 'scope': 'isolated',
            'note': 'Último cálculo; alterações posteriores exigem recalcular',
        }
    return validate_foundation_registry(entries), mapping


def _pad_registry_entry(entries: List[Dict[str, Any]], node: str):
    matches=[item for item in entries if item['kind']=='isolated' and item['nodes']==[str(node)] and isinstance(item.get('geometry'),dict)]
    if len(matches)>1:
        raise ValueError(f'Existem várias sapatas isoladas para o nó {node}.')
    return matches[0] if matches else None


def strap_from_existing_pads(model: StrapModel, entries: List[Dict[str, Any]], coords: Mapping[str,Dict[str,float]]) -> Tuple[StrapModel,List[str]]:
    """Preenche dimensões das sapatas associadas SEM assumir cálculo estrutural.

    As geometrias isoladas estão em X/Y globais e permanecem nesse referencial.
    A viga pode ter direção oblíqua independentemente das sapatas.
    """
    if model.node_edge not in coords or model.node_inner not in coords:
        raise ValueError('Coordenadas dos nós de bordo e interior necessárias.')
    a,b=coords[model.node_edge],coords[model.node_inner]
    dx=float(b['x'])-float(a['x']);dy=float(b['y'])-float(a['y'])
    L=math.hypot(dx,dy)
    if L<=.1:raise ValueError('Nós coincidentes ou demasiado próximos.')
    ux,uy=dx/L,dy/L
    kwargs=dict(model.to_dict())
    notes=[]
    for which,node in [('edge',model.node_edge),('inner',model.node_inner)]:
        item=_pad_registry_entry(entries,node)
        if not item:continue
        g=Geometry(**item['geometry'])
        # A fundação mantém exatamente a implantação em XY global (B, L, ex, ey).
        # Não substituir pela envolvente s/t — altera área e geometria real.
        kwargs['B_'+which]=g.B
        kwargs['L_'+which]=g.L
        kwargs['h_'+which]=g.h
        kwargs['pad_'+which+'_orientation']='original'
        kwargs['pad_'+which+'_original']=asdict(g)
        bx=g.bx
        ly=g.ly if g.column_shape=='rectangular' else g.bx
        kwargs['column_'+which+'_bx']=abs(ux)*bx+abs(uy)*ly
        kwargs['column_'+which+'_ly']=abs(uy)*bx+abs(ux)*ly
        notes.append(f'{item["name"]} (nó {node}): planta global original B={g.B:.3f} × L={g.L:.3f} m, '
                     f'eX={g.column_offset_x:.3f}, eY={g.column_offset_y:.3f} m preservados.')
        if min(abs(ux),abs(uy))>1e-5:
            notes.append('Viga oblíqua: a sapata mantém os seus eixos globais XY, NÃO acompanha a rotação da viga. '
                         'O cálculo longitudinal não verifica torção nem transferência espacial.')
        if item.get('calculation'):
            notes.append(f'{item["name"]}: último cálculo registado como {item["calculation"].get("status", "—")}; '
                         'a redistribuição pela viga exige recalcular o conjunto.')
    return StrapModel(**kwargs),notes


def invalidate_related(entries: List[Dict[str, Any]], nodes: Iterable[str]) -> None:
    """Não conserva status histórico quando a geometria associada mudou."""
    affected=set(map(str,nodes))
    for entry in entries:
        if affected.intersection(entry.get('nodes',[])):
            entry.pop('calculation',None)


def rename_registered_foundation(entries: List[Dict[str, Any]], index: int, new_name: str,
                                 names: Optional[Mapping[str,str]] = None) -> Tuple[List[Dict[str,Any]],Dict[str,str]]:
    """Renomeia uma entidade existente sem alterar sua geometria ou duplicar nós."""
    entries=validate_foundation_registry(entries)
    if index<0 or index>=len(entries):
        raise ValueError('A fundação selecionada não existe.')
    new_name=str(new_name).strip()
    old_name=entries[index]['name']
    if not new_name or len(new_name)>90 or any(ch in new_name for ch in '\r\n\t'):
        raise ValueError('A designação deve ter 1–90 caracteres, numa só linha.')
    if any(i!=index and e['name'].casefold()==new_name.casefold() for i,e in enumerate(entries)):
        raise ValueError('Já existe outra fundação com essa designação.')
    if entries[index]['kind']=='strap' and 'strap' in entries[index]:
        entries[index]['strap']['name']=new_name
    if entries[index]['kind']=='network' and 'network' in entries[index]:
        entries[index]['network']['name']=new_name
    if entries[index]['kind'] in ('combined','strip','core') and 'extended' in entries[index]:
        entries[index]['extended']['name']=new_name
    entries[index]['name']=new_name
    updated=dict(names or {})
    if entries[index]['kind']=='isolated':
        updated[entries[index]['nodes'][0]]=new_name
    return validate_foundation_registry(entries),updated



def associated_straps(entries: Iterable[Dict[str,Any]], node: str) -> List[Dict[str,Any]]:
    """Identifica os conjuntos com viga que contêm um nó, sem alterar o cadastro.

    Um elemento isolado associado é uma ALTERNATIVA de cálculo isolado,
    não uma verificação da mesma fundação dentro do conjunto.
    """
    n=str(node)
    return [item for item in entries
            if item.get('kind')=='strap' and n in [str(x) for x in item.get('nodes',[])]]
