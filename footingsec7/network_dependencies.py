"""Dependências auditáveis entre fundações e conjuntos 3D.

Nenhuma união de conjuntos alternativos é presumida: a conectividade é
considerada somente no interior da configuração seleccionada.
"""
from __future__ import annotations

import hashlib
import json
from typing import Any, Iterable, Mapping

FOUNDATION_KINDS = frozenset(('isolated', 'combined', 'strip', 'core'))


def member_names(item: Mapping[str, Any]) -> tuple[str, ...]:
    """Fundações constituintes; não usar apenas ``entry['nodes']`` de rede."""
    if item.get('kind') == 'network':
        return tuple(str(member.get('name', '')) for member in
                     item.get('network', {}).get('members', []) if member.get('name'))
    return ()


def associated_assemblies(entries: Iterable[dict], name: str) -> list[dict]:
    """Redes 3D e vigas legadas que contêm a fundação, por *nome*.

    A função não infere ligações a partir de proximidade geométrica.
    """
    registry = list(entries)
    current = next((e for e in registry if e.get('name') == name), None)
    if current is None or current.get('kind') not in FOUNDATION_KINDS:
        return []
    ids = set(map(str, current.get('nodes', [])))
    found = []
    for item in registry:
        if item.get('kind') == 'network' and name in member_names(item):
            found.append(item)
        elif item.get('kind') == 'strap' and ids.intersection(map(str, item.get('nodes', []))):
            found.append(item)
    return found


def network_components(network: Mapping[str, Any]) -> list[tuple[str, ...]]:
    """Componentes verdadeiramente ligadas pelas vigas declaradas.

    Fundações apenas enumeradas não passam a ser um conjunto mecânico.
    """
    members = [str(x['name']) for x in network.get('members', [])]
    adj = {n: set() for n in members}
    for b in network.get('beams', []):
        a = str(b.get('start', b.get('start_foundation', '')))
        z = str(b.get('end', b.get('end_foundation', '')))
        # O formato de entrada 1.74.x usa start/end, o formato do editor
        # usa start_foundation/end_foundation antes de resolver os extremos.
        if a in adj and z in adj and a != z:
            adj[a].add(z)
            adj[z].add(a)
    for a,z in network.get('continuity_pairs',[]):
        if a in adj and z in adj and a!=z:adj[a].add(z);adj[z].add(a)
    for group in network.get('merged_plate_groups',[]):
        for a,z in zip(group,group[1:]):
            if a in adj and z in adj and a!=z:adj[a].add(z);adj[z].add(a)
    seen = set()
    groups = []
    for root in members:
        if root in seen:
            continue
        pending = [root]
        seen.add(root)
        group = []
        while pending:
            node = pending.pop()
            group.append(node)
            for child in sorted(adj[node]):
                if child not in seen:
                    seen.add(child)
                    pending.append(child)
        groups.append(tuple(sorted(group)))
    return groups


def source_signature(member: Mapping[str, Any], coordinates: Mapping[str, Any] | None = None) -> str:
    """Assinatura de geometria e implantação de origem, sem estados históricos.

    Não iguala a geometria editável da rede à geometria de origem: o
    projectista pode optar expressamente por implantação diferente.
    """
    coordinates = coordinates or {}
    ids = list(map(str, member.get('nodes', [])))
    payload = {key: member.get(key) for key in
               ('name', 'kind', 'nodes', 'geometry', 'extended', 'placement', 'linear_paths')}
    payload['coordinates'] = {n: coordinates.get(n) for n in sorted(ids)}
    raw = json.dumps(payload, sort_keys=True, ensure_ascii=False,
                     separators=(',', ':'), default=str).encode('utf-8')
    return hashlib.sha256(raw).hexdigest()


def sign_network_sources(config: dict, registry: Iterable[dict], coordinates: Mapping[str, Any] | None = None) -> dict:
    """Só utilizar quando o utilizador guarda/confirma a rede no editor."""
    byname = {e['name']: e for e in registry if e.get('kind') in FOUNDATION_KINDS}
    names = [str(m['name']) for m in config.get('members', [])]
    missing = [n for n in names if n not in byname]
    if missing:
        raise ValueError('Fundações não existentes: ' + ', '.join(missing))
    result = dict(config)
    result['member_source_signatures'] = {
        n: source_signature(byname[n], coordinates) for n in names}
    result['source_signature_schema'] = 1
    # Os extremos de vigas podem ser IDs que NÃO constam dos nós de origem da
    # parede (ex.: ligações por localização geométrica). Detectar também
    # alterações nas respectivas coordenadas importadas.
    endpoint_ids = sorted({str(b.get(field)) for b in result.get('beams', [])
                           for field in ('start_node', 'end_node')
                           if b.get(field) and str(b[field]).strip().upper() not in ('CENTRO','CENTER')
                           and not str(b[field]).strip().upper().startswith('XY(')})
    endpoint_ids=sorted(set(endpoint_ids) | {
        str(row.get('node','')) for row in result.get('supplemental_nodal_loads', [])
        if str(row.get('node','')).strip()})
    result['beam_endpoint_source_signatures'] = {
        node: hashlib.sha256(json.dumps((coordinates or {}).get(node),sort_keys=True,
            default=str).encode('utf-8')).hexdigest() for node in endpoint_ids}
    return result


def network_source_issues(config: Mapping[str, Any], registry: Iterable[dict],
                          coordinates: Mapping[str, Any] | None = None) -> list[str]:
    """Garante confirmação humana de redes antigas e geometrias alteradas."""
    byname = {e['name']: e for e in registry if e.get('kind') in FOUNDATION_KINDS}
    recorded = config.get('member_source_signatures')
    if not isinstance(recorded, dict) or not recorded:
        return ['Rede antiga sem assinatura de geometria: abrir no editor, confirmar a implantação e guardar.']
    issues = []
    for n in (str(m['name']) for m in config.get('members', [])):
        if n not in byname:
            issues.append(f'{n}: fundação já não existe no cadastro.')
        elif n not in recorded or source_signature(byname[n], coordinates) != recorded[n]:
            issues.append(f'{n}: geometria/implantação da fundação alterada após guardar a rede.')
    if set(recorded) - {str(m['name']) for m in config.get('members', [])}:
        issues.append('A lista de fundações da rede mudou após a última confirmação.')
    for node, signature in config.get('beam_endpoint_source_signatures', {}).items():
        current = hashlib.sha256(json.dumps((coordinates or {}).get(node),sort_keys=True,
            default=str).encode('utf-8')).hexdigest()
        if current != signature:
            issues.append(f'Nó extremo {node}: coordenadas alteradas após guardar a rede.')
    return issues


def invalidate_dependent_assemblies(entries: list[dict], foundation_name: str) -> list[str]:
    """Remove resultados históricos de todas as redes/straps dependentes."""
    linked = associated_assemblies(entries, foundation_name)
    for item in linked:
        item.pop('calculation', None)
    return [e['name'] for e in linked]


def rename_network_member_references(entries: list[dict], old: str, new: str) -> list[str]:
    """Renomeação atómica das referências internas, sem tocar na geometria."""
    touched = []
    for item in entries:
        if item.get('kind') != 'network':
            continue
        cfg = item.get('network', {})
        if old not in member_names(item):
            continue
        for m in cfg.get('members', []):
            if m.get('name') == old:
                m['name'] = new
        for row in cfg.get('supplemental_nodal_loads', []):
            if row.get('foundation') == old:
                row['foundation'] = new
        for b in cfg.get('beams', []):
            for field in ('start', 'end', 'start_foundation', 'end_foundation'):
                if b.get(field) == old:
                    b[field] = new
        for group in cfg.get('merged_plate_groups', []):
            if not isinstance(group,list):
                continue
            for i,name in enumerate(group):
                if name==old:group[i]=new
        for pair in cfg.get('continuity_pairs',[]):
            if isinstance(pair,list):
                for i,n in enumerate(pair):
                    if n==old:pair[i]=new
        per=(cfg.get('friction_contact') or {}).get('by_pad',{})
        if old in per:per[new]=per.pop(old)
        estimates=cfg.get('ks_estimates',{})
        if old in estimates:estimates[new]=estimates.pop(old)
        sig = cfg.get('member_source_signatures')
        if isinstance(sig, dict) and old in sig:
            sig[new] = sig.pop(old)
        item.pop('calculation', None)
        touched.append(item['name'])
    return touched


def compose_networks(configurations: Iterable[Mapping[str, Any]], new_name: str) -> dict:
    """Prepara uma ÚNICA rede de várias vigas, mediante pedido explícito.

    Não combina resultados já calculados. A sapata comum, as suas acções e
    as suas molas são criadas uma só vez no novo MEF. Configurações com dados
    divergentes são bloqueadas, em vez de escolher parâmetros arbitrários.
    """
    import copy
    parts=list(configurations)
    name=str(new_name).strip()
    if len(parts)<2 or not name:
        raise ValueError('Indique pelo menos duas redes e um nome não vazio.')
    keys=('analysis_engine','spatial_load_mode','mesh_nx','mesh_ny',
          'self_weight_factor',
          'embedded_beam_names')
    defaults={'analysis_engine':'reduced','spatial_load_mode':'concentrated',
              'mesh_nx':8,'mesh_ny':4,'self_weight_factor':1.,
              'friction_contact':None,'recover_plate_sections':False,'merged_plate_groups':[],
              'embedded_beam_names':[]}
    first=parts[0]
    if first.get('analysis_engine')!='opensees3d':
        raise ValueError('Só podem ser consolidadas redes OpenSeesPy 3D.')
    for other in parts[1:]:
        for key in keys:
            if other.get(key,defaults[key])!=first.get(key,defaults[key]):
                raise ValueError('Redes com parâmetros incompatíveis em '+key+
                                 '; harmonize-os antes de consolidar.')
    from .network_opensees3d import NetworkFriction3D
    contacts=[cfg.get('friction_contact') for cfg in parts]
    friction=copy.deepcopy(contacts[0])
    if any(c!=contacts[0] for c in contacts):
        if any(c is None for c in contacts):raise ValueError('Redes com parâmetros incompatíveis em friction_contact.')
        per={}
        from dataclasses import asdict
        from .interface_estimate import PREFIX
        from math import isclose
        import re
        def compatible(a,b):
            if a==b:return True
            if not all(isclose(a[k],b[k],rel_tol=1e-9,abs_tol=1e-9) for k in ('mu','kt_kN_m3')):return False
            # Only merge mechanically equivalent generated estimates, not
            # conflicting manual references. Keep both origins for traceability.
            if not all(v['reference'].startswith(PREFIX) for v in (a,b)):return False
            keys=('phi_cv,k','delta/phi_cv','nu_solo','ks')
            for k in keys:
                x,y=[re.search(re.escape(k)+r'=([0-9.eE+\-]+)',v['reference']) for v in (a,b)]
                if not x or not y or not isclose(float(x[1]),float(y[1]),rel_tol=1e-9,abs_tol=1e-9):return False
            return True
        for cfg,c in zip(parts,contacts):
            f=NetworkFriction3D(**c);f.validate()
            for m in cfg.get('members',[]):
                n=m['name'];rec=asdict(f.for_pad(n));rec.pop('by_pad',None)
                if n in per:
                    if not compatible(per[n],rec):raise ValueError(f'{n}: contacto tangencial divergente entre ligações (friction_contact).')
                    for ref in rec['reference'].split(' | Referência adicional: '):
                        if ref not in per[n]['reference'].split(' | Referência adicional: '):per[n]['reference']+=' | Referência adicional: '+ref
                else:per[n]=rec
        first_record=next(iter(per.values()))
        if all(compatible(first_record,r) for r in per.values()):
            friction=copy.deepcopy(first_record)
            for r in per.values():
                for ref in r['reference'].split(' | Referência adicional: '):
                    if ref not in friction['reference'].split(' | Referência adicional: '):friction['reference']+=' | Referência adicional: '+ref
        else:friction={**first_record,'reference':'Parâmetros por sapata — consultar estimativas individuais.','by_pad':per}
    union_groups=[]
    for cfg in parts:
        for group in cfg.get('merged_plate_groups',[]):
            if group not in union_groups:union_groups.append(copy.deepcopy(group))
    # Merge overlapping declared groups transitively; preserve explicit unions only.
    changed=True
    while changed:
        changed=False
        for i,a in enumerate(union_groups):
            for j in range(i+1,len(union_groups)):
                if set(a)&set(union_groups[j]):
                    union_groups[i]=list(dict.fromkeys(a+union_groups.pop(j)));changed=True;break
            if changed:break
    members={}
    beams=[]
    ids=set()
    extra_nodes={}
    seams={}
    for cfg in parts:
        for pair in cfg.get('continuity_pairs', []):
            if not isinstance(pair,(list,tuple)) or len(pair)!=2:
                raise ValueError('Continuidade física com par inválido.')
            key=frozenset(str(v).strip() for v in pair)
            if len(key)!=2:raise ValueError('Continuidade física de fundação consigo própria.')
            seams[key]=list(sorted(key))
    for cfg in parts:
        for row in cfg.get('supplemental_nodal_loads', []):
            node=str(row.get('node',''))
            if node in extra_nodes and row != extra_nodes[node]:
                raise ValueError(f'Pilar {node}: associação complementar divergente entre redes.')
            extra_nodes[node]=copy.deepcopy(row)
    for cfg in parts:
        for member in cfg.get('members', []):
            n=str(member['name'])
            if n in members and member != members[n]:
                raise ValueError(f'{n}: geometria ou propriedades diferentes nas redes de origem.')
            members.setdefault(n,copy.deepcopy(member))
        for beam in cfg.get('beams', []):
            identity=(str(beam.get('name','')),
                      str(beam.get('start','')),str(beam.get('end','')),
                      str(beam.get('start_node','')),str(beam.get('end_node','')))
            if identity in ids:
                raise ValueError('Viga duplicada entre redes de origem: '+str(identity))
            ids.add(identity)
            beams.append(copy.deepcopy(beam))
    result={key:copy.deepcopy(first.get(key,defaults[key])) for key in keys}
    result['friction_contact']=friction
    result['merged_plate_groups']=union_groups
    estimates={}
    for cfg in parts:
        for n,rec in cfg.get("ks_estimates",{}).items():
            if n in estimates and estimates[n]!=rec:raise ValueError(f"{n}: estimativas de ks divergentes.")
            estimates[n]=copy.deepcopy(rec)
    if estimates:result["ks_estimates"]=estimates
    result.update(name=name,members=list(members.values()),beams=beams,
                  supplemental_nodal_loads=list(extra_nodes.values()),
                  continuity_pairs=list(seams.values()))
    # A recuperação opcional de esforços não modifica a rigidez ou as acções.
    # Se alguma rede a exige, preservá-la no conjunto consolidado.
    result['recover_plate_sections'] = any(
        bool(cfg.get('recover_plate_sections', False)) for cfg in parts)
    if len(network_components(result)) != 1:
        raise ValueError('Os conjuntos escolhidos não partilham um percurso de vigas físico.')
    if len(members)>20:
        raise ValueError('Limite experimental de 20 fundações por conjunto excedido.')
    return result
