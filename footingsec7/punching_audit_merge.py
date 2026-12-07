"""Join SUPPORT partitions of the same complete reference envelope.

Each support is assessed against ALL ELU variants in a single partition. The
merge is not valid for case partitions, and never designs new steel by joining
independently selected reinforcement for one support.
"""
from collections import Counter
from .variant_coverage import compare_variant_ids
from .reference_lock import require_reference


def _key(row):return str(row['element']),str(row['node'])


def merge_support_partitions(parts):
    if not parts:raise ValueError('Sem partições de apoios.')
    base=parts[0];p=base['partition'];n=int(p['count']);all_elements=p['all_elements'];all_supports=p['all_supports']
    if n<1 or len(parts)!=n or len(set(all_elements))!=len(all_elements):raise ValueError('Partições incompletas ou cadastro inválido.')
    if sorted(x['partition']['index'] for x in parts)!=list(range(n)):raise ValueError('Índice de partição em falta ou duplicado.')
    all_keys=[_key(s) for s in all_supports]
    if len(set(all_keys))!=len(all_keys) or any(k[0] not in all_elements for k in all_keys):raise ValueError('Cadastro de apoios inválido.')
    identity_fields=('reference_version','reference_code_digest','input_sha256','projection_sha256','envelope_sha256','inventory','expected_elu')
    require_reference(base['reference_version'],base['reference_code_digest'])
    expected=[(x['case'],x['kind']) for x in base['inventory'] if x['kind']=='ELU'];expected_all=[(x['case'],x['kind']) for x in base['inventory']]
    if len(expected)!=base['expected_elu'] or not compare_variant_ids(expected_all,expected_all)['variant_identity_ok']:raise ValueError('Identidade das variantes inválida.')
    out={k:v for k,v in base.items() if k not in ('partition','support_coverage','proposals','cases','status')}
    rows={k:dict(case=k[0],kind=k[1],details=[],d_regions=[],checks=[],reinforced_checks=[]) for k in expected}
    coverage=[];proposals=[];seen=set()
    for part in sorted(parts,key=lambda x:x['partition']['index']):
        q=part['partition'];i=q['index']
        if any(part[k]!=base[k] for k in identity_fields) or q['count']!=n or q['all_elements']!=all_elements or q['all_supports']!=all_supports:raise ValueError('Origem/configuração/inventário de partições divergentes.')
        names=sorted(all_elements)[i::n]
        if q['selected_elements']!=names:raise ValueError('Partição de elementos diferente da planeada.')
        supports={_key(s) for s in all_supports if s['element'] in names}
        local_keys=[_key(s) for s in part['support_coverage']]
        if set(local_keys)!=supports or len(local_keys)!=len(supports) or seen&supports:raise ValueError('Cobertura de apoios incompleta ou sobreposta.')
        seen|=supports
        if not compare_variant_ids(expected,[(x['case'],x['kind']) for x in part['cases']])['variant_identity_ok']:raise ValueError('Partição sem todas as variantes ELU.')
        found=Counter()
        for c in part['cases']:
            keys=[_key(x) for x in c['details']]
            if len(set(keys))!=len(keys) or set(keys)-supports:raise ValueError('Detalhe de punçoamento repetido ou fora da partição.')
            found.update(keys)
            for k in ('d_regions','reinforced_checks'):
                if any(_key(x) not in supports for x in c[k]):raise ValueError('Registo resistente fora da partição.')
            if any(x['element'] not in names for x in c['checks']):raise ValueError('Comparação fora da partição.')
            for k in ('details','d_regions','checks','reinforced_checks'):rows[c['case'],c['kind']][k].extend(c[k])
        for s in part['support_coverage']:
            ref=next(x for x in all_supports if _key(x)==_key(s))
            if s['geometry']!=ref['geometry'] or s['found']!=found[_key(s)]:raise ValueError('Contagem/geometria de apoio divergente dos detalhes.')
        pp=[_key(x) for x in part['proposals']]
        if len(set(pp))!=len(pp) or set(pp)-supports:raise ValueError('Proposta repetida ou fora da partição.')
        for x in part['proposals']:
            if x['elu_evaluated']!=found[_key(x)] or x['elu_total']!=len(expected) or x['complete']!=(found[_key(x)]==len(expected)):raise ValueError('Cobertura da proposta divergente.')
        if set(pp)!={k for k in supports if found[k]>0}:raise ValueError('Proposta comum em falta para apoio avaliado.')
        coverage.extend(part['support_coverage']);proposals.extend(part['proposals'])
    if seen!=set(all_keys):raise ValueError('Faltam apoios no resultado reunido.')
    complete=sum(x['found']==len(expected) for x in coverage)
    return dict(out,status='PARTIÇÕES REUNIDAS — RESISTÊNCIA POR VALIDAR',partition_count=n,
                support_coverage=coverage,proposals=proposals,cases=list(rows.values()),
                all_supports_covered=True,all_elu_variants_covered=True,fully_evaluated_supports=complete,
                all_supports_with_evaluable_contours=complete==len(coverage))
