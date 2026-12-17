"""Identity-based coverage; no repeated numerical case can replace a missing one."""
from collections import Counter


def compare_variant_ids(requested, actual):
    wanted=Counter(requested);got=Counter(actual)
    missing=sorted((wanted-got).elements());extra=sorted((got-wanted).elements())
    return dict(variant_identity_ok=bool(wanted) and not missing and not extra and all(v==1 for v in wanted.values()),missing_variant_ids=missing,unexpected_variant_ids=extra)


def result_inventory(result):
    """Independent cross-check of the archived expected/requested IDs and actual rows.

    This is numerical coverage, not normative verification. Legacy objects without
    an identity inventory retain diagnostic results, never a claim of full coverage.
    """
    cov=getattr(result,'mesh_audit',{}).get('coverage',{})
    actual=[(c.case,c.kind) for c in result.cases]
    def ids(name):
        raw=cov.get(name)
        if not isinstance(raw,(list,tuple)) or not raw:return None
        if any(not isinstance(v,(list,tuple)) or len(v)!=2 or
               any(not isinstance(s,str) or not s.strip() for s in v) for v in raw):return None
        return [tuple(v) for v in raw]
    expected=ids('expected_variant_ids');requested=ids('requested_variant_ids')
    distinct=len(actual)==len(set(actual))
    invalid=cov.get('variant_identity_ok') is False or not distinct
    if 'expected_variant_ids' in cov and expected is None:invalid=True
    if 'requested_variant_ids' in cov and requested is None:invalid=True
    if expected is not None:
        invalid=invalid or len(expected)!=len(set(expected)) or not set(actual)<=set(expected)
    if requested is not None:
        invalid=invalid or not compare_variant_ids(requested,actual)['variant_identity_ok']
        if expected is not None:invalid=invalid or not set(requested)<=set(expected)
    for key, observed in [('expected_variants',len(expected) if expected is not None else None),('attempted_variants',len(actual)),('accepted_variants',sum(c.status=='VERIFICAR' for c in result.cases))]:
        if key in cov and observed is not None and (type(cov[key]) is not int or cov[key]!=observed):invalid=True
    if expected is not None and requested is not None and 'subset' in cov:
        if type(cov['subset']) is not bool or cov['subset']!=(set(requested)!=set(expected)):invalid=True
    documented=expected is not None and requested is not None
    complete_delivery=bool(documented and not invalid and set(expected)==set(actual))
    state='INVÁLIDA' if invalid else 'INVENTÁRIO AUSENTE — DIAGNÓSTICO' if not documented else 'AMOSTRA' if not complete_delivery else 'DEVOLUÇÃO INTEGRAL — SEM APROVAÇÃO' 
    kinds=sorted({k for _,k in actual+(expected or [])+(requested or [])})
    rows=[]
    for k in kinds:
        wanted={x for x in expected or [] if x[1]==k};asked={x for x in requested or [] if x[1]==k};got={x for x in actual if x[1]==k}
        accepted={ (c.case,c.kind) for c in result.cases if c.kind==k and c.status=='VERIFICAR' and c.pads }
        rows.append([k,len(wanted) if expected is not None else None,len(asked) if requested is not None else None,len(got),len(accepted) if not invalid else None,len(wanted-got) if expected is not None else None,state])
    return dict(invalid=invalid,complete_delivery=complete_delivery,state=state,rows=rows)


INVENTORY_HEADERS=['Tipo','Previstas','Solicitadas','Devolvidas distintas','Aceites com resposta convencional','Previstas não devolvidas','Identidade / âmbito']
