"""Import complementary MEF fields without modifying the original ResponseStore.
Only trusted, identity-bound recovery artifacts can augment a validated response.
The envelope subsequently checks complete Gauss and geometry data. No claim
of design eligibility or equivalence of unexamined physical quantities.
"""
import gzip
import hashlib
import json
from pathlib import Path
from .plate_field_coverage import validated_strip_rows


def load_complement(path, original, manifest, ordinary):
    path=Path(path)
    with gzip.open(path,'rt',encoding='utf-8') as f:outer=json.load(f)
    payload=outer['payload']
    if hashlib.sha256(payload.encode('utf-8')).hexdigest()!=outer['sha256']:
        raise ValueError('Integridade do complemento inválida.')
    doc=json.loads(payload);e=doc['evidence'];fields=doc['fields']
    if (e.get('original_identity'),e.get('original_sha256'),e.get('model_signature'),e.get('case'),e.get('kind'))!=(original['identity'],original['sha256'],manifest['model_signature'],original['case'],original['kind']):
        raise ValueError('Identidade/origem do complemento divergente.')
    if e.get('baseline_code_digest',manifest['baseline_code_digest'])!=manifest['baseline_code_digest']:
        raise ValueError('Digest da base divergente.')
    if not (original.get('compatible') is True and e.get('compatible') is True and e.get('mesh_identical') is True and e.get('design_eligible') is False):
        raise ValueError('Compatibilidade numérica não demonstrada.')
    for key in ('contacts','ordinary_fields','beam_actions'):
        c=e.get(key,{})
        if c.get('compatible') is not True or not 0<=c.get('max_tolerance_ratio',float('inf'))<=1 or not c.get('count',0)>0:
            raise ValueError('Comparação incompleta: '+key)
    known=manifest['physical_plates'];existing={r['pad'] for r in ordinary};expected=set(known)-existing
    if not isinstance(fields,dict) or set(fields)!=expected or e.get('recovered')!={n:len(rs) for n,rs in fields.items()}:
        raise ValueError('Cobertura ou proprietário físico do complemento divergente.')
    if not expected:raise ValueError('Complemento redundante.')
    result=[]
    for n,rs in fields.items():
        if any(r.get('pad')!=n for r in rs):raise ValueError('Proprietário físico inconsistente.')
        result.extend(validated_strip_rows(n,ordinary,rs,known[n]))
    return result,{**e,'archive_sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),'gauss_ordinary_compatible':e.get('gauss_ordinary_compatible')}
