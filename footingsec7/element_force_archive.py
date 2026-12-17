"""Identity-bound complement of actual ShellMITC4 element nodal forces.
Does not modify the source checkpoint. Hashes detect accidental alteration;
use only trusted private manifests. All geometry/forces are independently
checked by ElementCutMesh when consumed, never fill missing values with zero.
"""
from pathlib import Path
import hashlib,gzip,json
import numpy as np
from . import response_checkpoint as cp


def _sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def attach_element_forces(path,summary,rows,*,original,complement_sha256,model_signature,input_digest,runtime,archive_sha256,summary_sha256=None):
    path=Path(path)
    if _sha(path)!=archive_sha256:raise ValueError('Arquivo de forças internas alterado.')
    if isinstance(summary,(str,Path)):
        if summary_sha256 is None or _sha(summary)!=summary_sha256:raise ValueError('Resumo de forças internas alterado.')
        summary=json.loads(Path(summary).read_text(encoding='utf-8'))
    key=('original_identity','original_sha256','case','kind','complement_sha256','model_signature','input_digest','runtime')
    expected=(original['identity'],original['sha256'],original['case'],original['kind'],complement_sha256,model_signature,input_digest,runtime)
    if tuple(summary.get(k) for k in key)!=expected or summary.get('design_eligible') is not False:raise ValueError('Proveniência das forças internas divergente.')
    for k in ('fields','contacts','beams'):
        d=summary.get(k,{})
        if d.get('rows',0)<=0 or not np.isfinite(d.get('max_abs_delta',np.nan)) or d['max_abs_delta']<0 or d['max_abs_delta']>1e-7:raise ValueError('Equivalência numérica não demonstrada: '+k)
    with gzip.open(path,'rb') as f:env=json.load(f)
    if cp.digest(env['payload'].encode())!=env['sha256']:raise ValueError('Payload das forças internas inválido.')
    records=cp._restore(json.loads(env['payload']));lookup={r['tag']:r for r in records};source={r['element']:r for r in rows}
    if len(lookup)!=len(records) or len(source)!=len(rows) or lookup.keys()!=source.keys() or len(records)!=summary['fields']['rows']:raise ValueError('Inventário de elementos incompleto ou duplicado.')
    out=[]
    for r in rows:
        v=lookup[r['element']];forces=np.asarray(v['forces'],float);xy=np.asarray(v['xy'],float);tags=v['tags']
        if v['owner']!=r['pad'] or xy.shape!=(4,2) or not np.allclose(xy,r['corners'],rtol=0,atol=1e-8) or len(tags)!=4 or len(set(tags))!=4 or forces.shape!=(4,6) or not np.isfinite(forces).all():raise ValueError('Identidade ou força de elemento divergente.')
        if 'node_tags' in r and list(r['node_tags'])!=list(tags):raise ValueError('Identidade nodal divergente.')
        if 'global_nodal_forces' in r and not np.array_equal(r['global_nodal_forces'],forces):raise ValueError('Não substituir forças internas existentes.')
        out.append(dict(r,node_tags=list(tags),global_nodal_forces=forces.tolist()))
    return out,dict(original_identity=expected[0],archive_sha256=archive_sha256,payload_sha256=env['sha256'],records=len(out),design_eligible=False)
