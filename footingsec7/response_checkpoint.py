"""Atomic, opt-in raw MEF response checkpoints. No resistant candidates cached.

A successful raw case is reused only for identical physical model, source actions,
actual mesh, code and runtime. Rejected cases are always executed again. JSON
rather than executable deserialisation; hashes protect against accidental changes,
not against a maliciously rewritten archive. Use only a trusted project folder.
"""
from dataclasses import asdict, is_dataclass
from pathlib import Path
from hashlib import sha256
import gzip, json, os, platform, tempfile
import numpy as np
import scipy, shapely
from .foundation_network import NetworkCaseResult, NetworkPadResult, NetworkError

SCHEMA=1

def _normalize(x):
    if is_dataclass(x):return _normalize(asdict(x))
    if isinstance(x,np.generic):return _normalize(x.item())
    if isinstance(x,np.ndarray):return _normalize(x.tolist())
    if isinstance(x,dict):
        if any(not isinstance(k,(str,int)) for k in x):raise TypeError('Chave de resposta não serializável.')
        # Preserve numeric keys where the model uses node/element tags.
        if any(not isinstance(k,str) for k in x):
            if '__footingsec7_mapping__' in x:raise TypeError('Chave reservada.')
            return {'__footingsec7_mapping__':[[k,_normalize(v)] for k,v in x.items()]}
        if '__footingsec7_mapping__' in x or '__footingsec7_tuple__' in x:raise TypeError('Chave reservada.')
        return {k:_normalize(v) for k,v in x.items()}
    if isinstance(x,tuple):return {'__footingsec7_tuple__':[_normalize(v) for v in x]}
    if isinstance(x,list):return [_normalize(v) for v in x]
    return x

def _restore(x):
    if isinstance(x,list):return [_restore(v) for v in x]
    if isinstance(x,dict):
        if set(x)=={'__footingsec7_mapping__'}:return {k:_restore(v) for k,v in x['__footingsec7_mapping__']}
        if set(x)=={'__footingsec7_tuple__'}:return tuple(_restore(v) for v in x['__footingsec7_tuple__'])
        return {k:_restore(v) for k,v in x.items()}
    return x

def encode(x):return json.dumps(_normalize(x),ensure_ascii=False,sort_keys=True,allow_nan=False,separators=(',',':')).encode('utf-8')
def digest(x):return sha256(x).hexdigest()

def code_digest():
    folder=Path(__file__).resolve().parent
    return digest(encode([(p.name,digest(p.read_bytes())) for p in sorted(folder.glob('*.py'))]))

class ResponseStore:
    def __init__(self, path, *, model, ops_version, continuous_shape=None):
        self.path=Path(path);self.path.mkdir(parents=True,exist_ok=True)
        self.continuous_shape=continuous_shape
        if continuous_shape is not None and (len(continuous_shape)!=3 or any(type(v) is not int or v<=0 for v in continuous_shape)):
            raise ValueError('Dimensões de resposta T3 inválidas.')
        self.model_signature=digest(encode(dict(schema=SCHEMA,code=code_digest(),runtime=[platform.python_version(),platform.system(),platform.machine(),np.__version__,scipy.__version__,shapely.__version__,str(ops_version)],model=model,continuous_shape=continuous_shape)))
        self.reused=0;self.saved=0;self.invalid=[];self.write_errors=[]
    def _acceptable(self,result):
        if result.status!='VERIFICAR' or not result.contact_points:return False
        if self.continuous_shape is None:return bool(result.pads)
        n,e,c=self.continuous_shape
        a=result.nodal_equilibrium;f=a.get('continuous_field',{})
        return (a.get('design_eligible') is False and not result.pads and not result.beam_actions
                and len(f.get('nodes',[]))==n and len(f.get('elements',[]))==e and len(result.contact_points)==c
                and bool(result.applied_loads) and a.get('load_audit',{}).get('verified_source_count',0)>0
                and all(len(v.get('displacements',[]))==6 and len(v.get('applied_load',[]))==6 for v in f['nodes'])
                and all(len(v.get('global_nodal_forces',[]))==3 and len(v.get('raw_local_section_resultants',[]))==3 and len(v.get('raw_local_section_deformations',[]))==3 for v in f['elements']))
    def _identity(self,case,kind,inputs):
        return digest(encode([self.model_signature,case,kind,inputs]))
    def load(self,case,kind,inputs):
        ident=self._identity(case,kind,inputs);p=self.path/(ident+'.json.gz')
        if not p.exists():return None
        try:
            with gzip.open(p,'rb') as f:raw=f.read()
            row=json.loads(raw);payload=row['payload'].encode('utf-8')
            if row['identity']!=ident or row['sha256']!=digest(payload):raise ValueError('Integridade/identidade inválida.')
            values=_restore(json.loads(payload));values['pads']=[NetworkPadResult(**v) for v in values['pads']]
            result=NetworkCaseResult(**values)
            if (result.case,result.kind,result.status)!=(case,kind,'VERIFICAR') or not self._acceptable(result):raise ValueError('Resposta bruta incompleta ou não aceite.')
            self.reused+=1;return result
        except (OSError,ValueError,TypeError,KeyError,EOFError,AttributeError,OverflowError) as exc:
            self.invalid.append(dict(case=case,kind=kind,reason=str(exc)));return None
    def save(self,result,inputs):
        if not self._acceptable(result):return
        ident=self._identity(result.case,result.kind,inputs);tmp=None
        try:
            payload=encode(asdict(result));outer=encode(dict(identity=ident,sha256=digest(payload),payload=payload.decode('utf-8')))
            fd,tmp=tempfile.mkstemp(prefix=ident+'.',suffix='.tmp',dir=self.path);os.close(fd)
            with gzip.open(tmp,'wb',compresslevel=3) as f:f.write(outer)
            os.replace(tmp,self.path/(ident+'.json.gz'));self.saved+=1
        except (OSError,ValueError,TypeError,OverflowError) as exc:
            self.write_errors.append(dict(case=result.case,kind=result.kind,reason=str(exc)))
        finally:
            if tmp and os.path.exists(tmp):os.unlink(tmp)
    def audit(self):return dict(model_signature=self.model_signature,reused=self.reused,saved=self.saved,invalid=self.invalid,write_errors=self.write_errors,scope='Respostas brutas MEF; todos os candidatos resistentes e envolventes são recalculados em conjunto.')
