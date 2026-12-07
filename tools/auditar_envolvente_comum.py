"""Common candidate post-processing of verified compact historical responses.
This audit must not be used as integral EC2 approval.
"""
import argparse,json,sys
from pathlib import Path
from hashlib import sha256
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.foundation_network import NetworkCaseResult,NetworkPadResult
from footingsec7.common_envelope import evaluate
from footingsec7.variant_coverage import compare_variant_ids
from footingsec7.reference_lock import require_reference


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('expected_manifest',type=Path,help='Resultados históricos com expected_variant_ids provenientes do cadastro do projeto');p.add_argument('output',type=Path);a=p.parse_args()
    raw=a.project.read_bytes();project=ProjectData.from_dict(json.loads(raw.decode('utf-8-sig')));pr=json.loads(a.projection.read_text());manifest=json.loads(a.expected_manifest.read_text())
    if pr['input_sha256']!=sha256(raw).hexdigest() or manifest['input_sha256']!=pr['input_sha256']:raise ValueError('Projeto de origem não coincide.')
    require_reference(pr['reference_version'],pr['reference_code_digest'])
    expected=[tuple(x) for x in manifest['mesh']['coverage']['expected_variant_ids']]
    if not compare_variant_ids(expected,[(x['case'],x['kind']) for x in pr['inventory']])['variant_identity_ok']:raise ValueError('Inventário de referência incompleto.')
    if len(set(x['model_signature'] for x in pr['inventory']))!=1:raise ValueError('Modelo de origem não uniforme.')
    if len(set(x['identity'] for x in pr['inventory']))!=len(expected):raise ValueError('Identidades de resposta repetidas.')
    cases=[]
    for c in pr['cases']:
        c['pads']=[NetworkPadResult(**v) for v in c['pads']];cases.append(NetworkCaseResult(**c))
    result=evaluate(cases,expected,pr['config'],project.foundation_registry,project)
    result.update(postprocess_version=VERSION,reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],input_sha256=pr['input_sha256'],projection_sha256=sha256(a.projection.read_bytes()).hexdigest(),config_sha256=pr['config_sha256'],mesh=pr['mesh'],inventory=pr['inventory'])
    a.output.parent.mkdir(exist_ok=True,parents=True);a.output.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2),encoding='utf-8');print(result['status'],len(cases),len(result['design_screen']),flush=True)
if __name__=='__main__':main()
