"""Verify an explicit, physically detailed D-region model. Not a design generator."""
import argparse,json,sys
import numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.d_region_stm import verify_control_volume_stm
from footingsec7.data import Materials


def run(data):
    if 'physical_geometry' not in data:raise ValueError('Fornecer a geometria física, não apenas áreas efetivas declaradas.')
    if 'cases' in data:
        from footingsec7.stm_common_topology import solve_common_topology
        return solve_common_topology(data['nodes'],data['members'],data['physical_geometry'],Materials(**data['materials']),data['cases'],expected_case_ids=data['expected_case_ids'])
    keys=('detail','nodes','members','interior_loads','boundary_loads')
    return verify_control_volume_stm(*(data[k] for k in keys),Materials(**data['materials']),physical_geometry=data['physical_geometry'])


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('model',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    r=run(json.loads(a.model.read_text(encoding='utf-8-sig')))
    a.output.parent.mkdir(exist_ok=True,parents=True)
    def native(v):
        if isinstance(v,np.generic):return v.item()
        if isinstance(v,np.ndarray):return v.tolist()
        raise TypeError(type(v).__name__)
    a.output.write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False,default=native),encoding='utf-8')
    print(r['status'])
    if r['status'].startswith(('NÃO OK','BLOQUEADO')):return 2
    return 0

if __name__=='__main__':raise SystemExit(main())
