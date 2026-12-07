"""Compare archived single-station results, grouped by scenario and depth."""
import argparse,json,sys
from pathlib import Path
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.local_trace_comparison import compare_series


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();groups=defaultdict(list)
    for f in sorted(a.directory.glob('*.json')):
        d=json.loads(f.read_text(encoding='utf-8-sig'))
        groups[(d['scenario'],d.get('refinement_depth_m',0.))].append(d)
    if not groups:p.error('Sem ficheiros de malha.')
    rows=[dict(scenario=k[0],depth_m=k[1],**compare_series(v)) for k,v in sorted(groups.items())]
    a.output.parent.mkdir(exist_ok=True,parents=True)
    a.output.write_text(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    return 0

if __name__=='__main__':raise SystemExit(main())
