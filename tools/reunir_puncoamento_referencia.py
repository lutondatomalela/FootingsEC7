"""Join completed, disjoint support partitions; reject partial/mixed envelopes."""
import argparse,json,sys,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.punching_audit_merge import merge_support_partitions

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);p.add_argument('parts',nargs='+',type=Path);a=p.parse_args()
    result=merge_support_partitions([json.loads(f.read_text()) for f in a.parts]);a.output.parent.mkdir(exist_ok=True,parents=True)
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False),encoding='utf-8');os.replace(tmp,a.output)
    print(result['status'],result['fully_evaluated_supports'],len(result['support_coverage']),len(result['cases']))
if __name__=='__main__':main()
