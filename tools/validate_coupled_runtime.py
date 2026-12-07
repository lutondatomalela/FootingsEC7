"""Validação reprodutível REAL do modelo conjunto OpenSeesPy 3D.

Ensaios artificiais de software, equilíbrio e malha. Não é validação
geotécnica EC7/estrutural EC2 nem autorização para uso em obra.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

# Suporte a `python tools/validate_coupled_runtime.py` sem instalação editable.
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from footingsec7.contact_friction_3d import FrictionContact3D
from footingsec7.coupled_3d import solve_coupled_3d
from footingsec7.mesh_convergence import run_mesh_study
from footingsec7.opensees_3d import Pad3D, build_mesh_3d
from footingsec7.spatial_actions import PointWrench


def run_validation():
    try:
        import openseespy.opensees as ops
        solver_version=str(ops.version())
    except (ImportError, OSError) as exc:
        return {'status':'INDISPONÍVEL','error':str(exc),
                'validacao_ec2_ec7':False}
    contact=FrictionContact3D(6000.,6000.,.4,.4,
                    'HIPOTÉTICO — exclusivo dos ensaios do software')
    pads=(Pad3D('Sapata A',0.,1.5,1.5,.5,30000.),
          Pad3D('Sapata B',4.,1.5,1.5,.5,30000.))
    acts=(PointWrench('Pilar A',(0.,0.,0.),(-20.,0.,-200.)),
          PointWrench('Pilar B',(4.,0.,0.),(-20.,0.,-200.)))
    mesh=build_mesh_3d(pads,beam_line_xy=((0.,0.),(4.,0.)),nx=4,ny=4)
    base={'status':'FALHA','opensees_version':solver_version,
          'generated_utc':datetime.now(timezone.utc).isoformat(),
          'inputs_status':'HIPOTÉTICOS; NÃO UTILIZAR EM PROJETO',
          'engineering_approval':False,
          'validation_scope':'execução OpenSees, equilíbrio espacial e estudo de malha ELS'}
    try:
        result=solve_coupled_3d(mesh,column_actions=acts,Ecm_MPa=32000.,
                 beam_b=.3,beam_h=.6,friction_contact=contact)
        study=run_mesh_study(pads=pads,beam_line_xy=((0.,0.),(4.,0.)),
                 column_actions=acts,Ecm_MPa=32000.,beam_b=.3,beam_h=.6,
                 mesh_sizes=((4,4),(6,6),(8,8)),friction_contact=contact)
        errors=tuple((*result.global_force_error_kN,*result.global_moment_error_kNm))
        checks={
            'executed':result.executed,
            'solver_state':result.status=='EXECUTADO — VERIFICAR',
            'six_component_balance':max(abs(v) for v in errors)<1e-3,
            'friction_within_limit':result.friction_ratio_peak is not None and 0<=result.friction_ratio_peak<=1+1e-4,
            'three_mesh_stabilisation':study.status=='ESTABILIZAÇÃO OBSERVADA — VERIFICAR',
            'beam_force_available':bool(result.beam_forces_local),
        }
        base.update(status=('ENSAIOS NUMÉRICOS CONFORMES — VERIFICAR' if all(checks.values())
                            else 'FALHA'),checks=checks,
                    max_global_balance_error=max(abs(v) for v in errors),
                    friction_ratio_peak=result.friction_ratio_peak,
                    pressure_kpa=[result.max_pressure_edge_kpa,result.max_pressure_inner_kpa],
                    settlement_mm=[result.settlement_edge_mm,result.settlement_inner_mm],
                    mesh_study=study.to_dict())
    except Exception as exc:
        base.update(status='ERRO',error=f'{type(exc).__name__}: {exc}')
    return base


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('validacao_coupled_runtime.json'))
    args=parser.parse_args()
    result=run_validation()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='mesh_study'},indent=2,ensure_ascii=False))
    return 0 if result['status']=='ENSAIOS NUMÉRICOS CONFORMES — VERIFICAR' else 2

if __name__=='__main__':
    raise SystemExit(main())
