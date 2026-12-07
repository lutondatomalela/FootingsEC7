"""Teste reproduzível de instalação do OpenSeesPy e de uma viga 3D elementar.

Não valida o modelo de duas sapatas nem o contacto solo/fundação.
Executar: python tools/validate_opensees_runtime.py --output validacao_runtime.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from math import isfinite


def run_reference(ops=None)->dict:
    """Viga em consola de Euler–Bernoulli: δ=P L³/(3 E Iy); Rz=P.

    Testa a associação dos esforços locais (Vz, My) e as unidades kN/m.
    """
    if ops is None:
        try:
            import openseespy.opensees as ops
        except (ImportError,OSError) as exc:
            return {'status':'INDISPONÍVEL','reason':str(exc),
                    'validated_scope':'nenhum — OpenSeesPy não executado'}
    E=30_000_000.0 # kN/m²
    b,h,L,P=.30,.60,3.,100.
    A=b*h; Iy=b*h**3/12.; Iz=h*b**3/12.; G=E/(2*(1+.20))
    J=h*b**3*(1./3.-.21*b/h*(1.-b**4/(12.*h**4)))
    target=P*L**3/(3*E*Iy)
    try:
        ops.wipe()
        ops.model('basic','-ndm',3,'-ndf',6)
        ops.node(1,0.,0.,0.)
        ops.node(2,L,0.,0.)
        ops.fix(1,1,1,1,1,1,1)
        ops.geomTransf('Linear',1,0.,0.,1.)
        ops.element('elasticBeamColumn',1,1,2,A,E,G,J,Iy,Iz,1)
        ops.timeSeries('Linear',1)
        ops.pattern('Plain',1,1)
        ops.load(2,0.,0.,-P,0.,0.,0.)
        ops.constraints('Plain')
        ops.numberer('RCM')
        ops.system('BandGeneral')
        ops.test('NormUnbalance',1.e-10,30)
        ops.algorithm('Linear')
        ops.integrator('LoadControl',1.)
        ops.analysis('Static')
        status=ops.analyze(1)
        if status !=0: raise ArithmeticError(f'OpenSees não convergiu (código {status}).')
        disp=ops.nodeDisp(2)
        ops.reactions()
        support=ops.nodeReaction(1)
        local=ops.eleResponse(1,'localForce')
        if any(x is None for x in (disp,support,local)) or len(disp)<6 or len(support)<6 or len(local)!=12:
            raise ArithmeticError('Resposta incompleta de deslocamentos, reações ou esforços locais.')
        if not all(isfinite(float(x)) for x in (*disp,*support,*local)):
            raise ArithmeticError('Resultado OpenSees não finito.')
        delta=abs(disp[2]); react=float(support[2]); shear=max(abs(local[2]),abs(local[8]))
        bm=max(abs(local[4]),abs(local[10]))
        errors={'deflection_rel':abs(delta-target)/target,
                'support_force_rel':abs(react-P)/P,
                'local_shear_rel':abs(shear-P)/P,
                'local_bending_rel':abs(bm-P*L)/(P*L)}
        passed=all(v<1.e-5 for v in errors.values())
        return {'status':'REFERÊNCIA ELEMENTAR CONFORME' if passed else 'FALHA NA REFERÊNCIA',
                'expected_deflection_m':target,'computed_deflection_m':delta,
                'base_Rz_kN':react,'local_Vz_kN':shear,'local_My_kNm':bm,
                'relative_errors':errors,
                'validated_scope':'viga 3D elástica em consola; NÃO valida o contacto 3D nem EC2/EC7'}
    except Exception as exc:
        return {'status':'ERRO','reason':f'{type(exc).__name__}: {exc}',
                'validated_scope':'nenhum — caso de referência falhou'}
    finally:
        try:ops.wipe()
        except Exception:pass


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('validacao_opensees_runtime.json'))
    args=parser.parse_args()
    result=run_reference()
    args.output.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2,ensure_ascii=False))
    return 0 if result['status']=='REFERÊNCIA ELEMENTAR CONFORME' else 2

if __name__=='__main__':
    raise SystemExit(main())
