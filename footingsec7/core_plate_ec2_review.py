"""Propostas *indicativas* de armadura a partir de MEF elástico de núcleo.

Usa envolventes de Gauss |Mii|+|M12| e proposta simétrica em ambas as
faces. NÃO verifica ancoragens, faces críticas, corte, punçoamento,
regiões D ou combinação com ações concentradas. Não pode emitir EC2 OK.
"""
from __future__ import annotations
from dataclasses import dataclass
from .core_plate_fem import CorePlateResult
from .data import Materials
from .pad_fem_ec2 import _direction, PadDirectionReview

@dataclass(frozen=True)
class CorePlateEC2Review:
    status: str
    note: str
    x: PadDirectionReview | None = None
    y: PadDirectionReview | None = None


def review_core_plate_ec2(result: CorePlateResult, *, h_m: float,
                          c_nom_m: float, materials: Materials) -> CorePlateEC2Review:
    if result.status != 'EXECUTADO — VERIFICAR' or result.kind!='ELU':
        return CorePlateEC2Review('NÃO APLICÁVEL','A resistência EC2 não é pré-dimensionada a partir de ELS.')
    if result.n_shells<=0 or len(result.shell_data)!=result.n_shells:
        return CorePlateEC2Review('NÃO CALCULADO','Resultantes MEF em falta.')
    if any(len(v)!=32 for _,v in result.shell_data):
        return CorePlateEC2Review('NÃO CALCULADO','Vetor de esforços ShellMITC4 incompleto.')
    if result.max_settlement_mm > 250.*h_m:
        return CorePlateEC2Review('FORA DO DOMÍNIO','Grandes deslocamentos: analisar ks e validade da placa elástica.')
    m12=result.max_abs_M12_kNm_m
    try:
        x=_direction('X (placa)',result.max_abs_M11_kNm_m+m12,m12,
                     result.max_abs_Q13_kN_m,materials,h_m,c_nom_m)
        y=_direction('Y (placa)',result.max_abs_M22_kNm_m+m12,m12,
                     result.max_abs_Q23_kN_m,materials,h_m,c_nom_m)
    except (ValueError,ZeroDivisionError) as exc:
        return CorePlateEC2Review('NÃO CALCULADO',str(exc))
    label='PROPOSTA — VERIFICAR' if x.feasible and y.feasible else 'REVER SECÇÃO'
    if x.shear_screen=='EXCEDÊNCIA INDICATIVA' or y.shear_screen=='EXCEDÊNCIA INDICATIVA':
        label='REVER CORTE — TRIAGEM'
    return CorePlateEC2Review(label,
        'Armadura simétrica hipotética nas duas faces, calculada de envelopamentos elásticos '
        '|Mii|+|M12|; picos Gauss dependentes da malha. VRd,c é só triagem, '
        'não VEd numa secção crítica. NÃO dimensiona ligações parede–placa, '
        'punçoamento, continuidade, ancoragens nem EC7 GEO/ELS.',x,y)
