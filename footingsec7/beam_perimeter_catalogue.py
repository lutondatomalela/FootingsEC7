"""Supplement existing single-layer candidates with actual side-face bars.

This does NOT change the beam section or its FE actions. My-only ELS screening
remains the original candidate's check; the side bars receive no extra ELS
credit. Biaxial equilibrium and reserve must be rerun at EVERY recovered ELU
position. No adoption, anchorage or spatial joint approval.
"""
from math import pi
from .section_biaxial import candidate_bars


def perimeter_candidates(beam,candidates,cover,mat):
    out=[]
    for c in candidates:
        for n in range(1,21):
            v=dict(c,beam_side_bars_per_face=n)
            try:bars=candidate_bars(beam,v,cover,mat)
            except ValueError:break
            phi=c['beam_bar_diameter_mm'];v['As_side_total_mm2']=2*n*pi*phi**2/4
            v['As_longitudinal_total_mm2']=sum(r[2] for r in bars)
            v['bars']=f"{c['bars']}; {n}Ø{phi} em cada face lateral"
            v['reason']='Candidato com varões laterais explícitos; ELS My da disposição base sem crédito lateral adicional. Verificar todas as secções ELU, ancoragens, regiões D e compatibilização.'
            # Preserve the original transverse weight ordering, with all
            # extra longitudinal steel charged to the new arrangement.
            weight=v['As_longitudinal_total_mm2']+v['Asw_s_provided_mm2_mm']*2*1000*(beam['b']+beam['h'])
            out.append((weight,n,phi,-v['beam_stirrup_spacing_mm'],v))
    return [v for *_,v in sorted(out,key=lambda a:a[:-1])]
