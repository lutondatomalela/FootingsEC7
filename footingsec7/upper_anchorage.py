"""Conservative upper-face flexural anchorage diagnostic for independent pads.

Uses the actual signed moment samples and the symmetric candidate cage. It is
not a complete inclined-crack force model or a verified top reinforcement
layout. No favourable bond factor, no assumed hook credit.
"""
from math import isfinite
from .foundation import concrete_properties

REF='NP EN 1992-1-1:2010 §§8.4.2–8.4.4, 9.8.2.1(3), 9.8.2.2'

def check_upper_samples(samples, *, phi_mm, d_mm, As_mm2, materials):
    if not all(isfinite(float(v)) and v>0 for v in (phi_mm,d_mm,As_mm2)) or phi_mm>=132:raise ValueError('Armadura superior inválida.')
    cp=concrete_properties(materials);fbd=2.25*.7*(1. if phi_mm<=32 else (132-phi_mm)/100)*cp['fctd']
    if fbd<=0 or cp['fyd']<=0:raise ValueError('Aderência superior inválida.')
    rows=[]
    for r in samples:
        x,available,M=map(float,(r['x_m'],r['available_mm'],r['M_bottom_signed_kNm']))
        if not all(isfinite(v) for v in (x,available,M)) or x<0 or available<0:raise ValueError('Ações superiores inválidas.')
        # Pure bending component only. The actual force including inclined
        # cracking/membrane actions may be larger; cannot claim sufficiency.
        if M>=-1e-8:continue
        F=-M/(.9*d_mm/1000);sig=F*1000/As_mm2
        lb=phi_mm*sig/(4*fbd);lbd=max(lb,.3*lb,10*phi_mm,100.)
        ratio=lbd/available if available>0 else None
        rows.append(dict(x_m=x,M_bottom_signed_kNm=M,Fs_kN=F,sigma_sd_MPa=sig,steel_ratio=sig/cp['fyd'],fbd_MPa=fbd,lbd_mm=lbd,available_mm=available,ratio=ratio))
    if not rows:return dict(status='POR VERIFICAR',reason='Sem inversão de flexão nas estações amostradas; não comprova ausência de tração superior.',reference=REF,sample_count=len(samples),tension_samples=0)
    gov=max(rows,key=lambda r:max(r['ratio'] if r['ratio'] is not None else float('inf'),r['steel_ratio']))
    bad=gov['ratio'] is None or max(gov['ratio'],gov['steel_ratio'])>1+1e-9
    return dict(**gov,status='CANDIDATO DESFAVORÁVEL' if bad else 'POR VERIFICAR',reference=REF,sample_count=len(samples),tension_samples=len(rows),reason='Tração superior por momento fletor invertido; z=0,9d, η1=0,7, αi=1. Sem crédito de dobra; forças de fendas inclinadas/membrana, percurso e nós por verificar.')
