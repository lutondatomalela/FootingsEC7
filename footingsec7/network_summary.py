"""Síntese 1 linha/combinação, sem converter casos BLOQUEADOS em zeros.

Valores em falta permanecem vazios; nunca equivalem a aprovação GEO/EC2.
"""
from __future__ import annotations
import csv
from math import isfinite
from pathlib import Path

HEADERS=('rede','caso','tipo','estado','motivo','n_sapatas_com_resposta',
         'Rsolo_total_kN','qmax_calculado_kPa','assentamento_abs_max_mm','deslocamento_descendente_max_mm',
         'residuo_N_kN','residuo_Mx_kNm','residuo_My_kNm',
         'atrito_pico_pct','qualificacao_EC2_EC7')


def maximum_downward_by_pad(case):
    """Maximum downward nodal displacement, not the reference node value.

    Return no value for an incomplete or non-finite pad. No inference from q/ks.
    Only numerically accepted spatial cases may contribute to an envelope.
    """
    if case.status!='VERIFICAR':return {}
    result={};invalid=set()
    for r in case.contact_points:
        name=r.get('pad')
        if name is None:continue
        try:
            value=float(r['displacement_Z_mm'])
            if not isfinite(value):raise ValueError('non-finite')
        except (ValueError,TypeError,KeyError):
            invalid.add(name);continue
        result[name]=max(result.get(name,0.),-value)
    return {n:v for n,v in result.items() if n not in invalid}


def case_summary_rows(result):
    from .variant_coverage import result_inventory
    invalid=result_inventory(result)["invalid"]
    for case in result.cases:
        usable=not invalid and case.status=='VERIFICAR' and bool(case.pads)
        pads=case.pads if usable else []
        horizontal=case.horizontal_audit or {}
        downward=maximum_downward_by_pad(case)
        ratio=horizontal.get('peak_friction_ratio') if usable else None
        geo_bad=any(v.get('status')=='NÃO OK' for v in horizontal.get('geo_checks',[])) or any(v.get('status')=='NÃO OK' for v in horizontal.get('els_pressure',{}).values()) or horizontal.get('ec7_sliding_screen',{}).get('status')=='LIMITE NECESSÁRIO EXCEDIDO'
        str_bad=any(v.get('status')=='CANDIDATO DESFAVORÁVEL' for v in horizontal.get('ec2_candidate_checks',[]))
        qualification=('COBERTURA INVÁLIDA — NÃO UTILIZAR' if invalid else
                       'SEM RESPOSTA CONVENCIONAL ACEITE' if not usable else
                       'COMPARAÇÕES GEO E EC2 DESFAVORÁVEIS' if geo_bad and str_bad else
                       'COMPARAÇÃO GEO DESFAVORÁVEL' if geo_bad else 'CANDIDATO EC2 DESFAVORÁVEL' if str_bad else 'NÃO VERIFICADO')
        yield dict(rede=result.name,caso=case.case,tipo=case.kind,
            estado=case.status,motivo=case.reason,
            n_sapatas_com_resposta=len(pads),
            Rsolo_total_kN=(sum(p.R_soil_kN for p in pads) if pads else None),
            qmax_calculado_kPa=(max(p.q_max_kPa for p in pads) if pads else None),
            assentamento_abs_max_mm=(max(abs(p.settlement_mm) for p in pads) if pads else None),
            deslocamento_descendente_max_mm=(max(downward[p.name] for p in pads) if pads and all(p.name in downward for p in pads) else None),
            residuo_N_kN=case.residual_N_kN,
            residuo_Mx_kNm=case.residual_Mx_kNm,
            residuo_My_kNm=case.residual_My_kNm,
            atrito_pico_pct=(100*ratio if ratio is not None else None),
            qualificacao_EC2_EC7=qualification)


def write_case_summary_csv(result, path):
    count=0
    with Path(path).open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=HEADERS,delimiter=';')
        writer.writeheader()
        for row in case_summary_rows(result):
            writer.writerow({key:('' if value is None else value) for key,value in row.items()})
            count+=1
    return count
