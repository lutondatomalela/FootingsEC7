"""Modos geotécnicos independentes para FootingsEC7 V2.0.

O valor de σadm é um critério de serviço; qRd é um valor de resistência
ELU fornecido com base e âmbito documentados. A hipótese de estimativa
ELU é separada, voluntária, e nunca demonstra a resistência regulamentar.
Os projectos legados sigma_adm são tratados como tensão limite ELS.
"""
from __future__ import annotations
from math import isfinite


def is_analytical(soil):
    return soil.geotechnical_input_mode == "parameters"


def is_limit(soil):
    return soil.geotechnical_input_mode in ("sigma_adm", "limit")


def limit_state(soil):
    if soil.geotechnical_input_mode == "sigma_adm":
        return "sls"
    return str(getattr(soil, "limit_state", "sls"))


def is_sls_limit(soil):
    return is_limit(soil) and limit_state(soil) == "sls"


def is_uls_limit(soil):
    return is_limit(soil) and limit_state(soil) == "uls"


def is_estimated_elu(soil):
    return is_sls_limit(soil) and getattr(soil,"estimated_elu_enabled",False) is True


def estimated_elu_limit(soil):
    """Explicit project assumption, never a documented design resistance."""
    if not is_estimated_elu(soil):
        raise ValueError("Estimativa ELU não adotada pelo projetista.")
    if soil.sigma_adm_type != "gross":
        raise ValueError("Estimativa ELU limitada a σadm bruta e base sem pressão de água.")
    try:
        factor=float(soil.estimated_elu_factor); sigma=float(soil.sigma_adm_kpa)
    except (TypeError,ValueError,OverflowError) as exc:
        raise ValueError("Fator ou σadm inválido.") from exc
    if isinstance(soil.estimated_elu_factor,bool) or not all(isfinite(x) and x>0 for x in (factor,sigma,factor*sigma)):
        raise ValueError("Fator e σadm devem ser positivos e finitos.")
    return factor*sigma


def estimated_elu_note(soil):
    q=estimated_elu_limit(soil)
    return (f"Hipótese expressa do projetista: qRd,est = {float(soil.estimated_elu_factor):g} × σadm = {q:g} kPa. "
            "Não é resistência determinada pelo EC7; confirmar origem, inclinação das ações, DA1, estratigrafia e geometria. ")


def estimated_elu_comparison(soil,N,B,L,ex,ey,depth):
    q=estimated_elu_limit(soil)
    if depth is None or not all(isfinite(float(v)) for v in (N,B,L,ex,ey,depth,soil.water_table_depth)) or depth<0:
        raise ValueError("Geometria, resultante ou nível freático inválido/ausente.")
    if depth>soil.water_table_depth:
        raise ValueError("Estimativa ELU não aplicável com pressão de água na base.")
    bp=B-2*abs(ex);lp=L-2*abs(ey)
    if min(bp,lp,N)<=0:
        raise ValueError("Área efetiva ou compressão não positiva.")
    area=bp*lp;effect=N/area;ratio=effect/q
    if not all(isfinite(x) and x>0 for x in (area,effect,ratio)):
        raise ValueError("Comparação ELU não finita.")
    return dict(q_ed_kpa=effect,q_rd_kpa=q,area_effective_m2=area,utilization=ratio,
                status="NÃO OK" if ratio>1 else "VERIFICAR",documented=False,applicable=True,
                note=estimated_elu_note(soil)+"Comparação Vd/A′ em base retangular seca; não qualifica GEO.")


def limit_description(soil):
    if is_estimated_elu(soil):
        return "σadm (ELS) + resistência ELU estimada (hipótese)"
    if is_sls_limit(soil):
        return "Tensão limite / σadm (ELS)"
    if is_uls_limit(soil):
        return "Tensão limite / qRd (ELU)"
    return "Analítico (EC7)"


def validate_limit(soil, error_type=ValueError):
    """Validar a seleção; a estimativa explícita não é qRd documentado."""
    if not is_limit(soil):
        if not is_analytical(soil):
            raise error_type("Método geotécnico desconhecido.")
        return
    if limit_state(soil) not in ("sls", "uls"):
        raise error_type("Selecione ELS (σadm) ou ELU (qRd).")
    if bool(getattr(soil, "allow_elu_reference", False)):
        # Compatibilidade de leitura, sem execução do método obsoleto.
        raise error_type("Conversão ELU de σadm descontinuada. Forneça qRd explicitamente no modo ELU.")
    if is_sls_limit(soil):
        val=float(soil.sigma_adm_kpa)
        if not isfinite(val) or val<=0:
            raise error_type("Introduza σadm positiva e finita (kPa) para ELS.")
        if soil.sigma_adm_type not in ("gross", "net"):
            raise error_type("Indique se σadm é bruta ou líquida.")
        if soil.sigma_adm_type=="net" and (not isfinite(soil.sigma0_reference_kpa) or soil.sigma0_reference_kpa<0):
            raise error_type("σadm líquida exige σv0 de referência na base (kPa).")
        if getattr(soil, "q_sls_limit",0.)>0 and abs(soil.q_sls_limit-val)>1e-7:
            raise error_type("Retire q_sls_limit duplicado. No modo ELS, o limite é σadm.")
    if is_estimated_elu(soil):
        try: estimated_elu_limit(soil)
        except ValueError as exc: raise error_type(str(exc)) from exc
    if is_uls_limit(soil):
        val=float(getattr(soil, "q_rd_kpa", 0.))
        if not isfinite(val) or val<=0:
            raise error_type("Introduza qRd positivo e finito (kPa) para ELU.")
        if getattr(soil, "q_rd_scope", "") not in ("C1", "C2", "both"):
            raise error_type("Identifique se qRd corresponde a DA1-C1, DA1-C2 ou a ambas.")
        if getattr(soil, "q_rd_basis", "effective") != "effective":
            raise error_type("O programa compara qRd com pressão de cálculo efetiva; outras bases carecem de modelo específico.")


def qrd_comparison(soil, combination, effective_vertical_kN, B, L, ex, ey):
    """Verificação parcial com A'=B'L'. Não equivale a qualificação GEO completa.

    A resistência inserida deve ser apropriada à A' efetiva, inclinação da
    ação, nível freático e combinação analisada. O relatório não pode afirmar
    GEO integral sem estas evidências.
    """
    if not is_uls_limit(soil):
        raise ValueError("qRd está disponível apenas no modo ELU.")
    if combination not in ("C1", "C2"):
        raise ValueError("Combinação não classificada em DA1-C1/C2.")
    Bp=B-2*abs(ex); Lp=L-2*abs(ey)
    if not all(isfinite(float(v)) for v in (effective_vertical_kN,B,L,ex,ey)) or min(Bp,Lp,effective_vertical_kN)<=0:
        raise ValueError("Área efetiva ou compressão não positiva.")
    area=Bp*Lp
    q_ed=float(effective_vertical_kN)/area
    q_rd=float(soil.q_rd_kpa)
    u=q_ed/q_rd
    applicable=getattr(soil,"q_rd_scope","") in (combination,"both")
    documented=bool(str(getattr(soil,"q_rd_source","")).strip())
    status="VERIFICAR" if not applicable or not documented else ("OK" if u<=1 else "NÃO OK")
    return {"q_ed_kpa":q_ed,"q_rd_kpa":q_rd,"area_effective_m2":area,
            "B_effective_m":Bp,"L_effective_m":Lp,"utilization":u,
            "status":status,"documented":documented,"applicable":applicable}
