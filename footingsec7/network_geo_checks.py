"""Comparações GEO/ELS da rede 3D, sem confundir aprovação com equilíbrio.
Usa exclusivamente reacções e deslocamentos concomitantes aceites. A capacidade
retangular efectiva não é extrapolada a contornos unidos. EC7 6.5.2, 6.6.1/2, Anexo D.
"""
from math import hypot, isfinite, radians, cos, sin
from itertools import combinations
from .soil_limit import is_uls_limit, is_analytical, qrd_comparison, validate_limit, is_estimated_elu, estimated_elu_comparison
from .geo_capacity_screen import inclined_bearing_screen


def da1_variants(cfg, case, kind):
    """Use explicit DA1 classification; legacy generic ELU remains diagnostic."""
    from .inputs import parse_case_spec
    if kind != 'ELU':
        if case in (parse_case_spec(cfg.c1_cases)|parse_case_spec(cfg.c2_cases)):
            raise ValueError(f'{case}: caso ELS também classificado como ELU DA1.')
        return [('ELS G_ELS', 1.)]
    from .calc import _approaches_for_imported_row
    from .data import ReactionRow
    approaches = _approaches_for_imported_row(ReactionRow('',case), cfg,
        parse_case_spec(cfg.c1_cases), parse_case_spec(cfg.c2_cases))
    return ([('C1 G_fav',1.),('C1 G_unf',1.35)] if 'C1' in approaches else []) + ([('C2 G_A2',1.)] if 'C2' in approaches else [])


def validate_da1_coverage(cfg, cases):
    """Reject absent declared combinations even when absent from EVERY member."""
    from .inputs import parse_case_spec
    elu={case for case,kind in cases if kind=='ELU'}
    sels=[parse_case_spec(getattr(cfg,k)) for k in ('sls_cases','sls_frequent_cases','sls_quasi_permanent_cases')]
    actual_els={case for case,kind in cases if kind.startswith('ELS')}
    # Line-only projects can classify cases in the line table itself.
    if any(sels[i]&sels[j] for i,j in combinations(range(3),2)):
        raise ValueError('Classificações ELS sobrepostas.')
    if set.union(*sels)&elu:
        raise ValueError('Caso declarado ELS encontrado como ELU.')
    for group,kind in zip(sels,('ELS_C','ELS_F','ELS_QP')):
        if any(case in group and actual!=kind for case,actual in cases):
            raise ValueError('Classe ELS incompatível com a classificação declarada: '+kind)
    if set.union(*sels)-actual_els:
        raise ValueError('Casos ELS declarados ausentes no conjunto: '+str(sorted(set.union(*sels)-actual_els)))
    if actual_els&elu:raise ValueError('Caso simultaneamente ELU e ELS.')
    c1,c2=parse_case_spec(cfg.c1_cases),parse_case_spec(cfg.c2_cases)
    if cfg.ec7_mode=='all_both' and (c1 or c2):
        raise ValueError('Listas DA1 não aplicáveis ao modo ELU genéricas.')
    if cfg.ec7_mode in ('explicit_da1','separate_c2'):
        if c1&c2 or (c1|c2)-elu:
            raise ValueError('Listas DA1 sobrepostas ou casos declarados ausentes no conjunto.')
        if cfg.ec7_mode=='explicit_da1' and (not c1 or not c2 or c1|c2!=elu):
            raise ValueError('DA1 explícita exige listas C1/C2 disjuntas, completas e não vazias.')
    for case,kind in cases:da1_variants(cfg,case,kind)


def _comparison(name, check, effect, limit, unit, reference, note):
    if not all(isfinite(v) for v in (effect,limit)) or effect<0 or limit<=0:
        return _pending(name, check, reference, 'Valores ou limites inválidos. '+note)
    return dict(element=name,check=check,effect=effect,limit=limit,unit=unit,
        ratio=effect/limit,status='NÃO OK' if effect>limit else 'LIMITE SATISFEITO — VERIFICAR',
        reference=reference,note=note)


def _pending(name,check,reference,note):
    return dict(element=name,check=check,effect=None,limit=None,unit='',ratio=None,
        status='POR VERIFICAR',reference=reference,note=note)


def service_checks(case, soil):
    """Displacements of *elastic Winkler model*, not long-term settlement.
    Differential and chord slope use area-weighted foundation reference points;
    they are not relative rotations after removal of rigid-body tilt.
    """
    if case.status!='VERIFICAR' or not case.kind.startswith('ELS'): return []
    ref='NP EN 1997-1:2010 §6.6.1(9), §6.6.2'
    note='Deslocamento Winkler; não inclui consolidação/fluência, nem valida os limites do projeto.'
    out=[]; centers=[]
    grouped={}
    for r in case.contact_points: grouped.setdefault(r['pad'],[]).append(r)
    for p in case.pads:
        rows=grouped.get(p.name,[])
        try:
            vals=[tuple(float(r[k]) for k in ('x_m','y_m','area_m2','displacement_Z_mm')) for r in rows]
            if not vals or any(not all(isfinite(x) for x in v) or v[2]<=0 for v in vals): raise ValueError('Dados nodais inválidos.')
            a=sum(v[2] for v in vals)
            centers.append((p.name, *(sum(v[i]*v[2] for v in vals)/a for i in (0,1,3))))
            down=max(0.,max(-v[3] for v in vals))
            out.append(_comparison(p.name,'Deslocamento vertical descendente máximo (MEF)',down,soil.settlement_limit_mm,'mm',ref,note))
            up=max(0.,max(v[3] for v in vals))
            if up>1e-8:out.append(_pending(p.name,'Levantamento em ELS',ref,f'Máximo {up:.6g} mm; limite de levantamento não definido.'))
            if is_analytical(soil) and soil.q_sls_limit>0:
                out.append(_comparison(p.name,'Pressão efetiva máxima (limite ELS)',p.q_max_kPa,soil.q_sls_limit,'kPa',ref,'Critério de serviço definido no projeto.'))
            if soil.min_contact_ratio_sls_pct>0:
                # This is a minimum, so report explicitly with inverse ratio.
                actual=100*p.contact_fraction; target=soil.min_contact_ratio_sls_pct
                if not all(isfinite(x) for x in (actual,target)) or not 0<=actual<=100+1e-6 or not 0<target<=100:
                    out.append(_pending(p.name,'Área mínima em contacto',ref,'Critério de contacto inválido.'))
                else:
                    out.append(dict(element=p.name,check='Área mínima em contacto',effect=actual,limit=target,unit='%',ratio=target/actual if actual>0 else None,status='NÃO OK' if actual+1e-9<target else 'LIMITE SATISFEITO — VERIFICAR',reference=ref,note='Critério mínimo do projeto; não é requisito EC7 universal. Menor valor que o limite é desfavorável.'))
        except (ValueError,TypeError,KeyError,OverflowError) as exc:
            out.append(_pending(p.name,'Deslocamentos MEF',ref,str(exc)))
    # Global differential between foundation means and chord slope are explicit
    # diagnostic values, not a normative angular-distortion calculation.
    for (n,x,y,w),(m,X,Y,W) in combinations(centers,2):
        d=abs(w-W); distance=hypot(x-X,y-Y)
        out.append(_comparison(n+' / '+m,'Diferença de deslocamentos médios (MEF)',d,soil.differential_settlement_limit_mm,'mm',ref,note))
        if distance>1e-8 and isfinite(soil.angular_distortion_limit_ratio) and soil.angular_distortion_limit_ratio>0:
            out.append(_comparison(n+' / '+m,'Inclinação da corda entre centros (MEF)',d/(1000*distance),1/soil.angular_distortion_limit_ratio,'rad',ref,note+' Inclinação da corda, não distorção angular descontada da rotação rígida.'))
    return out


def bearing_checks(case, pads, depths, soil, *, explicit_da1=False):
    """Reuse Annex D / declared qRd routines only for rectangular physical bases."""
    if case.status!='VERIFICAR' or case.kind!='ELU':return []
    ref='NP EN 1997-1:2010 §6.5.2 e Anexo D'
    out=[]; lookup={p.name:p for p in pads}; grouped={}
    for r in case.contact_points:grouped.setdefault(r['pad'],[]).append(r)
    combo='C2' if case.case.endswith(' C2 G_A2') else 'C1' if case.case.endswith((' C1 G_fav',' C1 G_unf')) else None
    for p in case.pads:
        name=p.name; geo=lookup.get(name); rows=grouped.get(name,[])
        try:
            if not combo:raise ValueError('Combinação DA1 não identificada.')
            if geo is None or geo.footprint_local is not None:raise ValueError('União/contorno não retangular: não usar área da caixa envolvente.')
            if not rows:raise ValueError('Reacções de contacto ausentes.')
            vals=[tuple(float(r[k]) for k in ('x_m','y_m','soil_R_kN','soil_Rx_kN','soil_Ry_kN')) for r in rows]
            if any(not all(isfinite(x) for x in v) or v[2]<0 for v in vals):raise ValueError('Reacções inválidas.')
            N=sum(v[2] for v in vals)
            if N<=0:raise ValueError('Sem compressão no solo; avaliar levantamento e transferência, não capacidade retangular.')
            if abs(N-p.R_soil_kN)>max(1e-6,1e-7*N):raise ValueError('Resultante nodal não coincide com reacção da base.')
            theta=radians(geo.angle_deg);c,s=cos(theta),sin(theta)
            X=sum((v[0]-geo.x)*v[2] for v in vals)/N;Y=sum((v[1]-geo.y)*v[2] for v in vals)/N
            ex,ey=c*X+s*Y,-s*X+c*Y
            B,L=geo.B-2*abs(ex),geo.L-2*abs(ey)
            if min(B,L)<=0:raise ValueError('Área efectiva não positiva.')
            Hx=sum(v[3] for v in vals);Hy=sum(v[4] for v in vals)
            hb,hl=c*Hx+s*Hy,-s*Hx+c*Hy
            note=('Ações DA1 identificadas; conferir fatores de origem. ' if explicit_da1 else 'ELU genéricas; C1/C2 são cenários, não DA1 demonstrada. ')+ 'Reacções redistribuídas do modelo; verificar interação geotécnica e validade da resistência.'
            if is_estimated_elu(soil):
                q=estimated_elu_comparison(soil,N,geo.B,geo.L,ex,ey,depths.get(name))
                row=_comparison(name,"Capacidade ao carregamento — qRd estimado",q["q_ed_kpa"],q["q_rd_kpa"],"kPa","Hipótese do projetista; EC7 §6.5.2 como enquadramento",note+" "+q["note"])
                row["resistance_basis"]="estimated"
                row["area_effective_m2"]=q["area_effective_m2"]
                out.append(row)
            elif is_uls_limit(soil):
                validate_limit(soil)
                q=qrd_comparison(soil,combo,N,geo.B,geo.L,ex,ey)
                if not q['applicable'] or not q['documented']:raise ValueError('qRd sem fonte ou âmbito para esta combinação.')
                out.append(_comparison(name,'Capacidade ao carregamento — qRd declarado',q['q_ed_kpa'],q['q_rd_kpa'],'kPa',ref,note))
            elif is_analytical(soil):
                if name not in depths:raise ValueError('Profundidade não definida.')
                conditions=('drained','undrained') if soil.analysis_mode=='both' else (soil.analysis_mode,)
                for cond in conditions:
                    r=inclined_bearing_screen(0,B,L,N,hb,hl,soil,combo,cond,depths[name])
                    if r.Rd_inclined_kN is None:
                        out.append(_pending(name,'Capacidade — '+cond,ref,r.note))
                    else:out.append(_comparison(name,'Capacidade — '+cond,N,r.Rd_inclined_kN,'kN',ref,note+' '+r.note))
            else:raise ValueError('σadm ELS não determina resistência ELU; fornecer qRd ou parâmetros geotécnicos.')
        except (ValueError,TypeError,KeyError,OverflowError,ArithmeticError) as exc:
            out.append(_pending(name,'Capacidade ao carregamento',ref,str(exc)))
    return out
