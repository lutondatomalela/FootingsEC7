"""R03C settings generation. Nothing inferred from case numbers or node roles.
Proposed load patches must be reviewed by the engineer before use.
"""
import math
from copy import deepcopy
import numpy as np
from shapely.geometry import box,Point,LineString
from shapely.affinity import rotate,translate
from .r03c_registry import read_registry
from .r03c_project import reference_variants
from .r03c_design_workflow import uniform_candidates,regions_from_pads

FIELDS=(
 ('elu_selection','Combinações ELU (IDs/intervalos)'),
 ('step','Passo da malha monolítica (m)'),
 ('single_divisions','Divisões por direção nas sapatas isoladas'),
 ('Ecm_MPa','Módulo elástico para sapatas independentes (MPa)'),
 ('nu','Coeficiente de Poisson das sapatas independentes'),
 ('ks_kN_m3','Módulo vertical das sapatas independentes (kN/m³)'),
 ('fill_thickness_cap_m','Limite de espessura para aterro (m)'),
 ('grade_above_top_m','Cota inicial acima do topo (m)'),
 ('blinding_m','Espessura de regularização (m)'),
 ('fck','Resistência característica do betão (MPa)'),
 ('fyk','Tensão característica de cedência do aço (MPa)'),
 ('fcd','Resistência de cálculo do betão (MPa)'),
 ('fyd','Tensão de cálculo do aço (MPa)'),
 ('E','Módulo elástico do betão para secções (MPa)'),
 ('Es','Módulo elástico do aço (MPa)'),
 ('fct','Resistência média à tração (MPa)'),
 ('sigma_c_C','Limite tensão betão CAR (MPa)'),
 ('sigma_c_QP','Limite tensão betão QP (MPa)'),
 ('sigma_s_C','Limite tensão aço CAR (MPa)'),
 ('wk_QP','Limite de fendas QP (mm)'),
 ('pressure_CAR_kPa','Limite pressão CAR (kPa)'),
 ('pressure_ELU_kPa','Limite pressão ELU adotado (kPa)'),
 ('settlement_QP_mm','Limite assentamento QP (mm)'),
 ('cover_mm','Recobrimento para catálogo (mm)'),
 ('diameters','Diâmetros do catálogo (mm, separados por espaço)'),
 ('spacings','Espaçamentos do catálogo (mm, separados por espaço)'),
)
def proposed_values(project):
    g=project.get('geometry',{});m=project.get('materials',{});soil=project.get('soil',{});s=project.get('independent_mef_settings',{})
    fck=m.get('fck');fyk=m.get('fyk')
    E=22000*((float(fck)+8)/10)**.3 if fck else None
    fcd=float(fck)*m['alpha_cc']/m['gamma_c'] if fck and m.get('gamma_c') and 'alpha_cc' in m else None
    fyd=float(fyk)/m['gamma_s'] if fyk and m.get('gamma_s') else None
    return dict(step=.30,single_divisions=12,Ecm_MPa=E,nu=.2,ks_kN_m3=s.get('ks_kN_m3'),blinding_m=.05,fck=fck,fyk=fyk,fcd=fcd,fyd=fyd,E=E,Es=200000,fct=.3*float(fck)**(2/3) if fck and float(fck)<=50 else None,sigma_c_C=float(fck)*m.get('concrete_stress_limit_ratio',.6) if fck else None,sigma_c_QP=.45*float(fck) if fck else None,sigma_s_C=float(fyk)*m.get('steel_stress_limit_ratio',.8) if fyk else None,wk_QP=m.get('crack_width_limit_mm'),pressure_CAR_kPa=soil.get('sigma_adm_kpa') or None,pressure_ELU_kPa=soil.get('q_rd_kpa') or None,cover_mm=float(g['c_nom'])*1000 if g.get('c_nom') else None,diameters='16 20',spacings='125 150')


def _global_patch(a):
    if a.get('confirmed_independent') is not True:
        raise ValueError('Apoio pontual sem confirmação de independência.')
    try:
        x,y=a['xyz'][:2]
        b,l=a['bx'],a['ly']
        if not all(type(v) in (float,int) and math.isfinite(v) for v in (x,y,b,l)) or min(b,l)<=0:
            raise ValueError
        if a['shape']=='rectangular':
            return box(x-b/2,y-l/2,x+b/2,y+l/2)
        if a['shape']=='circular' and b==l:
            return Point(x,y).buffer(b/2,quad_segs=32)
    except (KeyError,ValueError,TypeError):
        pass
    raise ValueError(f"Secção ou coordenadas inválidas no apoio {a.get('node','?')}.")


def proposed_patches(plan,*,point_axes_global=False):
    """Use declared physical sections, never infer an independent column from a node ID.
    Incomplete geometries are deliberately left without patches.
    """
    out={}
    for n,e in plan.entries.items():
        p=plan.pads[n];a=p['angle_deg'];g=[]
        def transform(z):return translate(rotate(z,a,origin=(0,0)),p['x'],p['y'])
        def column(x,y,b,l,shape):
            if min(b,l)<=0 or shape not in ('rectangular','circular'):raise ValueError('Invalid physical column geometry')
            return transform(Point(x,y).buffer(b/2,quad_segs=32) if shape=='circular' else box(x-b/2,y-l/2,x+b/2,y+l/2))
        if e['kind']=='isolated':
            q=e['geometry']
            if 'bx' in q and 'ly' in q:g.append(column(q['column_offset_x'],q['column_offset_y'],q['bx'],q['ly'],q.get('column_shape','rectangular')))
        elif e['kind']=='combined':
            for q in e['extended']['supports']:
                if 'bx' not in q or 'ly' not in q:g=[];break
                g.append(column(q['x'],q['y'],q['bx'],q['ly'],q.get('shape','rectangular')))
        else:
            for q in e['extended']['walls']:
                if 'thickness' not in q or q['thickness']<=0:g=[];break
                l=LineString([(q['x1'],q['y1']),(q['x2'],q['y2'])])
                if l.length<=1e-10:g=[];break
                g.append(transform(l.buffer(q['thickness']/2,cap_style='flat')))
            # Explicit auxiliary/end point loads do not imply additional columns.
            # Confirm independent point physical sections manually if present.
            if e.get('confirmed_point_supports'):
                if point_axes_global is True and g:
                    g.extend(_global_patch(a) for a in e['confirmed_point_supports'])
                else:
                    g=[]
        if g:out[n]=[v.wkt for v in g]
    return out


def build_settings(project,values,*,generate_patches=False,generate_cages=True,point_axes_global=False):
    def num(k,zero=False):
        try:v=float(str(values[k]).replace(',','.'))
        except (KeyError,ValueError,TypeError):raise ValueError('Preencher: '+k) from None
        if not math.isfinite(v) or v<0 or (v==0 and not zero):raise ValueError('Valor inválido: '+k)
        return v
    def series(k):
        try:v=[float(x.replace(',','.')) for x in str(values[k]).split()]
        except ValueError:raise ValueError('Lista inválida: '+k) from None
        if not v or not all(math.isfinite(x) and x>0 for x in v):raise ValueError('Lista inválida: '+k)
        return v
    el=str(values.get('elu_selection','')).strip();cases,variants=reference_variants(project,elu_selection=el)
    if not {'ELU','ELS_C','ELS_QP'}<=set(v.kind for v in variants):raise ValueError('O estudo requer ELU, ELS-CAR e ELS-QP.')
    div=num('single_divisions')
    if div!=int(div) or not 2<=div<=100:raise ValueError('Divisões da malha: inteiro entre 2 e 100.')
    props={k:num(k,zero=k=='nu') for k in ('Ecm_MPa','nu','ks_kN_m3')}
    plan=read_registry(project,standalone_properties=props)
    for k in ('kt_kN_m3','mu'):
        v=float(project['independent_mef_settings'][k])
        if not math.isfinite(v) or v<0 or (k=='kt_kN_m3' and v==0):raise ValueError('Parâmetro solo inválido no projeto: '+k)
    fck=num('fck');fyk=num('fyk')
    if fck>50:raise ValueError('Modelo de referência limitado a betão de resistência normal (fck <= 50 MPa).')
    cap=num('fill_thickness_cap_m',True)
    if cap>project['geometry']['D']:raise ValueError('Limite de espessura para aterro superior à profundidade D.')
    out=dict(standalone_properties=props,mesh_sets={'Base':[dict(names=n,step=num('step'),single_divisions=int(div)) for n in plan.components]},elu_selection=el,fill_thickness_cap_m=cap,material={k:num(k) for k in ('fcd','fyd','E','Es','fct')},fck=fck,fyk=fyk,limits={k:num(k) for k in ('sigma_c_C','sigma_c_QP','sigma_s_C','wk_QP')},ground_limits={k:num(k) for k in ('pressure_CAR_kPa','pressure_ELU_kPa','settlement_QP_mm')},grade_above_top_m=num('grade_above_top_m',True),blinding_m=num('blinding_m',True))
    if point_axes_global and not generate_patches:
        raise ValueError('Ative também a proposta de áreas físicas.')
    out['load_patches_wkt']=proposed_patches(plan,point_axes_global=point_axes_global) if generate_patches else {}
    if point_axes_global is True:
        out['point_patch_axes']='global_xy'
    out['design']={}
    if generate_cages:
        u=dict(cover_mm=num('cover_mm'),diameters=series('diameters'),spacings=series('spacings'),max_candidates=500)
        for n,r in regions_from_pads(plan.pads).items():
            uniform_candidates(r.h_m*1000,u['cover_mm'],u['diameters'],u['spacings'],max_candidates=u['max_candidates'])
            out['design'][n]=dict(uniform_catalogue=deepcopy(u),asw_by_direction={'X':0,'Y':0})
    return out
