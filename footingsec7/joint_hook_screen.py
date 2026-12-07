"""Conditional single-bar 90-degree hook study inside a convex pad.
No physical force assignment, cage layout, node or STM acceptance. Units m/mm/MPa/N.
"""
from dataclasses import replace
from math import ceil, floor, pi, isfinite
import numpy as np
from shapely.geometry import Point, LineString
from .foundation import concrete_properties
from .joint_port_geometry import _xy, _unit
from .network_beam_anchorage import connected_ray_length


def screen_hooks(base, column, node_xy, span_direction, *, width_mm, height_mm,
                 cover_mm, beam_cover_mm, phi_mm, mat, spacing_mm, stirrup_mm,
                 other_phi_mm, offsets=7, centered_group=False):
    """Sample parallel axes; start at their *span-facing* column intersection.

    Search mandrils in 5 mm increments, assume full tensile stress at bend,
    eta1=.7, alpha=1, no exemption of (8.1), reserve opposite layer and gap.
    Identical mirrored vertical paths are possible in the nominal prism only.
    Spacing, stirrup and layer are hypothetical, not verified cage details.
    """
    vals=(width_mm,height_mm,cover_mm,beam_cover_mm,phi_mm,spacing_mm,stirrup_mm,other_phi_mm)
    if not all(isfinite(float(x)) and x>0 for x in vals) or phi_mm>32 or not isinstance(offsets,int) or not 1<=offsets<=101:
        raise ValueError('Parâmetros geométricos inválidos.')
    p=_xy(node_xy); u=-_unit(span_direction); v=np.array([-u[1],u[0]])
    for poly in (base,column):
        if poly.geom_type!='Polygon' or poly.is_empty or not poly.is_valid or not poly.equals(poly.convex_hull):
            raise ValueError('Domínio convexo obrigatório.')
    if not base.buffer(1e-8).covers(column) or not column.buffer(1e-8).covers(Point(p)):
        raise ValueError('Pilar não contido ou nó inválido.')
    if not all(isfinite(float(x)) and x>0 for x in (mat.fck,mat.fyk,mat.gamma_c,mat.gamma_s,mat.alpha_cc,mat.max_aggregate_mm)):
        raise ValueError('Materiais inválidos.')
    phi=phi_mm; r=phi/2; c=max(cover_mm,beam_cover_mm); a=pi*phi**2/4
    props=concrete_properties(mat)
    fcd=concrete_properties(replace(mat,fck=min(mat.fck,55.)))['fcd']
    fbd=2.25*.7*concrete_properties(replace(mat,fck=min(mat.fck,60.)))['fctd']
    gap=max(20.,mat.max_aggregate_mm+5,phi,other_phi_mm)
    z0=c+r+stirrup_mm; zmax=height_mm-c-r-other_phi_mm-gap-stirrup_mm
    vertical=zmax-z0
    half=width_mm/2-beam_cover_mm-stirrup_mm-r
    safe=base.buffer(-(cover_mm+r)/1000,join_style=2)
    length=max(float(np.linalg.norm(_xy(q)-p)) for q in base.exterior.coords)+width_mm/1000+1.
    ab=min(spacing_mm/2,cover_mm+r)
    min_mandrel=(4 if phi<=16 else 7)*phi; min_len=max(10*phi,100.)
    rows=[]; options=[]
    if half>=0 and not safe.is_empty and spacing_mm-phi>=gap and vertical>0:
        count=floor(2*half/spacing_mm+1e-10)+1
        axes=(np.arange(count)-(count-1)/2)*spacing_mm if centered_group else (np.linspace(-half,half,offsets) if offsets>1 else [0.])
        for t in axes:
            opts={}
            q=p+v*t/1000; line=LineString([q-length*u,q+length*u]); chord=column.intersection(line)
            row=dict(offset_mm=float(t),candidate=None,reason='Eixo não atravessa o pilar.')
            if chord.geom_type=='LineString' and chord.length>1e-9:
                start=min((np.array(x) for x in chord.coords),key=lambda x:float((x-q)@u))
                row['start_xy_m']=start.tolist();row['reason']='Face de início fora do domínio coberto.'
                if safe.buffer(1e-9).covers(Point(start)):
                    run=connected_ray_length(safe,start,u)*1000
                    row.update(straight_run_mm=run,reason='Sem dobra com cauda e comprimento mínimos.')
                    # Endpoint of quarter circle is radius beyond tangent; both
                    # arc coordinates monotonic, hence in convex covered chord.
                    max_radius=min(run,vertical-5*phi)
                    for mandrel in range(5*ceil(min_mandrel/5),5*floor((2*max_radius-phi)/5)+1,5):
                        radius=(mandrel+phi)/2; straight=run-radius; tail=vertical-radius
                        path=straight+pi*radius/2+tail
                        if min(straight,tail-5*phi,path-min_len)<-1e-8:continue
                        limits=dict(steel=props['fyd'],bond=4*fbd*path/phi,
                                    bend=mandrel*fcd/(1/ab+1/(2*phi))/a)
                        sig=min(limits.values())
                        cand=dict(mandrel_mm=mandrel,radius_mm=radius,straight_mm=straight,
                                  arc_mm=pi*radius/2,tail_mm=tail,path_mm=path,
                                  sigma_limit_MPa=sig,force_limit_kN=sig*a/1000,
                                  limits_MPa=limits,governing=min(limits,key=limits.get),
                                  tangent_xy_m=(start+u*straight/1000).tolist(),
                                  end_xy_m=(start+u*run/1000).tolist())
                        opts[mandrel]=cand
                        if row['candidate'] is None or sig>row['candidate']['sigma_limit_MPa']+1e-9:
                            row.update(candidate=cand,reason='Hipótese individual — não verificada.')
            rows.append(row);options.append(opts)
    good=[r for r in rows if r['candidate'] is not None]
    group=None
    if centered_group and len(rows)>=2 and all(options):
        common=set.intersection(*(set(o) for o in options))
        if common:
            mandrel=max(sorted(common,reverse=True),key=lambda d:min(o[d]['sigma_limit_MPa'] for o in options))
            paths=[o[mandrel] for o in options]
            stress=min(c['sigma_limit_MPa'] for c in paths)
            group=dict(count=len(paths),mandrel_mm=mandrel,common_sigma_limit_MPa=stress,
                       equal_stress_force_sum_kN=len(paths)*stress*a/1000,paths=paths,
                       scope='Uma camada de eixos paralelos; hipótese de tensão igual, sem interação com outras armaduras.')
    return dict(phi_mm=phi,spacing_mm=spacing_mm,stirrup_mm=stirrup_mm,other_phi_mm=other_phi_mm,
                centered_group=centered_group,group=group,z_start_mm=z0,z_limit_mm=zmax,clear_gap_mm=gap,fbd_MPa=fbd,fcd_bend_MPa=fcd,
                fyd_MPa=props['fyd'],ab_mm=ab,rows=rows,feasible_axes=len(good),sampled_axes=len(rows),
                best=max(good,key=lambda r:r['candidate']['sigma_limit_MPa']) if good else None,
                status='POR VERIFICAR',adopted=False,
                scope='Hipótese de amarração a partir da face de entrada do pilar; não demonstra que essa seja a face resistente. Sem forças físicas por varão, montagem, confinamento, escoras/nós, ou adoção. Cauda 5φ: critério de estudo, não mínimo geral EC2.')
