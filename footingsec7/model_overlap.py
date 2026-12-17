"""Nominal concrete overlap of the actual MEF physical registry, once per mesh.
No change in actions or stiffness; z=0 is a modelling assumption, not a survey.
For same-height/density exterior prisms reuse the experimental union integrator.
"""
from math import hypot, isfinite
from shapely.geometry import Polygon, box
from shapely.affinity import affine_transform
from shapely.ops import unary_union
from .network_interfaces import boundary
from .network_concrete_weight import plan_weight
from .foundation_network import NetworkError


def audit_model_overlap(pads, beams):
    """Excludes incremental internal ribs from the exterior-beam ledger.

    Projected pairwise areas are not summed as a volume: triple overlaps would
    be counted twice. The area ledger uses union/difference; volume only under
    the common-height/density hypothesis. No correction is applied.
    """
    lookup = {p.name: p for p in pads}
    if not lookup or len(lookup) != len(pads):
        raise NetworkError('Sobreposição: cadastro físico de placas inválido.')
    footprints={p.name:Polygon(boundary(p)) for p in pads}
    plate = unary_union(list(footprints.values()))
    if not plate.is_valid or plate.is_empty:
        raise NetworkError('Sobreposição: união de placas inválida.')
    beams_ext = [b for b in beams if not b.internal_rib]
    names = [b.name or f'{b.start} — {b.end}' for b in beams_ext]
    if len(set(names)) != len(names):
        raise NetworkError('Sobreposição: identificação de vigas ambígua.')
    rows = []
    covered = plate
    # Deterministic allocation only for diagnostics, not structural ownership.
    for name,b in sorted(zip(names,beams_ext),key=lambda x:x[0]):
        a,p = lookup[b.start],lookup[b.end]
        x,y = (b.start_x,b.start_y) if b.start_node else (a.x,a.y)
        X,Y = (b.end_x,b.end_y) if b.end_node else (p.x,p.y)
        length = hypot(X-x,Y-y)
        if not all(isfinite(v) for v in (length,b.b,b.h)) or min(length,b.b,b.h)<=0:
            raise NetworkError('Sobreposição: secção ou comprimento inválido.')
        u,v=(X-x)/length,(Y-y)/length
        poly = affine_transform(box(0,-b.b/2,length,b.b/2),[u,-v,v,u,x,y])
        outside = poly.difference(plate)
        net = poly.difference(covered)
        p_overlap = max(0.,poly.area-outside.area)
        b_overlap = max(0.,outside.area-net.area)
        rows.append(dict(beam=name,start=b.start,end=b.end,nominal_area_m2=poly.area,
                         plate_overlap_m2=p_overlap,previous_beam_overlap_m2=b_overlap,
                         net_area_m2=net.area,plate_names=[name for name,footprint in footprints.items() if poly.intersection(footprint).area>1e-8]))
        covered=covered.union(poly)
    gross=sum(r['nominal_area_m2'] for r in rows)
    po=sum(r['plate_overlap_m2'] for r in rows)
    bo=sum(r['previous_beam_overlap_m2'] for r in rows)
    net=sum(r['net_area_m2'] for r in rows)
    if abs(gross-po-bo-net)>max(1e-7,1e-8*gross) or abs(covered.area-plate.area-net)>max(1e-7,1e-8*covered.area):
        raise NetworkError('Sobreposição: fecho do balanço de áreas falhou.')
    h=pads[0].h;gamma=pads[0].gamma_kN_m3
    common=all(abs(o.h-h)<=1e-8 and abs(o.gamma_kN_m3-gamma)<=1e-8 for o in (*pads,*beams_ext))
    no_ribs=len(beams_ext)==len(beams)
    data=dict(status='DIAGNÓSTICO — POR VERIFICAR',plate_count=len(pads),exterior_beams=len(rows),
              excluded_internal_ribs=len(beams)-len(rows),plate_area_m2=plate.area,
              beam_nominal_area_m2=gross,plate_overlap_m2=po,beam_overlap_m2=bo,net_beam_area_m2=net,
              union_area_m2=covered.area,common_height_density=common,volume_available=False,
              nominal_duplicate_volume_m3=None,nominal_duplicate_weight_kN=None,
              volume_reason='Cotas reais não demonstradas; áreas projetadas não são volumes.',
              scope='Hipótese geométrica dos prismas nominais; não altera peso, rigidez, contacto ou resistência.',
              allocation='Placas prioritárias, depois vigas por nome; atribuição geométrica, não estrutural.',beams=rows)
    if common and no_ribs and beams_ext and all(b.name for b in beams_ext):
        _,audit=plan_weight(pads,beams_ext)
        duplicate=audit['overlap_plate_volume_m3']+audit['overlap_beam_volume_m3']
        if abs(duplicate-(po+bo)*h)>max(1e-7,1e-8*duplicate):
            raise NetworkError('Sobreposição: comparação independente do volume incompatível.')
        data.update(volume_available=True,nominal_duplicate_volume_m3=duplicate,
                    nominal_duplicate_weight_kN=duplicate*gamma,
                    nominal_plate_volume_m3=audit['plate_volume_m3'],
                    nominal_beam_volume_m3=audit['nominal_beam_volume_m3'],
                    nominal_union_volume_m3=audit['union_volume_m3'],
                    volume_reason='Hipótese de planos médios coincidentes, altura e densidade comuns; confirmar cotas e peso realmente aplicado.')
    elif not beams_ext and no_ribs:
        data.update(volume_available=True,nominal_duplicate_volume_m3=0.,nominal_duplicate_weight_kN=0.,volume_reason='Sem vigas exteriores.')
    return data


OVERLAP_HEADERS=['Viga','Fundação inicial','Fundação final','Área nominal (m²)','Interseção com placas (m²)','Interseção com outras vigas fora das placas (m²)','Área líquida atribuída (m²)']


def overlap_rows(audit, name=None):
    for r in audit.get('beams',[]):
        if name is None or name in (r['beam'],r['start'],r['end'],*r['plate_names']):
            yield [r[k] for k in ('beam','start','end','nominal_area_m2','plate_overlap_m2','previous_beam_overlap_m2','net_area_m2')]


def overlap_summary(audit):
    return [[label,audit.get(k)] for k,label in (
        ('status','Estado'),('plate_count','Placas físicas'),('exterior_beams','Vigas exteriores'),
        ('excluded_internal_ribs','Nervuras internas excluídas'),('plate_overlap_m2','Área de sobreposição viga–placa (m²)'),
        ('beam_overlap_m2','Área de sobreposição viga–viga fora das placas (m²)'),
        ('nominal_duplicate_volume_m3','Volume nominal duplicado (m³)'),('nominal_duplicate_weight_kN','Peso nominal duplicado, sem fatores (kN)'),
        ('volume_reason','Hipótese volumétrica'),('allocation','Atribuição'),('scope','Limitação'))]


def audit_union_energy(cases, beams, weight_plan):
    """Elastic axial/bending energy in nominal overlapping beam footprints.

    This is only applicable to the experimental weight-by-union path, which
    exposes end forces corrected for nodal equivalent gravity. It restores
    the elastic end forces with the same consistent loads. Energy assigned
    to overlapping material is not a stiffness correction or proof of a
    physically duplicated energy; torsion and shear are outside this model.
    """
    from .network_overlap_energy import overlap_energy
    from shapely import wkt
    from shapely.errors import ShapelyError
    from math import isclose
    planned={b.name:(b,weight_plan[i]) for i,b in enumerate(beams)}
    if len(planned)!=len(beams):raise NetworkError('Energia: identificação de vigas ambígua.')
    records=[]
    for c in cases:
        row=dict(case=c.case,kind=c.kind,beam_count=len(planned),beams=[],missing=[],status='POR VERIFICAR')
        if c.status!='VERIFICAR':
            row['reason']='Caso sem aceitação numérica.';records.append(row);continue
        names=[b.get('name') for b in c.beam_actions]
        if len(set(names))!=len(names) or set(names)!=set(planned):
            row['reason']='Identidade das ações de viga incompatível.';records.append(row);continue
        for v in c.beam_actions:
            name=v['name'];b,p=planned[name]
            try:
                info=v.get('experimental_union_weight')
                if not info or v.get('internal_rib') or v.get('uniform_weight_kN_m') is not None:
                    raise NetworkError('Ações sem proveniência de peso por união.')
                if not isclose(v['span_m'],p['length'],rel_tol=1e-10,abs_tol=1e-8) or not wkt.loads(info['local_polygon_wkt']).equals_exact(p['polygon'],1e-8):
                    raise NetworkError('Geometria das ações incompatível com o plano de pesos.')
                factor=float(info['factor'])
                if not isclose(info['volume_weight_kN'],p['net_area']*p['density']*factor,rel_tol=1e-8,abs_tol=1e-7):
                    raise NetworkError('Peso aplicado incompatível.')
                e=overlap_energy(length=p['length'],width=b.b,height=b.h,E_MPa=b.Ecm_MPa,
                    net_polygon=p['polygon'],end_A=v['end_A'],end_B=v['end_B'],density=p['density'],factor=factor)
                row['beams'].append(dict(beam=name,**{k:e[k] for k in ('nominal_energy_kNm','overlap_energy_kNm','net_energy_kNm','overlap_fraction','reference_error_kNm','closure_error_kNm')}))
            except (ValueError,TypeError,KeyError,NetworkError,ArithmeticError,ShapelyError) as exc:
                row['missing'].append(dict(beam=name,reason=str(exc)))
        if not row['missing'] and len(row['beams'])==len(planned):
            row['nominal_energy_kNm']=sum(v['nominal_energy_kNm'] for v in row['beams'])
            row['overlap_energy_kNm']=sum(v['overlap_energy_kNm'] for v in row['beams'])
            row['net_energy_kNm']=sum(v['net_energy_kNm'] for v in row['beams'])
            row['overlap_fraction']=row['overlap_energy_kNm']/row['nominal_energy_kNm'] if row['nominal_energy_kNm']>1e-14 else None
            row['status']='DIAGNÓSTICO — POR VERIFICAR'
        else:row['reason']='Energia global não avaliada: registos de viga incompletos.'
        records.append(row)
    return dict(cases=records,scope='Energia elástica axial e flexão biaxial das vigas nominais (sem corte/torção), em variante de peso por união. Não é energia física duplicada demonstrada, nem correção de rigidez.',design_eligible=False)
