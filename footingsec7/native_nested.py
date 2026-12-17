"""Audit-only top-aligned unions. Never attribute a common patch twice."""
import numpy as np
import shapely
from shapely.geometry import Polygon
from shapely.ops import unary_union
from .foundation_network import NetworkError
from .network_interfaces import boundary
from .native_soil_geometry import physical_soil_quadrature


def validate_groups(pads, beams, groups):
    by = {p.name:p for p in pads}
    owner = {}
    links = []
    for k, members in enumerate(groups):
        if len(members) < 2:
            raise NetworkError('União T3 sem membros suficientes.')
        for name in members:
            if name in owner or name not in by:
                raise NetworkError('Grupo de união inválido ou duplicado.')
            owner[name] = k
        if len({by[n].ks_kN_m3 for n in members}) != 1:
            raise NetworkError('Módulos de reação incompatíveis na união.')
    for beam in beams:
        if beam.start in owner and owner[beam.start] == owner.get(beam.end):
            raise NetworkError('Nervura interior fora do âmbito da união T3.')
    geometry = {p.name:Polygon(boundary(p)) for p in pads}
    for i,a in enumerate(pads):
        for b in pads[i+1:]:
            if geometry[a.name].intersection(geometry[b.name]).area <= 1e-8:
                continue
            if a.name not in owner or owner[a.name] != owner.get(b.name):
                raise NetworkError('Sobreposição fora da união declarada.')
            links.append((a.name,b.name))
    for members in groups:
        reached = {members[0]}
        while True:
            new = {n for a,b in links if a in reached or b in reached for n in (a,b)}
            if new <= reached:
                break
            reached.update(new)
        if reached != set(members):
            raise NetworkError('União sem sobreposição positiva conexa.')
    return links


def split_soil(pads, soil, groups):
    # Stable ties only label equal-property patches. They confer no individual
    # bearing resistance or per-member reaction on a physical union.
    used = Polygon()
    patches = [None]*len(pads)
    for i in sorted(range(len(pads)),key=lambda i:-pads[i].h):
        patches[i] = soil[i].difference(used)
        if patches[i].area <= 1e-9:
            raise NetworkError('Membro totalmente coberto na união.')
        used = used.union(soil[i])
    by = {p.name:i for i,p in enumerate(pads)}
    audit = []
    for names in groups:
        ids = [by[n] for n in names]
        total = sum(soil[i].area for i in ids)
        area = unary_union([soil[i] for i in ids]).area
        if abs(sum(patches[i].area for i in ids)-area)>1e-8:
            raise NetworkError('Área da união inconsistente.')
        audit.append(dict(members=list(names),area_sum_m2=total,area_union_m2=area,
                          area_overlap_removed_m2=total-area,
                          model='Topo comum, maior espessura na sobreposição',
                          individual_reactions=False))
    return patches,audit


def original_weights(xy,faces,soil,patches,weights):
    # Source audit uses each complete footprint. Soil reactions use disjoint
    # patches only. Reintegrate only footprints whose area has been clipped.
    original = weights.copy()
    fs = np.asarray(faces)
    cells = shapely.polygons(xy[fs])
    for i,poly in enumerate(soil):
        if abs(poly.area-patches[i].area)>1e-8:
            ids = np.flatnonzero(shapely.intersects(cells,poly))
            original[i] = physical_soil_quadrature(xy,fs[ids],[poly])[1][0]
    return original


def remove_overlap(pads,soil,patches,original,weights,sources,xy):
    area = [s for s in sources if s.shape=='area']
    if (len(area)!=len(pads) or {s.pad for s in area}!={p.name for p in pads}
            or any(s.source!='PESO_SAPATA_ATERRO_MENOS_IMPULSAO'
                   or any((s.Hx_kN,s.Hy_kN,s.Mx_kNm,s.My_kNm,s.Mz_kNm)) for s in area)):
        raise NetworkError('Ações distribuídas incompatíveis com a união.')
    forces = {s.pad:s.N_kN for s in area}
    q = np.array([forces[p.name]/poly.area for p,poly in zip(pads,soil)])
    removed = q @ (original-weights)
    expected = np.zeros(3)
    for pressure,poly,patch in zip(q,soil,patches):
        for sign,g in ((1,poly),(-1,patch)):
            expected += sign*pressure*g.area*np.array([1.,g.centroid.y,-g.centroid.x])
    actual = np.r_[removed.sum(),removed@xy[:,1],-removed@xy[:,0]]
    if not np.allclose(expected,actual,atol=1e-7,rtol=1e-9):
        raise NetworkError('Resultante da sobreposição inconsistente.')
    return removed,actual.tolist()
