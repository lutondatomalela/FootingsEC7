"""Read-only mesh comparison. Never substitutes the selected analysis mesh."""
import numpy as np
from .r03c_quality import improve, measure
import shapely
from .r03c_geometry import mesh_component
from .r03c_registry import read_registry


def review(project,settings,emit):
    plan=read_registry(project,standalone_properties=settings.get('standalone_properties'))
    groups={tuple(names) for names in plan.components}
    if not settings['mesh_sets']:
        raise ValueError('Sem malhas configuradas.')
    original_ok=True
    for level,rows in settings['mesh_sets'].items():
        if len(rows)!=len(groups) or {tuple(row['names']) for row in rows}!=groups:
            raise ValueError('A configuração deve incluir cada grupo uma vez.')
        for row in rows:
            names=row['names']
            step=row['step']
            shift=tuple(row.get('grid_shift',(0.,0.)))
            ref=row.get('refinement_wkt')
            ref=shapely.from_wkt(ref) if ref is not None else None
            emit(f"Malha {level} | {', '.join(names)}")
            trials=[shift]
            if any(len(g)>1 and set(g)<=set(names) for g in plan.plate_groups):
                trials.extend(tuple(x) for x in row.get('review_shifts',[
                    (round(step*.1,6),round(-step*.1,6)),
                    (round(-step*.1,6),round(step*.1,6)),
                    (round(step*.2,6),round(step*.2,6))]))
            valid=[]
            candidates=[]
            for i,trial in enumerate(dict.fromkeys(trials)):
                label='Atual' if i==0 else 'Alternativa'
                try:
                    m=mesh_component(plan.pads,plan.plate_groups,names,step=step,
                        refinement=ref,grid_shift=trial,single_divisions=row.get('single_divisions',12))
                except (ValueError,shapely.errors.GEOSException) as exc:
                    emit(f'{label} {trial} m | rejeitada | {exc}')
                    if i==0:
                        original_ok=False
                    continue
                tri=m.xy[m.faces]
                side=np.linalg.norm(tri-np.roll(tri,1,axis=1),axis=2).max(axis=1)
                height=2*m.area/side
                ratio=float((side/height).max())
                valid.append((ratio,-float(height.min()),i,trial))
                emit(f'{label} {trial} m | {len(tri)} triângulos | altura mínima '
                     f'{1000*height.min():.6g} mm | razão máxima lado/altura {ratio:.6g}')
                try:
                    candidate,changes=improve(m,threshold=10)
                    _,after=measure(candidate.xy,candidate.faces)
                except ValueError as exc:
                    emit(f'Simulação de diagonais indisponível | {exc}')
                    continue
                count=int((side/height>50).sum())
                candidates.append((float(after.max()),i,trial))
                emit(f'Simulação de {len(changes)} trocas interiores | razão máxima {after.max():.6g} | triângulos com razão > 50 antes e depois: {count} / {int((after>50).sum())}')
            if len(candidates)>1:
                emit(f'Menor razão após trocas simuladas | deslocamento da grelha {list(min(candidates)[2])} m | não aplicado')
            if len(valid)>1:
                emit(f'Menor razão máxima lado/altura | grid_shift = {list(min(valid)[3])} m')
    emit('Comparação geométrica apenas. Não comprova convergência. Configuração preservada.')
    return original_ok
