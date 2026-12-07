"""Operações de implantação no plano global XY (v1.14.0)."""
from __future__ import annotations
import math
from typing import Any, Dict, Sequence, Tuple
import numpy as np
from .data import CalculationError


def strip_axis_from_nodes(ids: Sequence[str], coords: Dict[str, Dict[str, Any]], tolerance: float = 0.02):
    """Ajusta uma reta a um conjunto de nós por componentes principais.

    Geometria da parede: eixo longitudinal local y ao longo da reta; x
    transversal perpendicular. Não cria carregamentos nem verificações EC2.
    Rejeita agrupamentos que não constituam uma parede aproximadamente reta.
    """
    nodes = list(dict.fromkeys(str(n) for n in ids))
    if len(nodes) < 2:
        raise CalculationError('Para orientar a sapata corrida selecione pelo menos dois nós.')
    absent=[n for n in nodes if n not in coords]
    if absent:
        raise CalculationError('Coordenadas em falta para nós: '+', '.join(absent[:10]))
    points = np.asarray([(float(coords[n]['x']),float(coords[n]['y'])) for n in nodes],dtype=float)
    if not np.isfinite(points).all():
        raise CalculationError('Coordenadas dos nós inválidas.')
    average=points.mean(axis=0)
    centered=points-average
    eigenvalues,eigenvectors=np.linalg.eigh(centered.T @ centered)
    axis=eigenvectors[:,int(np.argmax(eigenvalues))]
    # Orientação determinística do eixo local y; não depende da ordem de clique.
    k=int(np.argmax(np.abs(axis)))
    if axis[k]<0:axis=-axis
    transverse=np.array([axis[1],-axis[0]])  # perpendicular local x
    yproj=centered @ axis
    xproj=centered @ transverse
    spread=float(np.max(yproj)-np.min(yproj))
    residual=float(np.max(np.abs(xproj)))
    if spread<0.10:
        raise CalculationError('Nós insuficientemente separados para definir uma sapata corrida.')
    if residual>tolerance:
        raise CalculationError(f'Os nós não definem uma única parede reta: desvio transversal máximo {residual:.3f} m (limite {tolerance:.3f} m). Divida em troços.')
    origin=average + axis*float((yproj.min()+yproj.max())/2)
    return {'origin_x':float(origin[0]),'origin_y':float(origin[1]),
            'axis_y_x':float(axis[0]),'axis_y_y':float(axis[1]),
            'axis_x_x':float(transverse[0]),'axis_x_y':float(transverse[1]),
            'azimuth_deg':math.degrees(math.atan2(float(axis[1]),float(axis[0]))),
            'length_m':spread,'max_offset_m':residual}


def strip_to_global(placement:Dict[str,float],x:float,y:float) -> Tuple[float,float]:
    return (placement['origin_x']+x*placement['axis_x_x']+y*placement['axis_y_x'],
            placement['origin_y']+x*placement['axis_x_y']+y*placement['axis_y_y'])
