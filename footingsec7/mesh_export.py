"""Exportação inspecionável de malha 3D experimental FootingsEC7.

A exportação de geometria (sem solver) é sempre permitida, mas resultados
numéricos (pressões e deslocamentos) apenas quando OpenSeesPy REAL foi
executado e o resultado foi assinalado ``executed=True``.

Formatos:
- VTK Legacy ASCII / UNSTRUCTURED_GRID para ParaView;
- PNG com pré-visualização 3D da malha, requer matplotlib.
"""
from __future__ import annotations

from math import isfinite
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .opensees_3d import Mesh3D, OpenSees3DResult


def _extract_fields(mesh: 'Mesh3D', result: 'OpenSees3DResult | None'):
    if result is None:
        return None
    if not result.executed:
        raise ValueError('Não é permitido exportar pressões/deformações sem execução real do OpenSeesPy.')
    if len(result.mesh_data) != len(mesh.nodes):
        raise ValueError('Malha e resultados têm número de nós incompatível.')
    fields = []
    for node, vals in zip(mesh.nodes, result.mesh_data):
        x, y, q, settlement_mm, pad = vals
        if not all(isfinite(float(v)) for v in (x,y,q,settlement_mm)):
            raise ValueError('Valores não finitos na solução MEF 3D.')
        if abs(node.x-x)>1e-8 or abs(node.y-y)>1e-8 or node.pad!=pad:
            raise ValueError('As coordenadas ou identificação da sapata diferem entre malha e resultado.')
        if q < -1e-8:
            raise ValueError('Pressão negativa incompatível com contacto sem tração.')
        fields.append((max(0.,float(q)),float(settlement_mm)))
    return fields


def write_vtk_3d(mesh: 'Mesh3D', destination: str | Path,
                 result: 'OpenSees3DResult | None' = None,
                 offset_xy: tuple[float,float] = (0.,0.)) -> Path:
    """Escreve malha QUAD do OpenSees para ParaView (*.vtk).

    ``result=None`` exporta SOMENTE a geometria. Quando há resultado
    numérico executado, inclui pressão [kPa] e assentamento [mm].
    """
    from .opensees_3d import check_mesh
    check_mesh(mesh)
    ox,oy = (float(x) for x in offset_xy)
    if not isfinite(ox) or not isfinite(oy):
        raise ValueError('Origem global inválida.')
    fields = _extract_fields(mesh, result)
    target = Path(destination)
    if target.suffix.lower() != '.vtk':
        raise ValueError('O ficheiro VTK deve ter extensão .vtk.')
    target.parent.mkdir(parents=True, exist_ok=True)
    beam = mesh.beam_line_xy
    added = 2 if beam is not None else 0
    lines = ['# vtk DataFile Version 3.0',
             'FootingsEC7 — geometria de fundações (verificar se dados MEF existem)', 'ASCII',
             'DATASET UNSTRUCTURED_GRID',
             f'POINTS {len(mesh.nodes)+added} float']
    lines.extend(f'{n.x+ox:.12g} {n.y+oy:.12g} {n.z:.12g}' for n in mesh.nodes)
    if beam is not None:
        lines.extend(f'{pt[0]+ox:.12g} {pt[1]+oy:.12g} 0' for pt in beam)
    lines.append(f'CELLS {len(mesh.quads)+1} {len(mesh.quads)*5+3}')
    known = {n.tag:i for i,n in enumerate(mesh.nodes)}
    lines.extend('4 '+' '.join(str(known[t]) for t in quad[1:]) for quad in mesh.quads)
    if beam is None:
        lines.append('2 '+str(known[mesh.centers[0]])+' '+str(known[mesh.centers[1]]))
    else:
        lines.append(f'2 {len(mesh.nodes)} {len(mesh.nodes)+1}')  # VTK_LINE — eixo real
    lines.append(f'CELL_TYPES {len(mesh.quads)+1}')
    lines.extend('9' for _ in mesh.quads)  # VTK_QUAD
    lines.append('3')  # VTK_LINE (viga)
    lines.append(f'CELL_DATA {len(mesh.quads)+1}')
    lines.extend(['SCALARS sapata int 1', 'LOOKUP_TABLE default'])
    lines.extend(str(q[0]+1) for q in mesh.quads)
    lines.append('0')  # viga (não é sapata)
    lines.append(f'POINT_DATA {len(mesh.nodes)+added}')
    lines.extend(['SCALARS sapata_no int 1', 'LOOKUP_TABLE default'])
    lines.extend(str(n.pad+1) for n in mesh.nodes)
    lines.extend('0' for _ in range(added))
    if fields is not None:
        lines.extend(['SCALARS pressao_kPa float 1', 'LOOKUP_TABLE default'])
        lines.extend(f'{q:.12g}' for q,w in fields)
        lines.extend('nan' for _ in range(added))  # no soil pressure at graphical beam endpoints
        lines.extend(['SCALARS assentamento_mm float 1', 'LOOKUP_TABLE default'])
        lines.extend(f'{w:.12g}' for q,w in fields)
        lines.extend('nan' for _ in range(added))
    target.write_text('\n'.join(lines)+'\n', encoding='utf-8')
    return target


def plot_mesh_3d(mesh: 'Mesh3D', destination: str | Path,
                 result: 'OpenSees3DResult | None' = None,
                 offset_xy: tuple[float,float] = (0.,0.)) -> Path:
    """Pré-visualização 3D estática; não requer nem simula o OpenSeesPy."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fields = _extract_fields(mesh,result)
    ox,oy=(float(v) for v in offset_xy)
    if not isfinite(ox) or not isfinite(oy):
        raise ValueError('Origem global inválida.')
    points = {n.tag: (n.x+ox,n.y+oy,n.z) for n in mesh.nodes}
    fig=plt.figure(figsize=(10,5.8))
    ax=fig.add_subplot(111, projection='3d')
    for idx in (0,1):
        quads = [q for q in mesh.quads if q[0]==idx]
        polys = [[points[k] for k in q[1:]] for q in quads]
        pc=Poly3DCollection(polys,facecolor=('#9db2c5' if idx==0 else '#c7d4e2'),
                            edgecolor='#446078',linewidth=.6,alpha=.6)
        ax.add_collection3d(pc)
    centers={n.tag:n for n in mesh.nodes}
    a,b=(centers[t] for t in mesh.centers)
    e0,e1=mesh.beam_line_xy or ((a.x,a.y),(b.x,b.y))
    ax.plot([e0[0]+ox,e1[0]+ox],[e0[1]+oy,e1[1]+oy],[0.,0.],color='#ad7138',linewidth=6,label='Eixo da viga (geométrico)')
    ax.scatter([e0[0]+ox,e1[0]+ox],[e0[1]+oy,e1[1]+oy],[0.,0.],color='#1e5fa2',s=45,zorder=3)
    for p,c in zip(mesh.pads,(a,b)):
        ax.text(c.x+ox,c.y+oy,.02,p.name,fontsize=9)
    ax.set_xlabel('X global (m)')
    ax.set_ylabel('Y global (m)')
    ax.set_zlabel('Z (m)')
    ax.set_zlim(-.15,.18)
    ax.view_init(elev=25,azim=-65)
    ax.set_title('FootingsEC7 | modelo geométrico MEF 3D' +
                 (' — com resultados' if fields is not None else ' — SEM cálculo OpenSeesPy'))
    if fields is not None:
        xx=[n.x+ox for n in mesh.nodes]; yy=[n.y+oy for n in mesh.nodes]
        q=[v[0] for v in fields]
        scat=ax.scatter(xx,yy,[-.02]*len(xx),c=q,cmap='viridis',s=10)
        fig.colorbar(scat,ax=ax,shrink=.6,label='Pressão de contacto (kPa)')
    xlim=[n.x+ox for n in mesh.nodes]; ylim=[n.y+oy for n in mesh.nodes]
    ax.set_xlim(min(xlim)-.2,max(xlim)+.2)
    ax.set_ylim(min(ylim)-.2,max(ylim)+.2)
    fig.tight_layout()
    target=Path(destination)
    target.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(target,dpi=160)
    plt.close(fig)
    return target
