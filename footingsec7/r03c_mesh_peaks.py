"""Read-only peak diagnostics from the recovered OpenSees shell results."""
import numpy as np


def mesh_peaks(analyses):
    rows=[]
    for level,project in analyses.items():
        for component in project['components']:
            result=component['analysis']
            if 'stress' not in result:
                continue
            mesh=result['mesh']
            stress=np.asarray(result['stress'])
            if stress.shape!=(len(result['variants']),len(mesh.faces),3,8) or not np.isfinite(stress).all():
                raise ValueError('Resultados de casca incompletos ou não finitos.')
            centers=mesh.xy[mesh.faces].mean(axis=1)+mesh.origin
            for state,values in zip(result['variants'],stress):
                for k,field in enumerate(('Mx','My','Mxy','Vx','Vy'),3):
                    a=values[:,:,k]
                    i,j=np.unravel_index(abs(a).argmax(),a.shape)
                    rows.append(dict(group=list(component['names']),mesh=level,case=state['case'],
                        kind=state['kind'],variant=state['tag'],component=field,
                        unit='kN·m/m' if k<6 else 'kN/m',signed=float(a[i,j]),
                        triangle=int(i)+1,point=int(j)+1,triangles=len(centers),
                        center_x_m=float(centers[i,0]),center_y_m=float(centers[i,1]),
                        relaxed=state['relaxed'],design_eligible=False))
    return rows
