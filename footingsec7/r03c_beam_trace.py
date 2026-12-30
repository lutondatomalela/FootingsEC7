"""Section diagnostics for R03C, kN, m, MPa. No change to stiffness."""
from math import isfinite
from .r03c_output import beam_stations


def tension_peak(end_actions, length, b, h, weight, factor):
    """Gross elastic extreme fibre stress. N positive in tension.
    Each corner stress is quadratic in x. Check both ends and every
    stationary point, including the term from local lateral shear.
    """
    stations = beam_stations(end_actions,length,b,h,weight,factor)
    n,vy,vz,t,my,mz = map(float, stations[0][1])
    q = weight*b*h*factor
    wy, wz = b*h*h/6, h*b*b/6
    points = {0.,length}
    if q:
        for sign in (-1,1):
            x = (sign*vy*wy/wz-vz)/q
            if 0 < x < length:
                points.add(x)

    def state(x):
        m = my+vz*x+q*x*x/2
        z = mz-vy*x
        stress = (n/(b*h)+abs(m)/wy+abs(z)/wz)/1000
        if not isfinite(stress):
            raise ValueError('Non-finite stress')
        return dict(x_m=x, sigma_max_MPa=stress, N=n, Vy=vy,
                    Vz=vz+q*x, T=t, My=m, Mz=z)
    return max(map(state,sorted(points)),key=lambda a:a['sigma_max_MPa'])


def beam_trace(results, name, weight, fct):
    """Trace concomitant actions for each governing event, never mixing cases."""
    if not results or not isfinite(fct) or fct <= 0:
        raise ValueError('Expected analyses and positive tensile strength')
    out = {}
    geometry = None
    for mesh,r in results.items():
        beam, = [b for b in r['beam_geometry'] if b['name']==name]
        dims = tuple(beam[k] for k in ('clear_length','b','h'))
        if geometry is not None and geometry != dims:
            raise ValueError('Inconsistent dimensions')
        geometry = dims
        seen = set()
        for v in r['variants']:
            kind = v['kind']
            if kind not in ('ELS_C','ELS_QP','ELU'):
                continue
            seen.add(kind)
            meta = dict(mesh=mesh,case=v['case'],variant=v['tag'])
            args = (v['beams'][name],*dims,weight,v['factor'])
            if kind == 'ELU':
                for x,a in beam_stations(*args):
                    row = dict(meta,x_m=x,**dict(zip(('N','Vy','Vz','T','My','Mz'),map(float,a))))
                    for k in ('My','Vz','T'):
                        if k not in out or abs(row[k]) > abs(out[k][k]):
                            out[k] = row.copy()
            else:
                row = tension_peak(*args)
                if kind not in out or row['sigma_max_MPa'] > out[kind]['sigma_max_MPa']:
                    out[kind] = dict(meta,**row,above_fct=row['sigma_max_MPa']>fct)
        if seen != {'ELS_C','ELS_QP','ELU'}:
            raise ValueError('Missing load family')
    return out
