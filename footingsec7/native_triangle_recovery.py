"""Raw ASDShellT3 output adapter; no Q4 assumption, no resistance credit."""
import numpy as np
from .foundation_network import NetworkError
from .continuous_physical_cuts import TriangleSectionField


def recover_native_triangles(ops,pads,nodes,faces):
    lookup={n.tag:n for n in nodes};out=[]
    for i,(k,*tags) in enumerate(faces):
        if len(tags)!=3:continue
        tag=400000+i;force=np.asarray(ops.eleResponse(tag,'forces'),float)
        stress=np.asarray(ops.eleResponse(tag,'stresses'),float);strain=np.asarray(ops.eleResponse(tag,'strains'),float)
        if force.shape!=(18,) or stress.shape!=(24,) or strain.shape!=(24,) or not np.isfinite(np.r_[force,stress,strain]).all():raise NetworkError(f'ASDShellT3 {tag}: respostas brutas incompletas.')
        xy=[(lookup[t].x,lookup[t].y) for t in tags];raw=stress.reshape(3,8);field=TriangleSectionField(xy,raw,pads[k].h)
        a=field.raw.mean(axis=0);eff=field.effective.mean(axis=0)
        out.append(dict(element=tag,pad=pads[k].name,formulation='ASDShellT3',node_tags=tags,corners=xy,area_m2=field.area,global_nodal_forces=force.reshape(3,6).tolist(),raw_local_section_resultants=raw.tolist(),raw_local_section_deformations=strain.reshape(3,8).tolist(),raw_global_section_resultants=field.raw.tolist(),diagnostic_stenberg_global=field.effective.tolist(),raw_mean_global=a.tolist(),diagnostic_effective_mean_global=eff.tolist(),integration_weights_m2=[field.area/3]*3,translation_diagnostic=field.translation_diagnostic(force.reshape(3,6)),design_eligible=False))
    if len(out)!=sum(len(q)==4 for q in faces):raise NetworkError('ASDShellT3: recuperação incompleta.')
    return out
