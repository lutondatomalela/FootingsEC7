"""Auditoria independente de convergência de malha do conjunto OpenSees 3D.

NÃO dimensiona fundações nem determina o estado GEO/STR. Só considera
resultados executados efetivamente pelo solver e identifica os indicadores
observados nas diferentes malhas; jamais interpola resultados ausentes.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from math import isfinite
from typing import Callable, Sequence

from .coupled_3d import solve_coupled_3d
from .contact_friction_3d import FrictionContact3D
from .opensees_3d import Pad3D, OpenSees3DResult, build_mesh_3d
from .spatial_actions import PointWrench
from .critical_sections import review_critical_sections


@dataclass(frozen=True)
class SectionConvergenceInput:
    """Geometria real de cada pilar e altura útil, em metros, para uma ELU.

    A comparação usa os MESMOS cortes físicos para todas as malhas.
    """
    combination: str
    column_sizes_m: tuple[tuple[float, float], tuple[float, float]]
    effective_depths_m: tuple[float, float]

    def validate(self) -> None:
        if not str(self.combination).strip().upper().startswith('ELU'):
            raise ValueError('Secções críticas: é obrigatória uma combinação ELU.')
        if (len(self.column_sizes_m) != 2 or len(self.effective_depths_m) != 2
                or any(len(item) != 2 for item in self.column_sizes_m)):
            raise ValueError('Indicar duas secções de pilar e duas alturas úteis.')
        vals = [v for pair in self.column_sizes_m for v in pair] + list(self.effective_depths_m)
        if not all(isfinite(float(v)) and float(v) > 0 for v in vals):
            raise ValueError('Dimensões de pilar e alturas úteis positivas e finitas são obrigatórias.')


@dataclass(frozen=True)
class MeshRun:
    nx: int
    ny: int
    status: str
    detail: str
    metrics: dict[str, float] | None
    section_coverage: dict | None = None


@dataclass(frozen=True)
class MeshComparison:
    coarse: tuple[int, int]
    fine: tuple[int, int]
    relative_differences: dict[str, float]
    absolute_contact_differences_pp: dict[str, float]
    accepted: bool
    notes: tuple[str, ...]


@dataclass(frozen=True)
class MeshStudy:
    status: str
    message: str
    runs: tuple[MeshRun, ...]
    comparisons: tuple[MeshComparison, ...]
    tolerances: dict[str, float]

    def to_dict(self) -> dict:
        return asdict(self)


def _beam_peaks(result: OpenSees3DResult) -> dict[str,float] | None:
    """12 componentes locais [P,Vy,Vz,T,My,Mz] em cada extremidade."""
    if not result.beam_forces_local:
        return None
    axial=[]; shear=[]; moments=[]; torsion=[]
    for _,values in result.beam_forces_local:
        if len(values)!=12 or not all(isfinite(float(v)) for v in values):
            return None
        axial.extend((abs(values[0]),abs(values[6])))
        shear.extend(abs(values[i]) for i in (1,2,7,8))
        moments.extend(abs(values[i]) for i in (4,5,10,11))
        torsion.extend((abs(values[3]),abs(values[9])))
    return {'beam_axial_kN':max(axial), 'beam_shear_kN':max(shear),
            'beam_moment_kNm':max(moments), 'beam_torsion_kNm':max(torsion)}


def _shell_peaks(result: OpenSees3DResult) -> dict[str,float] | None:
    """Momentos e cortes máximos de Gauss por sapata: diagnóstico de malha.

    Este indicador deteta sensibilidade/singularidades; não equivale a
    convergência do esforço em secções críticas EC2.
    """
    if (not result.shell_forces_local or
            result.mesh_shells != len(result.shell_forces_local)):
        return None
    groups={0:[],1:[]};tags=set()
    for tag,pad,vec in result.shell_forces_local:
        if (type(tag)!=int or tag in tags or pad not in (0,1) or len(vec)!=32
                or not all(isfinite(float(x)) for x in vec)):
            return None
        tags.add(tag)
        groups[pad].append(vec)
    if not groups[0] or not groups[1]:return None
    out={}
    for pad,vs in groups.items():
        values=lambda k: max(abs(vec[8*g+k]) for vec in vs for g in range(4))
        out[f'shell_pad{pad}_M11_kNm_m']=values(3)
        out[f'shell_pad{pad}_M22_kNm_m']=values(4)
        out[f'shell_pad{pad}_M12_kNm_m']=values(5)
        out[f'shell_pad{pad}_Q13_kN_m']=values(6)
        out[f'shell_pad{pad}_Q23_kN_m']=values(7)
    return out


def _metrics(result:OpenSees3DResult, *, include_shell_forces:bool=False) -> dict[str,float] | None:
    if not result.executed or result.status!='EXECUTADO — VERIFICAR':
        return None
    raw={
        'q_edge_kPa':result.max_pressure_edge_kpa,
        'q_inner_kPa':result.max_pressure_inner_kpa,
        'settlement_edge_mm':result.settlement_edge_mm,
        'settlement_inner_mm':result.settlement_inner_mm,
        'contact_edge_pct':result.contact_edge_percent,
        'contact_inner_pct':result.contact_inner_percent,
        'residual_force_kN':result.force_error_kN,
        'residual_Mx_kNm':result.transverse_moment_error_kNm,
        'residual_My_kNm':result.moment_error_kNm,
    }
    if any(v is None or not isfinite(float(v)) for v in raw.values()):
        return None
    metrics={k:float(v) for k,v in raw.items()}
    if result.friction_ratio_peak is not None:
        metrics['friction_ratio_peak']=float(result.friction_ratio_peak)
        if result.global_force_error_kN is None or result.global_moment_error_kNm is None:
            return None
        if not all(isfinite(v) for v in (*result.global_force_error_kN,*result.global_moment_error_kNm)):
            return None
        for axis,value in zip('xyz',result.global_force_error_kN):
            metrics['residual_F'+axis+'_kN']=float(value)
        for axis,value in zip('xyz',result.global_moment_error_kNm):
            metrics['residual_M'+axis+'_kNm']=float(value)
    peaks=_beam_peaks(result)
    if peaks is not None:metrics.update(peaks)
    if include_shell_forces:
        shells=_shell_peaks(result)
        if shells is not None:metrics.update(shells)
    return metrics


def _critical_section_metrics(mesh, result, setup: SectionConvergenceInput,
                              pad_weight_kN: tuple[float, float], beam_width_m: float):
    """Recolhe os balanços de volumes exteriores; nunca preenche cortes excluídos.

    O domínio elegível tem de permanecer IDÊNTICO ao longo do refinamento.
    """
    metrics = {}
    coverage = {'eligible': [], 'blocked': [], 'pads': []}
    for pad in (0, 1):
        sections = review_critical_sections(
            mesh, result, pad_index=pad,
            column_b_m=setup.column_sizes_m[pad][0],
            column_l_m=setup.column_sizes_m[pad][1],
            effective_depth_m=setup.effective_depths_m[pad],
            pad_weight_kN=pad_weight_kN[pad], combination=setup.combination,
            beam_width_m=beam_width_m)
        coverage['pads'].append({'pad': pad, 'status': sections.status,
                                 'detail': sections.detail})
        for cut in sections.cuts:
            measure = 'M_kNm_m' if cut.reference == 'FACE_PILAR' else 'V_kN_m'
            key = f'critical_pad{pad}_{cut.direction}_{cut.side}_{cut.reference}_{measure}'
            value = (cut.demand_moment_kNm_m if cut.reference == 'FACE_PILAR'
                     else cut.demand_shear_kN_m)
            if (cut.status == 'EQUILÍBRIO INDICATIVO' and value is not None
                    and isfinite(float(value)) and float(value) >= 0):
                metrics[key] = float(value)
                coverage['eligible'].append(key)
            else:
                entry={'key': key, 'status': cut.status, 'reason': cut.note}
                if cut.beam_corridor is not None and cut.beam_corridor.crosses_cut:
                    entry['beam_corridor']=asdict(cut.beam_corridor)
                    # Apenas carga externa na faixa de viga. Não é esforço EC2.
                    base=f'corridor_pad{pad}_{cut.direction}_{cut.side}_{cut.reference}'
                    metrics[base+'_area_m2']=cut.beam_corridor.area_m2
                    metrics[base+'_net_kN']=abs(cut.beam_corridor.net_force_kN)
                    metrics[base+'_moment_kNm']=abs(cut.beam_corridor.first_moment_kNm)
                coverage['blocked'].append(entry)
    coverage['eligible'].sort()
    coverage['blocked'].sort(key=lambda x: x['key'])
    return metrics, coverage


def run_mesh_study(*, pads:tuple[Pad3D,Pad3D],
                   beam_line_xy:tuple[tuple[float,float],tuple[float,float]],
                   column_actions:Sequence[PointWrench],
                   Ecm_MPa:float,beam_b:float,beam_h:float,
                   pad_weight_kN:tuple[float,float]=(0.,0.),
                   beam_weight_kN:float=0.,
                   beam_weight_xy:tuple[float,float]|None=None,
                   azimuth_deg:float=0.,nu:float=.20,
                   mesh_sizes:Sequence[tuple[int,int]]=((4,4),(8,8),(12,12)),
                   relative_tolerance:float=.05,
                   contact_tolerance_pp:float=2.,
                   solver:Callable=solve_coupled_3d,
                   friction_contact:FrictionContact3D | None=None,
                   require_shell_forces:bool=False,
                   critical_sections:SectionConvergenceInput|None=None) -> MeshStudy:
    """Repete a MESMA ação e geometria com malhas refinadas.

    A comparação diz apenas se observáveis ELS estabilizaram; não é um
    critério de segurança nem convergência matemática demonstrada. Exige a
    presença de esforços locais de viga em todas as malhas para conclusão.
    """
    if not (0 < relative_tolerance < 1 and
            0 < contact_tolerance_pp < 100 and
            isfinite(relative_tolerance) and isfinite(contact_tolerance_pp)):
        raise ValueError('Tolerâncias de convergência inválidas.')
    if friction_contact is not None:friction_contact.validate()
    if critical_sections is not None:
        critical_sections.validate()
        if (len(pad_weight_kN) != 2 or
                not all(isfinite(float(w)) and w >= 0 for w in pad_weight_kN)):
            raise ValueError('Os pesos próprios de ambas as sapatas são obrigatórios.')
    sizes=tuple(tuple(pair) for pair in mesh_sizes)
    if len(sizes)<3 or len(set(sizes))!=len(sizes):
        raise ValueError('A auditoria exige três ou mais malhas diferentes.')
    if any(len(pair)!=2 or any(type(x)!=int or x<2 or x>24 or x%2 for x in pair)
           for pair in sizes):
        raise ValueError('Cada malha deve ter nx/ny pares entre 2 e 24.')
    areas=[a*b for a,b in sizes]
    if any(a>=b for a,b in zip(areas,areas[1:])):
        raise ValueError('As malhas devem ser ordenadas por número crescente de células.')
    runs=[]
    for nx,ny in sizes:
        mesh=build_mesh_3d(pads,azimuth_deg=azimuth_deg,nx=nx,ny=ny,
                           beam_line_xy=beam_line_xy)
        try:
            optional=({'friction_contact':friction_contact}
                      if friction_contact is not None else {})
            result=solver(mesh,column_actions=column_actions,
                          Ecm_MPa=Ecm_MPa,beam_b=beam_b,beam_h=beam_h,
                          pad_weight_kN=pad_weight_kN,
                          beam_weight_kN=beam_weight_kN,
                          beam_weight_xy=beam_weight_xy,nu=nu,**optional)
        except Exception as exc:
            runs.append(MeshRun(nx,ny,'ERRO',f'{type(exc).__name__}: {exc}',None))
        else:
            metrics = _metrics(result, include_shell_forces=require_shell_forces)
            coverage = None
            if critical_sections is not None and metrics is not None:
                values, coverage = _critical_section_metrics(
                    mesh, result, critical_sections, pad_weight_kN, beam_b)
                metrics.update(values)
            runs.append(MeshRun(nx,ny,result.status,result.detail,metrics,coverage))
    tol={'relative':relative_tolerance,'contact_pp':contact_tolerance_pp}
    if any(run.metrics is None or (require_shell_forces and not all(
            f'shell_pad{i}_M11_kNm_m' in run.metrics for i in (0,1))) for run in runs):
        return MeshStudy('INCONCLUSIVO',
                         'Pelo menos uma malha não forneceu resultados MEF utilizáveis '
                         'ou campos ShellMITC4 exigidos. Não foi estabelecida convergência.',tuple(runs),(),tol)
    if critical_sections is not None:
        coverages = [run.section_coverage for run in runs]
        if (any(c is None or any(p['status'] != 'DIAGNÓSTICO — VERIFICAR'
                                for p in c['pads']) for c in coverages)
                or not coverages[0]['eligible']
                or any(c['eligible'] != coverages[0]['eligible'] or
                       [b['key'] for b in c['blocked']] !=
                       [b['key'] for b in coverages[0]['blocked']]
                       for c in coverages[1:])):
            return MeshStudy('INCONCLUSIVO',
                'Secções críticas ausentes, sem cortes elegíveis ou com cobertura '
                'variável entre malhas. Não foi estabelecida convergência.',
                tuple(runs), (), tol)
    comparisons=[]
    for before,after in zip(runs,runs[1:]):
        diffs={};contact={};notes=[]
        names=set(before.metrics)&set(after.metrics)
        for k in sorted(names):
            if k.startswith('residual_'):
                continue  # os resíduos têm limites próprios dentro do solver
            a,b=before.metrics[k],after.metrics[k]
            if k.startswith('contact_'):
                contact[k]=abs(b-a)
            else:
                # Evitar falsa convergência quando os deslocamentos
                # são pequenos (p.ex. 0,10 mm): piso dimensional prudente.
                floor=(.01 if k.startswith('settlement_') else
                       .1 if k.startswith('q_') else
                       .5 if k.startswith('critical_') else 1.)
                diffs[k]=abs(b-a)/max(floor,abs(b))
        accepted=(bool(diffs) and all(x<=relative_tolerance for x in diffs.values())
                  and all(x<=contact_tolerance_pp for x in contact.values()))
        if require_shell_forces and not all(
                f'shell_pad{i}_{name}' in names for i in (0,1)
                for name in ('M11_kNm_m','M22_kNm_m','M12_kNm_m','Q13_kN_m','Q23_kN_m')):
            accepted=False
            notes.append('Resultantes de placas incompletas; convergência EC2 não auditável.')
        if not all('beam_'+k in names for k in ('axial_kN','shear_kN',
                                              'moment_kNm','torsion_kNm')):
            accepted=False
            notes.append('Forças locais da viga incompletas; convergência estrutural não demonstrada.')
        comparisons.append(MeshComparison((before.nx,before.ny),(after.nx,after.ny),
                                          diffs,contact,accepted,tuple(notes)))
    # Exigir estabilização nas DUAS últimas passagens, sem aprovar EC2/EC7.
    # A estabilização de picos de Gauss não comprova os esforços das secções críticas.
    stable=len(comparisons)>=2 and all(c.accepted for c in comparisons[-2:])
    partial=bool(critical_sections is not None and runs[0].section_coverage['blocked'])
    classification = (('ESTABILIZAÇÃO PARCIAL — VERIFICAR' if partial else
                       'ESTABILIZAÇÃO OBSERVADA — VERIFICAR') if stable else 'NÃO ESTABILIZADA')
    return MeshStudy(classification,
                     (('Observáveis elegíveis estabilizados, mas existem secções excluídas; '
                       'não há demonstração completa de convergência nem aprovação EC2.' if partial else
                       'Observáveis monitorizados estabilizados nas duas últimas passagens; '
                       'não equivale a validação independente nem a aprovação de projeto.')
                      if stable else
                      'Diferenças de malha ou resultados da viga excedem critérios; '
                      'refinar malha e rever condições de cálculo.'),
                     tuple(runs),tuple(comparisons),tol)
