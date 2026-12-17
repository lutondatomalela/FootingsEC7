"""Project-level entry point for the R03C reference analysis, not DA1 approval.
The archived all_both policy reuses precombined source actions for C1 and C2;
only foundation permanent-load factors differ. Explicit imported C1/C2 sets
are also accepted when their provenance is declared. Neither mode certifies DA1.
"""
import re
from dataclasses import dataclass
import shapely
from .r03c_registry import read_registry
from .r03c_analysis import Variant, validate_variants, analyze_component, reference_fill


@dataclass(frozen=True)
class MeshOptions:
    names: tuple
    step: float
    grid_shift: tuple = (0.,0.)
    refinement_wkt: str | None = None
    single_divisions: int = 12
    recovery_cases: tuple | None = None


def parse_selection(text, catalogue):
    """Explicit IDs and inclusive numeric ranges; reject unknown/duplicate IDs."""
    if not isinstance(text,str):raise ValueError('Case selection must be text')
    out=[]
    for token in re.split(r'[,;\s]+',text.strip()):
        if not token:continue
        if token in catalogue:out.append(token);continue
        m=re.fullmatch(r'(\d+)-(\d+)',token)
        if not m:raise ValueError('Unknown case: '+token)
        a,b=map(int,m.groups())
        if b<a or b-a>=len(catalogue):raise ValueError('Invalid case range: '+token)
        out.extend(str(i) for i in range(a,b+1))
    if len(set(out))!=len(out) or not set(out)<=set(catalogue):raise ValueError('Duplicate or unknown case selection')
    return out


def reference_variants(project, *, elu_selection):
    """Reconstruct reference catalogue from explicitly selected source cases.
    No numeric case-ID thresholds, no invented A1/A2 action generation.
    """
    table=project['reaction_table']
    mode=table.get('ec7_mode')
    if (mode not in ('all_both','explicit_da1')
            or table.get('fz_compression_sign')!='positive' or table.get('invert_transverse_and_moments') is not True
            or project.get('action_reference_policy')!='footing_top'):
        raise ValueError('Unsupported reference combination policy or action signs')
    if mode=='all_both' and (table.get('c1_cases') or table.get('c2_cases')):
        raise ValueError('C1/C2 sets are only applicable to explicit_da1')
    if mode=='explicit_da1' and not str(table.get('da1_generation_reference') or '').strip():
        raise ValueError('Explicit C1/C2 action generation reference required')
    cases=list(dict.fromkeys(r['case'] for r in table['rows'] if r['active']))
    classes={}
    for kind,text in [('ELU',elu_selection),('ELS_C',table['sls_cases']),('ELS_F',table['sls_frequent_cases']),('ELS_QP',table['sls_quasi_permanent_cases'])]:
        for c in parse_selection(text,cases):
            if c in classes:raise ValueError('Case assigned to multiple classes: '+c)
            classes[c]=kind
    if set(classes)!=set(cases):raise ValueError('Every active case must be explicitly classified')
    elu={c for c,k in classes.items() if k=='ELU'}
    if not elu:raise ValueError('At least one explicit ELU case required')
    if mode=='explicit_da1':
        c1=set(parse_selection(table.get('c1_cases',''),cases));c2=set(parse_selection(table.get('c2_cases',''),cases))
        if not c1 or not c2 or c1&c2 or c1|c2!=elu:
            raise ValueError('C1 and C2 must be nonempty disjoint sets covering exactly ELU cases')
    else:c1=c2=elu
    variants=[]
    for c in cases:
        choices=[]
        if classes[c]!='ELU':choices=[('ELS G_ELS',1.)]
        else:
            if c in c1:choices.extend([('C1 G_fav',1.),('C1 G_unf',1.35)])
            if c in c2:choices.append(('C2 G_A2',1.))
        variants.extend(Variant(c,classes[c],tag,factor) for tag,factor in choices)
    return cases,validate_variants(variants,cases)


def analyze_project(project, options, *, elu_selection, fill_thickness_cap_m,
                    standalone_properties=None, progress=None):
    """Analyze all connected components in sequence. Returns only on success.
    Caller supplies mesh controls and reference backfill cap explicitly.
    No archive fields or case-number inference. No design approval.
    """
    plan=read_registry(project,standalone_properties=standalone_properties)
    opts=tuple(options);by_names={o.names:o for o in opts}
    if len(by_names)!=len(opts) or set(by_names)!={tuple(n) for n in plan.components}:
        raise ValueError('One explicit mesh configuration per component is required')
    cases,variants=reference_variants(project,elu_selection=elu_selection)
    soil=project['independent_mef_settings'];g=project['geometry']
    components=[]
    for names in plan.components:
        o=by_names[tuple(names)]
        ref=shapely.from_wkt(o.refinement_wkt) if o.refinement_wkt is not None else None
        def notify(i,n):
            if progress is not None:progress(tuple(names),i,n)
        r=analyze_component(project,names,cases,variants,step=o.step,soil_kt=soil['kt_kN_m3'],soil_mu=soil['mu'],concrete_weight=g['gamma_concrete'],fill_pressure=lambda m:reference_fill(m.thickness,unit_weight=g['gamma_backfill'],depth=g['D'],thickness_cap=fill_thickness_cap_m),refinement=ref,grid_shift=o.grid_shift,single_divisions=o.single_divisions,standalone_properties=standalone_properties,progress=notify,recovery_cases=o.recovery_cases)
        components.append(dict(names=tuple(names),analysis=r))
    explicit=project['reaction_table']['ec7_mode']=='explicit_da1'
    return dict(components=components,source_cases=cases,variants=variants,policy='R03C_EXPLICIT_IMPORTED_C1_C2' if explicit else 'R03C_PRECOMBINED_REUSED_C1_C2',action_generation_reference=str(project['reaction_table'].get('da1_generation_reference') or '') if explicit else '',da1_qualified=False,design_eligible=False)
