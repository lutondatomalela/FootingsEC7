"""Common punching and D-demand audit on trusted pinned raw MEF checkpoints.
Regenerates physical identity in the ORIGINAL reference kernel without solving
new response cases. Retains the full contact field, the exact source actions
and beam ends, not the compact plate maxima. Uses one fixed candidate set and
one common punching reinforcement proposal per support across ELU. The
reference punching implementation is deliberately used; not a new EC2 approval.
"""
import argparse,sys,json,importlib.util,os
from pathlib import Path
from dataclasses import replace
from hashlib import sha256


def digest(p):return sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('reference_program',type=Path);p.add_argument('project',type=Path);p.add_argument('reference_config',type=Path);p.add_argument('checkpoints',type=Path);p.add_argument('projection',type=Path);p.add_argument('envelope',type=Path);p.add_argument('manifest',type=Path);p.add_argument('output',type=Path);p.add_argument('--scenario',choices=['A','B'],required=True);p.add_argument('--partition-count',type=int,default=1);p.add_argument('--partition-index',type=int,default=0);a=p.parse_args()
    if not 1<=a.partition_count<=32 or not 0<=a.partition_index<a.partition_count:raise ValueError('Partição de apoios inválida.')
    current=Path(__file__).resolve().parents[1];sys.path.insert(0,str(a.reference_program.resolve()))
    from footingsec7.data import ProjectData,VERSION
    from footingsec7.scenario_audit import paired_configs
    from footingsec7.network_catalog import solve_registered_network
    from footingsec7.response_checkpoint import ResponseStore,code_digest
    from footingsec7.calculation_progress import calculation_progress
    from footingsec7.variant_coverage import compare_variant_ids
    from footingsec7.network_punching import punching_checks,_supports
    from footingsec7.point_supports import combined_config
    from footingsec7 import network_opensees3d
    lock_spec=importlib.util.spec_from_file_location('reference_lock',current/'footingsec7/reference_lock.py');lock=importlib.util.module_from_spec(lock_spec);lock_spec.loader.exec_module(lock);lock.require_reference(VERSION,code_digest())
    pr=json.loads(a.projection.read_text());e=json.loads(a.envelope.read_text());m=json.loads(a.manifest.read_text());lock.require_reference(pr['reference_version'],pr['reference_code_digest']);lock.require_reference(e['reference_version'],e['reference_code_digest'])
    if pr['input_sha256']!=digest(a.project) or e['projection_sha256']!=digest(a.projection) or m['input_sha256']!=pr['input_sha256']:raise ValueError('Origem não coincide.')
    expected=[tuple(x) for x in m['mesh']['coverage']['expected_variant_ids']]
    if not compare_variant_ids(expected,[(x['case'],x['kind']) for x in pr['inventory']])['variant_identity_ok']:raise ValueError('Inventário incompleto.')
    expected_inventory={(x['case'],x['kind']):x for x in pr['inventory']};inventory=[]
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));ref=json.loads(a.reference_config.read_text())
    cfgs={('B' if k=='B' else c['members'][0]['name'] if len(c['members'])==1 else 'A'):c for k,c in paired_configs(ref)};cfg=cfgs[a.scenario];cfg.update(contact_policy='Contact3D',mesh_nx=12,mesh_ny=12,auto_mesh_recovery=False,recover_plate_sections=True)
    if cfg!=pr['config']:raise ValueError('Configuração não coincide com a projeção verificada.')
    load0=ResponseStore.load;solve0=network_opensees3d.solve_network_opensees;output=None
    class Done(Exception):pass
    def load(self,case,kind,inputs):
        ident=self._identity(case,kind,inputs);v=expected_inventory.get((case,kind),{})
        if ident!=v.get('identity') or self.model_signature!=v.get('model_signature'):raise ValueError(f'Identidade física não coincide: {case}')
        r=load0(self,case,kind,inputs)
        if r is None:raise ValueError(f'Checkpoint exato indisponível: {case}; sem recálculo alternativo.')
        inventory.append(dict(case=case,kind=kind,identity=ident,model_signature=self.model_signature,contact_method=r.horizontal_audit.get('contact_method'),increments=r.horizontal_audit.get('increments')))
        if kind!='ELU':return replace(r,plate_elements=[],contact_points=[],applied_loads=[],horizontal_audit={},plate_sections=[],rib_profiles=[],rib_plate_pairs=[],subdomain_balance=[],nodal_equilibrium={},conforming_cuts=[],physical_section_audit=[],local_control_volumes=[])
        # Preserve EXACT inputs needed by punching_checks, all other observations
        # are not eligible for this postprocessor and are deliberately discarded.
        keys=('punching_mesh','punching_union_pads','punching_union_sources')
        h={k:r.horizontal_audit[k] for k in keys if k in r.horizontal_audit}
        return replace(r,plate_elements=[],applied_loads=[],horizontal_audit=h,plate_sections=[],rib_profiles=[],rib_plate_pairs=[],subdomain_balance=[],nodal_equilibrium={},conforming_cuts=[],physical_section_audit=[],local_control_volumes=[])
    def capture(*args,**kwargs):
        nonlocal output
        pads=args[1];sources=kwargs['spatial_actions'];r=solve0(*args,**kwargs)
        if not compare_variant_ids(expected,[(c.case,c.kind) for c in r.cases])['variant_identity_ok'] or len(inventory)!=len(expected):raise ValueError('Respostas de referência incompletas.')
        if any(c.status!='VERIFICAR' for c in r.cases):raise ValueError('Resposta rejeitada.')
        r.design_screen=[v.copy() for v in e['design_screen']]
        entries=project.foundation_registry;by={v['name']:v for v in entries}
        # Catalog expands registered point supports internally; reproduce exactly
        # for resistance postprocessing without expanding the solver input twice.
        full_cfg=combined_config(cfg,entries,project)
        supports=[dict(element=p.name,node=node,geometry=list(g)) for p in pads for node,g in _supports(p,by[p.name],full_cfg)]
        from collections import Counter
        known=Counter((s['element'],s['node']) for s in supports)
        if any(v!=1 for v in known.values()):raise ValueError('Apoios pontuais duplicados.')
        for c in r.cases:
            actual=Counter((s.pad,s.source.split(':')[1]) for s in sources if s.case==c.case and s.kind==c.kind and s.shape=='point' and s.source.startswith(('REACAO_NODAL:','REACAO_NODAL_ADICIONAL:')))
            if actual!=known:raise ValueError('Ações pontuais sem geometria física ou cadastro divergente: '+c.case)
        selected_names=sorted(p.name for p in pads)[a.partition_index::a.partition_count]
        selected_pads=[p for p in pads if p.name in selected_names]
        selected_supports=[s for s in supports if s['element'] in selected_names]
        if not selected_pads:raise ValueError('Partição sem elementos.')
        print('Apoios físicos confirmados:',len(supports),'selecionados:',len(selected_supports),selected_names,flush=True)
        punching_checks(r,full_cfg,entries,project,selected_pads,sources)
        cases=[]
        for c in r.cases:
            if c.kind!='ELU':continue
            h=c.horizontal_audit;ds=h.get('punching_details',[])
            cases.append(dict(case=c.case,kind=c.kind,details=[{k:v[k] for k in ('element','node','physical_element','steel_basis','d_mm','rho','edge','interference','reverse','face','governing','unqualified_contour','local_angle_deg','local_origin_m','support_local_m') if k in v} for v in ds],d_regions=h.get('punching_d_regions',[]),checks=h.get('ec2_candidate_checks',[]),reinforced_checks=h.get('punching_reinforced_checks',[])))
        counts={}
        for c in cases:
            for d in c['details']:
                k=d['element'],d['node'];counts[k]=counts.get(k,0)+1
        output=dict(status='COMPARAÇÕES COMUNS DE PUNÇOAMENTO — REGIÕES D POR VALIDAR',reference_version=VERSION,reference_code_digest=code_digest(),input_sha256=digest(a.project),projection_sha256=digest(a.projection),envelope_sha256=digest(a.envelope),inventory=inventory,expected_elu=sum(k=='ELU' for _,k in expected),support_coverage=[dict(s,found=counts.get((s['element'],s['node']),0)) for s in selected_supports],partition=dict(count=a.partition_count,index=a.partition_index,selected_elements=selected_names,all_elements=sorted(p.name for p in pads),all_supports=supports),proposals=[x for x in r.design_screen if x.get('section','').startswith('Punçoamento')],cases=cases,limitations='Motor e método de punçoamento de referência, candidatos longitudinais comuns v2.1.31; armadura mínima de ensaio nas placas sem disposição definida, não adotada. Contornos, interferências, ancoragens, convergência e modelos STM continuam sujeitos a validação. Não é aprovação EC2.')
        raise Done
    ResponseStore.load=load;network_opensees3d.solve_network_opensees=capture
    try:
        def progress(s,d,t,info):
            if d in (0,t) or d%10==0 and s in ('Análise MEF','Punçoamento e regiões D') or s=='Armaduras de punçoamento':print(s,d,t,info,flush=True)
        with calculation_progress(progress):solve_registered_network(cfg,project.foundation_registry,project,response_checkpoint_dir=a.checkpoints)
    except Done:pass
    finally:ResponseStore.load=load0;network_opensees3d.solve_network_opensees=solve0
    if output is None:raise RuntimeError('Auditoria não terminada.')
    a.output.parent.mkdir(exist_ok=True,parents=True);tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(output,ensure_ascii=False,allow_nan=False),encoding='utf-8');os.replace(tmp,a.output);print('Punçoamento:',len(output['cases']),len(output['support_coverage']),len(output['proposals']),flush=True)
if __name__=='__main__':main()
