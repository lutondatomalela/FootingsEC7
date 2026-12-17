"""Native prepared-model batch and immutable local evidence archive.

This is the explicit prepared T3 route, not a promotion of the registered
network/GUI route. It returns a blocked NetworkResult with diagnostic tables.
No alternate mesh, solver, load datum, or structural design is inferred.
"""
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
import gzip
import json
import platform
import shutil
import os
import numpy as np
import scipy
import shapely
from .native_postprocess import KINDS, _finite, zone_plan, native_fields, review_zone_cases, opstool_projection
from .native_review import report_entry
from .response_checkpoint import encode, digest, code_digest
from .foundation_network import NetworkResult, NetworkCaseResult
from .network_continuous_solver import wrench
from .opensees_runtime import load_opensees

SCHEMA='NATIVE_T3_CAMPAIGN_DEV45_1'
_RESPONSE_FILES = (('raw','npy'),('force','npy'),('strain','npy'),('disp','npy'),('result','json.gz'))
DEFAULT_BUDGET=256*1024**2


def _hash(path):
    with open(path,'rb') as f:
        h=sha256()
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()


def _write(path,value):
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_bytes(encode(value)); os.replace(tmp,path)


def _read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def _record(root,path):
    return dict(path=path.relative_to(root).as_posix(),sha256=_hash(path))


def _check(root,record):
    name=record['path']
    if not isinstance(name,str) or not name: raise ValueError('Caminho de arquivo nativo inválido.')
    path=root/name
    if Path(name).is_absolute() or '..' in Path(name).parts or not path.is_file() or path.is_symlink() or root.resolve() not in path.resolve().parents:
        raise ValueError('Caminho de arquivo nativo inválido.')
    if _hash(path)!=record['sha256']: raise ValueError('Integridade do arquivo nativo inválida: '+name)
    return path


def _projection(mode):
    if mode=='gauss': return None,dict(method='Gauss',version=None,audit=None)
    if mode!='opstool': raise ValueError('Recuperação nodal deve ser escolhida explicitamente: gauss/opstool.')
    from importlib.metadata import version
    project,audit=opstool_projection()
    return project,dict(method='OPSTOOL average',version=version('opstool'),audit=audit)


def _inventory(cases,xy):
    out=[]
    for name,kind,A,steps in cases:
        if not isinstance(name,str) or not name.strip() or kind not in KINDS or type(steps) is not int or not 1<=steps<=100:
            raise ValueError('Identificação/estado limite/incrementos da variante inválidos.')
        A=_finite(A).copy()
        if A.shape!=(len(xy),6): raise ValueError('Ações nodais inválidas.')
        out.append((name,kind,A,steps))
    ids=[(name,kind) for name,kind,_,_ in out]
    if len(set(ids))!=len(ids) or not any(k=='ELU' for _,k in ids):
        raise ValueError('Inventário duplicado ou sem ELU.')
    return out


def _zones(xy,faces,thickness,zones):
    out=[]
    for name,poly,theta in zones:
        if not isinstance(name,str) or not name.strip(): raise ValueError('Zona sem identificação.')
        # Validate before launching the native solver.
        plan=zone_plan(xy,faces,thickness,poly,theta=theta)
        out.append((name,poly,float(theta),plan))
    if not out or len({v[0] for v in out})!=len(out): raise ValueError('Inventário de zonas inválido.')
    return out


def _runtime():
    return dict(python=platform.python_version(),system=platform.system(),machine=platform.machine(),
                numpy=np.__version__,scipy=scipy.__version__,shapely=shapely.__version__,
                opensees=str(load_opensees().version()),code_sha256=code_digest())


def _accepted_fields(result,faces,xy,thickness,pads,entry,contacts,backend,ground_mode,penalty_factor):
    if result.get('design_eligible') is not False or result.get('reference_z_m')!=0. or result.get('steps')!=entry['steps'] or result.get('backend')!=backend or result.get('ground_mode')!=ground_mode or result.get('penalty_factor')!=penalty_factor or result.get('nodes')!=len(xy) or result.get('contact_points')!=len(contacts):
        raise ValueError('Resultado incompatível com o contrato nativo solicitado.')
    raw,force=native_fields(result,faces)
    strain=_finite([r['raw_local_section_deformations'] for r in result['element_fields']])
    disp=_finite(result['displacements']); applied=_finite(result['applied_wrench']); reaction=_finite(result['ground_wrench']); residual=_finite(result['global_residual'])
    expected=_finite(entry['applied_wrench'])
    if strain.shape!=raw.shape or disp.shape!=(len(xy),6) or any(v.shape!=(6,) for v in (applied,reaction,residual,expected)) or not np.allclose(applied,expected,rtol=1e-10,atol=1e-8) or not np.allclose(applied+reaction,residual,rtol=1e-10,atol=1e-8):
        raise ValueError('Campos ou identidade de ações inválidos.')
    rows=result['rows']
    if len(rows)!=len(contacts) or not rows: raise ValueError('Arquivo de contacto incompleto.')
    for row,(k,i,pt,w,S) in zip(rows,contacts):
        if row['cell']!=i or row['pad']!=pads[k].name or not np.isclose(row['base_z_m'],-thickness[i],rtol=0,atol=1e-10) or not np.isclose(row['pressure_kPa'],row['reaction_kN'][2]/w,rtol=1e-10,atol=1e-10) or not np.allclose(row['point'],pt,rtol=0,atol=1e-9) or not np.isclose(row['area_m2'],w,rtol=1e-10,atol=1e-12):
            raise ValueError('Identidade dos pontos de contacto inválida.')
        a=_finite([*row['reaction_kN'],*row['displacement_m'],row['pressure_kPa'],row['base_z_m']])
        if a.shape!=(8,): raise ValueError('Campo de contacto inválido.')
    return raw,force,strain,disp


def run_native_review_batch(name,xy,faces,thickness,contacts,pads,cases,friction_contact,zones,archive_dir,*,
                            backend='UmfPack',ground_mode='shared_fixed',penalty_factor=1.,
                            recovery='gauss',max_working_bytes=DEFAULT_BUDGET,preparation=None,contact_method='ASDimplex',
                            case_workers=1, resume_from=None):
    """Solve all declared top-datum variants and attach T3 diagnostic reports.

    Case tuples: (name, kind, nodal_actions[N,6], integer_steps).
    Zone tuples: (name, physical_polygon, theta_rad). Inputs already prepared by
    the qualified geometry/action workflow; no source load conversion here.
    Caller selects a fresh *private* archive directory. Optional resume_from points to a separate, read-only prior campaign.
    The completion marker is written only after all cases and reviews succeed.
    """
    from .native_execution import execute
    from .calculation_progress import report, checkpoint
    if type(case_workers) is not int or not 1 <= case_workers <= 4:
        raise ValueError('Número de processos deve estar entre 1 e 4.')
    prior = None if resume_from is None else Path(resume_from)
    if prior is not None and (not prior.is_dir() or prior.is_symlink()):
        raise ValueError('Pasta de retoma inválida.')
    if not isinstance(name,str) or not name.strip(): raise ValueError('Nome do conjunto inválido.')
    xy,thickness=_finite(xy).copy(),_finite(thickness).copy(); faces=np.asarray(faces).copy()
    if contact_method not in ('ASDimplex', 'Contact3D'):
        raise ValueError('Contacto nativo inválido.')
    if backend not in ('UmfPack','PythonSparseSchur') or ground_mode not in ('individual_fix','shared_fixed') or not np.isfinite(penalty_factor) or not .1<=penalty_factor<=10.:
        raise ValueError('Política numérica não suportada.')
    inventory=_inventory(cases,xy); plans=_zones(xy,faces,thickness,zones)
    # Audit coverage of the entire supplied mesh, not just the reporting zones.
    mesh_domain=shapely.union_all(shapely.polygons(xy[faces]))
    zone_plan(xy,faces,thickness,mesh_domain)
    project,projection=_projection(recovery)
    if type(max_working_bytes) is not int or max_working_bytes<=0: raise ValueError('Orçamento inválido.')
    # Preflight the same conservative estimate as the zone review; failure before MEF.
    for _,_,_,plan in plans:
        ne,nn=len(plan.ids),len(plan.mass) if project is not None else 0
        estimate=8*(16*len(inventory)*(ne+nn)+192*ne+64*nn)
        if estimate>max_working_bytes: raise MemoryError('Orçamento de pós-processamento T3 insuficiente.')
    contacts=list(contacts); pads=list(pads)
    if not contacts or not pads or len({p.name for p in pads})!=len(pads): raise ValueError('Apoios/contactos inválidos.')
    # The existing native solver expects tuples, not a changed mesh format.
    fs=[tuple(map(int,f)) for f in faces]
    root = Path(archive_dir)
    if prior is not None and root.resolve().is_relative_to(prior.resolve()):
        raise ValueError('A retoma exige uma pasta nova fora do arquivo anterior.')
    root.mkdir(parents=True, exist_ok=False)
    files=[]; entries=[]
    def add(path): files.append(_record(root,path))
    mesh=root/'mesh.npz'; np.savez(mesh,xy=xy,faces=faces,thickness=thickness);add(mesh)
    for i,(case,kind,A,steps) in enumerate(inventory):
        path=root/f'actions_{i:04d}.npy'; np.save(path,A,allow_pickle=False); add(path)
        entries.append(dict(index=i,case=case,kind=kind,steps=steps,action=files[-1],applied_wrench=wrench(xy,A).tolist()))
    model=dict(schema=SCHEMA,name=name,contact_method=contact_method,runtime=_runtime(),alignment='common_top',backend=backend,
               ground_mode=ground_mode,penalty_factor=penalty_factor,mesh=files[0],cases=entries,
               contacts=contacts,pads=[asdict(p) for p in pads],friction=asdict(friction_contact),
               zones=[dict(name=z,wkb=p.wkb_hex,theta_rad=t) for z,p,t,_ in plans],
               projection=projection,design_eligible=False)
    if preparation is not None: model["preparation"]=preparation
    identity=digest(encode(model)); _write(root/'model.json',dict(model=model,identity=identity));add(root/'model.json')
    # All variants here share a domain definition and start unloaded.
    # Group only identical nodal histories, never just equal resultants.
    representatives = {}
    groups = []
    for i, entry in enumerate(entries):
        key = (entry['steps'], entry['action']['sha256'])
        group = representatives.setdefault(key, len(groups))
        if group == len(groups):
            groups.append([i])
        else:
            if not np.array_equal(inventory[i][2], inventory[groups[group][0]][2]):
                raise ValueError('Identidade das ações inconsistente.')
            groups[group].append(i)
    observed = [None] * len(entries)
    completed = 0
    if prior is not None:
        source_model = prior/'model.json'
        if (source_model.is_symlink() or not source_model.is_file()
                or _hash(source_model) != _hash(root/'model.json')):
            raise ValueError('Modelo, ações, versão ou parâmetros de retoma incompatíveis.')

    def finish(index, records):
        nonlocal completed
        i, *aliases = groups[index]
        # Commit a path only after full native acceptance. Aliases can be rebuilt.
        body = dict(identity=identity, index=i, files=records, summary=observed[i])
        _write(root/f'accepted_{i:04d}.json', dict(body=body, sha256=digest(encode(body))))
        # Separate files keep old readers and per-variant integrity checks intact.
        for j in aliases:
            for label, ext in _RESPONSE_FILES:
                target = root/f'{label}_{j:04d}.{ext}'
                shutil.copyfile(root/f'{label}_{i:04d}.{ext}', target)
                add(target)
            observed[j] = dict(observed[i], index=j, case=entries[j]['case'], kind=entries[j]['kind'])
        completed += 1
        report('Cálculo OpenSees', completed, len(groups), entries[i]['case'])

    def accept(index,result):
        if type(index) is not int or not 0 <= index < len(groups):
            raise ValueError('Índice de resposta inválido.')
        i = groups[index][0]
        if observed[i] is not None:
            raise ValueError('Resposta nativa duplicada.')
        start = len(files)
        if result.get('contact_method') != contact_method:
            raise ValueError('Elemento de contacto diferente do solicitado.')
        entry=entries[i]; raw,force,strain,disp=_accepted_fields(result,faces,xy,thickness,pads,entry,contacts,backend,ground_mode,penalty_factor)
        for label,array in (('raw',raw),('force',force),('strain',strain),('disp',disp)):
            path=root/f'{label}_{i:04d}.npy';np.save(path,array,allow_pickle=False);add(path)
        path=root/f'result_{i:04d}.json.gz';tmp=path.with_name(path.name+'.tmp')
        meta={k:v for k,v in result.items() if k not in ('element_fields','displacements')}
        with gzip.open(tmp,'wb',compresslevel=3) as f:f.write(encode(meta))
        os.replace(tmp,path);add(path)
        observed[i] = dict(solved_index=i,index=i,case=entry['case'],kind=entry['kind'],action_sha256=entry['action']['sha256'],
            qmax_kPa=max(v['pressure_kPa'] for v in result['rows']),wmax_mm=max(-1000*v['displacement_m'][2] for v in result['rows']),
            global_residual=result['global_residual'],max_nodal_residual=result['max_nodal_residual'],
            iterations=int(result['iterations']),design_eligible=False)
        finish(index, files[start:])

    paths = []
    reused = []
    for index, group in enumerate(groups):
        checkpoint()
        i = group[0]
        marker = prior/f'accepted_{i:04d}.json' if prior is not None else None
        if marker is None or not marker.exists():
            paths.append((index, inventory[i][2:]))
            continue
        if marker.is_symlink():
            raise ValueError('Marcador de retoma inválido.')
        stamp = _read(marker)
        body = stamp['body']
        names = [f'{label}_{i:04d}.{ext}' for label,ext in _RESPONSE_FILES]
        summary = body['summary']
        if (digest(encode(body)) != stamp['sha256'] or body['identity'] != identity
                or body['index'] != i or [f['path'] for f in body['files']] != names
                or summary['index'] != i or summary['solved_index'] != i
                or summary['action_sha256'] != entries[i]['action']['sha256']
                or summary['design_eligible'] is not False):
            raise ValueError('Identidade de retoma inválida.')
        for record in body['files']:
            source = _check(prior, record)
            target = root/record['path']
            shutil.copyfile(source, target)
            add(target)
            if files[-1] != record:
                raise ValueError('Campo alterado durante a retoma.')
        observed[i] = summary
        reused.append(i)
        finish(index, body['files'])
    options = dict(alignment='common_top',backend=backend,ground_mode=ground_mode,
                   penalty_factor=penalty_factor,contact_method=contact_method)
    execute((xy,fs,thickness,contacts,pads,friction_contact),options,paths,case_workers,accept)
    checkpoint()
    if completed != len(groups) or any(row is None for row in observed): raise ValueError('Campanha nativa incompleta; não emitir envolventes.')
    # Validate on-disk files before use. The original arrays are not stacked.
    for record in files: _check(root,record)
    review_rows=_review(root,plans,entries,project,max_working_bytes)
    checkpoint()
    audit=dict(schema=SCHEMA,identity=identity,contact_method=contact_method,projection=projection,variants=observed,solved_count=completed,executed_count=len(paths),reused_indices=reused,workers_used=min(case_workers,len(paths)),review=review_rows,design_eligible=False)
    _write(root/'review.json',audit);add(root/'review.json')
    _write(root/'COMPLETE.json',dict(schema=SCHEMA,identity=identity,files=files,count=len(entries),design_eligible=False))
    return _result(name,audit)


def _review(root,plans,entries,project,budget):
    cs=[v['case'] for v in entries];ks=[v['kind'] for v in entries]; rows=[]
    for name,_,_,plan in plans:
        fields=(np.load(root/f'raw_{i:04d}.npy',mmap_mode='r',allow_pickle=False) for i in range(len(entries)))
        review=review_zone_cases(plan,fields,cs,ks,project=project,max_working_bytes=budget)
        row=report_entry(name,review);row['working_array_estimate_bytes']=review['working_array_estimate_bytes'];rows.append(row)
    return rows


def _result(name,audit):
    # No legacy pad or beam capacities fabricated from native diagnostics.
    cases=[NetworkCaseResult(v['case'],v['kind'],'BLOQUEADO',
        'Resposta nativa aceite numericamente; resistência e qualificação por demonstrar.',iterations=v['iterations']) for v in audit['variants']]
    return NetworkResult(name,cases,status='BLOQUEADO',method='OpenSeesPy ASDShellT3 — topo comum, contacto na base física',
        warnings=['P99 e recuperação nodal são diagnósticos; RAW preservado.',
                  'Sem aprovação estrutural/geotécnica; não usar para execução.'],
        mesh_audit=dict(scope='Campanha T3 preparada, sem promoção ao motor de produção.',
                        native_review=audit['review'],native_campaign={k:v for k,v in audit.items() if k!='review'}))


def replay_native_review(archive_dir,*,max_working_bytes=DEFAULT_BUDGET):
    """Replay only the post-processing of a complete, verified local archive.
    Never reuse it as a new solver result or claim qualification of a changed model.
    """
    root=Path(archive_dir); marker=_read(root/'COMPLETE.json')
    if marker.get('schema')!=SCHEMA or marker.get('design_eligible') is not False: raise ValueError('Arquivo não qualificado.')
    records=marker['files']; names=[v['path'] for v in records]
    if len(set(names))!=len(names): raise ValueError('Manifesto duplicado.')
    for record in records:_check(root,record)
    model_record=_read(root/'model.json');m=model_record['model'];entries=m['cases'];old=_read(root/'review.json')
    # encode() normalizes tuples/numeric keys; once written, the stored model
    # is already normalized. Canonical JSON is therefore hashed directly.
    identity=sha256(json.dumps(m,ensure_ascii=False,sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()
    if not identity==marker['identity']==model_record['identity']==old['identity'] or m['schema']!=SCHEMA or old['design_eligible'] is not False or len(entries)!=marker['count'] or len(old['variants'])!=len(entries): raise ValueError('Identidade da campanha inválida.')
    # Archives through dev.50 used ASDimplex exclusively.
    method = m.get('contact_method', 'ASDimplex')
    if method not in ('ASDimplex','Contact3D') or method != old.get('contact_method','ASDimplex'):
        raise ValueError('Identidade do contacto inválida.')
    expected={'mesh.npz','model.json','review.json'}|{f'{k}_{i:04d}.{ext}' for i in range(len(entries)) for k,ext in [('actions','npy'),*_RESPONSE_FILES]}
    if set(names)!=expected: raise ValueError('Manifesto incompleto.')
    by_path={r['path']:r for r in records}
    if m['mesh']!=by_path['mesh.npz'] or m.get('design_eligible') is not False:
        raise ValueError('Identidade da malha inválida.')
    with np.load(root/'mesh.npz',allow_pickle=False) as z:xy,fs,th=z['xy'],z['faces'],z['thickness']
    for i,(v,o) in enumerate(zip(entries,old['variants'])):
        if v['action']!=by_path[f'actions_{i:04d}.npy'] or v['index']!=i or o['index']!=i or (v['case'],v['kind'])!=(o['case'],o['kind']) or v['action']['sha256']!=o['action_sha256'] or v['action']['path']!=f'actions_{i:04d}.npy':raise ValueError('Inventário de replay inválido.')
        j = o.get('solved_index', i)
        if type(j) is not int or not 0 <= j <= i:
            raise ValueError('Origem da resposta inválida.')
        if j != i:
            if (old['variants'][j].get('solved_index') != j or entries[j]['steps'] != v['steps']
                    or entries[j]['action']['sha256'] != v['action']['sha256']
                    or any(by_path[f'{label}_{i:04d}.{ext}']['sha256'] !=
                           by_path[f'{label}_{j:04d}.{ext}']['sha256'] for label,ext in _RESPONSE_FILES)):
                raise ValueError('Resposta partilhada inconsistente.')
        A=np.load(_check(root,v['action']),mmap_mode='r',allow_pickle=False)
        if A.shape!=(len(xy),6) or not np.allclose(wrench(xy,A),v['applied_wrench'],rtol=1e-10,atol=1e-8):raise ValueError('Ações de replay inválidas.')
        for label,shape in (('raw',(len(fs),3,8)),('force',(len(fs),3,6)),('strain',(len(fs),3,8)),('disp',(len(xy),6))):
            a=np.load(root/f'{label}_{i:04d}.npy',mmap_mode='r',allow_pickle=False)
            if a.shape!=shape or not np.isfinite(a).all():raise ValueError('Campo de replay inválido.')
    if 'solved_count' in old and old['solved_count'] != sum(
            row.get('solved_index') == i for i,row in enumerate(old['variants'])):
        raise ValueError('Número de trajetórias incompatível com o arquivo.')
    plans=_zones(xy,fs,th,[(v['name'],shapely.from_wkb(bytes.fromhex(v['wkb'])),v['theta_rad']) for v in m['zones']])
    recovery='gauss' if m['projection']['method']=='Gauss' else 'opstool'
    project,projection=_projection(recovery)
    if projection!=m['projection']: raise ValueError('Projeção nodal diferente da arquivada; criar uma nova avaliação explícita.')
    audit=dict(old,review=_review(root,plans,entries,project,max_working_bytes),replay_code_sha256=code_digest())
    return _result(m['name'],audit)
