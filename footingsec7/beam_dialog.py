"""Compact editor for one physical beam; advanced settings are preserved."""
from copy import deepcopy
import tkinter as tk
from tkinter import ttk,messagebox
from .interface_estimate import number, uniform_ks, check_estimated_reference, PREFIX
from .interface_dialog import estimate_dialog
from .network_opensees3d import NetworkFriction3D
from .network_catalog import resolve_network_joint_beams
from .foundation_network import NetworkPad, NetworkBeam, _validate

ADVANCED=object()

def edit_beam(parent, config, registry, coords, phi, *, q_hint="", w_hint=""):
    cfg=deepcopy(config);b=cfg['beams'][0];members=cfg['members']
    existing=any(e['name']==cfg['name'] for e in registry)
    win=tk.Toplevel(parent);win.title('Viga de equilíbrio');win.transient(parent)
    win.resizable(True,True);win.minsize(480,380)
    outer=ttk.Frame(win,padding=16);outer.pack(fill='both',expand=True)
    ttk.Label(outer,text='VIGA DE EQUILÍBRIO',style='Title.TLabel').pack(anchor='w')
    ttk.Label(outer,text=f'{b["start"]}  →  {b["end"]}  |  Nós: {b.get("start_node","CENTRO")} / {b.get("end_node","CENTRO")}').pack(anchor='w',pady=(4,12))
    grid=ttk.Frame(outer);grid.pack(fill='x');grid.columnconfigure(1,weight=1)
    vars={};row=0
    def field(key,label,value,readonly=False):
        nonlocal row
        v=tk.StringVar(value=str(value));vars[key]=v
        ttk.Label(grid,text=label).grid(row=row,column=0,sticky='w',pady=4,padx=(0,12))
        ent=ttk.Entry(grid,textvariable=v,state='readonly' if readonly else 'normal');ent.grid(row=row,column=1,sticky='ew',pady=4);row+=1
    field('name','Designação',cfg['name'],existing)
    field('b','Largura b (m)',b['b']);field('h','Altura h (m)',b['h'])
    for i,m in enumerate(members):field(f'ks{i}',f'{m["name"]} · ks (kN/m³)',m['ks_kN_m3'])
    f=cfg.get('friction_contact') or {};on=tk.BooleanVar(value=bool(f))
    ttk.Checkbutton(grid,text='Contacto tangencial experimental',variable=on).grid(row=row,column=0,columnspan=2,sticky='w',pady=(8,2));row+=1
    field('mu','Coeficiente μ',f.get('mu',''));field('kt','kt (kN/m³)',f.get('kt_kN_m3',''))
    field('ref','Origem / hipóteses',f.get('reference',''))
    per=deepcopy(f.get('by_pad',{}))
    def estimate():
        try:
            from .interface_estimate import contact_settings
            ks={m['name']:number(vars[f'ks{i}'].get(),'ks') for i,m in enumerate(members)};out=estimate_dialog(win,ks,phi)
            if out is not None:
                record=contact_settings(out);per.clear();per.update(record.get('by_pad',{}))
                vars['mu'].set(f'{record["mu"]:.12g}');vars['kt'].set(f'{record["kt_kN_m3"]:.12g}');vars['ref'].set(record['reference']);on.set(True)
        except ValueError as exc:messagebox.showerror('FootingsEC7',str(exc),parent=win)
    def estimate_vertical():
        from .vertical_dialog import estimate_ks_dialog
        out=estimate_ks_dialog(win,members,q_hint=q_hint,w_hint=w_hint)
        if out is None:return
        for i,m in enumerate(members):
            if m['name'] in out:vars[f'ks{i}'].set(f'{out[m["name"]]["ks_kN_m3"]:.12g}')
        cfg.setdefault('ks_estimates',{}).update(out)
    row_est=ttk.Frame(outer);row_est.pack(fill='x',pady=(6,4))
    ttk.Button(row_est,text='Estimar ks…',command=estimate_vertical).pack(side='left')
    ttk.Button(row_est,text='Estimar μ e kt…',command=estimate).pack(side='left',padx=8)
    ttk.Label(outer,text='O cálculo inclui automaticamente todas as ligações do conjunto. Os parâmetros comuns têm de ser coerentes. EC2/EC7 do conjunto por verificar.',wraplength=460).pack(anchor='w',pady=6)
    answer=[None]
    def save():
        try:
            new=deepcopy(cfg);beam=new['beams'][0];nm=vars['name'].get().strip()
            if not nm or len(nm)>90:raise ValueError('Designação inválida.')
            new['name']=nm
            if not existing:beam['name']=nm
            beam.update(b=number(vars['b'].get(),'b'),h=number(vars['h'].get(),'h'))
            for i,m in enumerate(new['members']):m['ks_kN_m3']=number(vars[f'ks{i}'].get(),'ks')
            from .vertical_estimate import validate_record
            for m in new['members']:
                rec=new.get('ks_estimates',{}).get(m['name'])
                if rec:validate_record(rec,m)
            if on.get():
                f=dict(mu=number(vars['mu'].get(),'μ'),kt_kN_m3=number(vars['kt'].get(),'kt'),reference=vars['ref'].get().strip())
                if per:
                    from math import isclose
                    first=next(iter(per.values()))
                    if f['reference']!='Parâmetros por sapata — consultar estimativas individuais.' or not isclose(f['mu'],first['mu'],rel_tol=1e-9) or not isclose(f['kt_kN_m3'],first['kt_kN_m3'],rel_tol=1e-9):raise ValueError('Reestime os parâmetros por sapata ou use o editor avançado.')
                    f['by_pad']=deepcopy(per)
                friction=NetworkFriction3D(**f);friction.validate()
                for m in new['members']:
                    local=friction.for_pad(m['name'])
                    if local.reference.startswith(PREFIX):check_estimated_reference(local.reference,local.mu,local.kt_kN_m3,m['ks_kN_m3'])
                new['friction_contact']=f
            else:new.pop('friction_contact',None)
            resolved=resolve_network_joint_beams(new['beams'],registry,coords,members=new['members'])
            _validate([NetworkPad(**{k:v for k,v in m.items() if k!='Ecm_source'}) for m in new['members']], [NetworkBeam(**{k:v for k,v in beam.items() if k!='Ecm_source'}) for beam in resolved],[],grid=10)
            answer[0]=new;win.destroy()
        except (ValueError,TypeError,KeyError) as exc:messagebox.showerror('FootingsEC7',str(exc),parent=win)
    def advanced():answer[0]=ADVANCED;win.destroy()
    bar=ttk.Frame(outer);bar.pack(fill='x',pady=(10,0))
    ttk.Button(bar,text='Avançado…',command=advanced).pack(side='left')
    ttk.Button(bar,text='Guardar viga',command=save).pack(side='right')
    ttk.Button(bar,text='Cancelar',command=win.destroy).pack(side='right',padx=5)
    win.grab_set();win.wait_window();return answer[0]
