"""Modal vertical modulus calculator; no changes until explicit confirmation."""
import tkinter as tk
from tkinter import ttk,messagebox
from .vertical_estimate import METHODS, estimate, describe


def estimate_ks_dialog(parent, members, *, q_hint='', w_hint='', selected=None):
    # Members are copied from the live network, not guessed from global geometry.
    win=tk.Toplevel(parent);win.title('Módulo de reação vertical · ks');win.transient(parent)
    frame=ttk.Frame(win,padding=16);frame.pack(fill='both',expand=True);frame.columnconfigure(1,weight=1)
    ttk.Label(frame,text='Estimativa do módulo de reação vertical',font=('Segoe UI',13,'bold')).grid(row=0,column=0,columnspan=2,sticky='w')
    byname={m['name']:m for m in members}; names=list(byname)
    target=tk.StringVar(value=selected if selected in names else names[0]); method=tk.StringVar(value=METHODS['elastic']);source=tk.StringVar()
    fields={k:tk.StringVar(value=v) for k,v in dict(Es_MPa='',nu='0.30',Is='1.0',dq_kPa='',dw_mm='',scale='',ks='').items()}
    ttk.Label(frame,text='Fundação').grid(row=1,column=0,sticky='w');ttk.Combobox(frame,textvariable=target,values=names+(['Todas as fundações'] if len(names)>1 else []),state='readonly',width=32).grid(row=1,column=1,sticky='ew',pady=4)
    ttk.Label(frame,text='Método').grid(row=2,column=0,sticky='w');ttk.Combobox(frame,textvariable=method,values=list(METHODS.values()),state='readonly',width=58).grid(row=2,column=1,sticky='ew',pady=4)
    body=ttk.Frame(frame);body.grid(row=3,column=0,columnspan=2,sticky='ew');body.columnconfigure(1,weight=1)
    ttk.Label(frame,text='Origem / hipótese de estudo').grid(row=4,column=0,sticky='w',pady=6);ttk.Entry(frame,textvariable=source).grid(row=4,column=1,sticky='ew')
    note=tk.StringVar();ttk.Label(frame,textvariable=note,wraplength=620,justify='left').grid(row=5,column=0,columnspan=2,sticky='w',pady=5)
    output=tk.Text(frame,height=7,width=74,wrap='word',state='disabled');output.grid(row=6,column=0,columnspan=2,sticky='ew',pady=4)
    ok=tk.BooleanVar(value=False);ttk.Checkbutton(frame,text='Confirmo as hipóteses para estudo; não constituem validação geotécnica.',variable=ok).grid(row=7,column=0,columnspan=2,sticky='w')
    result=[None];labels={'Es_MPa':'Es (MPa)','nu':'ν do terreno','Is':'Fator de influência Is','dq_kPa':'Pressão / incremento (kPa)','dw_mm':'Assentamento / incremento (mm)','scale':'Fator de escala fundamentado','ks':'ks (kN/m³)'}
    keys={'elastic':('Es_MPa','nu','Is'),'settlement':('dq_kPa','dw_mm'),'plate':('dq_kPa','dw_mm','scale'),'reference':('dq_kPa','dw_mm'),'manual':('ks',)}
    def mode():return next(k for k,v in METHODS.items() if v==method.get())
    def values():
        chosen=members if target.get()=='Todas as fundações' else [byname[target.get()]]
        return {m['name']:estimate(mode(),{k:v.get() for k,v in fields.items()},m['B'],m['L'],source.get()) for m in chosen}
    def refresh(*_):
        ok.set(False)
        try:
            out=values();first=next(iter(out.values()));note.set(first['formula']+'\n'+first['reference']+('\nOs mesmos parâmetros de entrada são aplicados a todas as sapatas; confirme a adequação individual.' if len(out)>1 else ''));s='\n'.join(f'{k}: B×L={v["B"]:g}×{v["L"]:g} m | ks={v["ks_kN_m3"]:,.2f} kN/m³' for k,v in out.items())
        except (ValueError,KeyError) as exc:s=str(exc)
        output.configure(state='normal');output.delete('1.0','end');output.insert('1.0',s);output.configure(state='disabled')
    def rebuild(*_):
        # Only the hypothetical reference method may suggest design limits.
        if mode()=='reference':
            fields['dq_kPa'].set(str(q_hint));fields['dw_mm'].set(str(w_hint))
            source.set('Hipótese de estudo: limites ELS da aba Terreno' if q_hint and w_hint else 'Hipótese de estudo: confirmar limites ELS')
        else:
            fields['dq_kPa'].set('');fields['dw_mm'].set('')
            if source.get().startswith('Hipótese de estudo:'):source.set('')
        for w in body.winfo_children():w.destroy()
        for i,k in enumerate(keys[mode()]):
            ttk.Label(body,text=labels[k]).grid(row=i,column=0,sticky='w',padx=(0,12),pady=4);ttk.Entry(body,textvariable=fields[k],state='readonly' if mode()=='reference' and ((k=='dq_kPa' and q_hint) or (k=='dw_mm' and w_hint)) else 'normal').grid(row=i,column=1,sticky='ew',pady=4)
        note.set({'elastic':'Hipótese elástica. Confirme Is para a geometria e rigidez; ν=0,30 e Is=1 são apenas sugestões.', 'settlement':'Use assentamento calculado independentemente ou medido na fundação real.', 'plate':'Introduza o fator de transposição fundamentado da placa para a fundação; não é automático.', 'reference':'Cenário hipotético. Não caracteriza o solo nem demonstra assentamentos.', 'manual':'Indique o valor e a respetiva fonte.'}[mode()]);refresh()
    for v in [target,source,*fields.values()]:v.trace_add('write',refresh)
    method.trace_add('write',rebuild);rebuild()
    def apply():
        try:
            if not ok.get():raise ValueError('Confirme as hipóteses antes de aplicar.')
            result[0]=values();win.destroy()
        except (ValueError,KeyError) as exc:messagebox.showerror('FootingsEC7',str(exc),parent=win)
    bar=ttk.Frame(frame);bar.grid(row=8,column=0,columnspan=2,sticky='ew',pady=(10,0))
    ttk.Button(bar,text='Cancelar',command=win.destroy).pack(side='right');ttk.Button(bar,text='Aplicar estimativa',command=apply).pack(side='right',padx=8)
    win.bind('<Escape>',lambda e:win.destroy());previous=parent.grab_current();win.grab_set()
    try:parent.wait_window(win)
    finally:
        if previous is not None and previous.winfo_exists():previous.grab_set()
    return result[0]
