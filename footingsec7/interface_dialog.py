"""Shared, modal estimator for existing tangential contact editors."""
import tkinter as tk
from tkinter import ttk, messagebox
from .interface_estimate import estimate_interface, INTERFACES, EC7, GAZETAS


def estimate_dialog(parent, ks, phi_hint='', title='Contacto solo–estrutura'):
    """ks: mapping of labels to actual vertical subgrade moduli. Cancel is non-mutating."""
    win=tk.Toplevel(parent); win.title(title); win.transient(parent)
    win.resizable(True,False)
    outer=ttk.Frame(win,padding=16); outer.pack(fill='both',expand=True)
    outer.columnconfigure(1,weight=1)
    ttk.Label(outer,text='Estimativa de μ e kt',font=('Segoe UI',13,'bold')).grid(row=0,column=0,columnspan=2,sticky='w')
    ttk.Label(outer,text='Hipótese drenada, sem coesão. Valores para análise numérica preliminar, não para aprovação EC7.',wraplength=550).grid(row=1,column=0,columnspan=2,sticky='w',pady=(4,10))
    phi=tk.StringVar(value=str(phi_hint)); condition=tk.StringVar(value='')
    ratio=tk.StringVar(value=''); nu=tk.StringVar(value='0.30'); source=tk.StringVar(value='')
    confirmed=tk.BooleanVar(value=False); result=[None]
    def label(row,text): ttk.Label(outer,text=text).grid(row=row,column=0,sticky='w',pady=3,padx=(0,12))
    label(2,'φcv,k — estado crítico [°]'); ttk.Entry(outer,textvariable=phi,width=17).grid(row=2,column=1,sticky='ew')
    ttk.Label(outer,text='Confirme φcv,k: a sugestão de φ′k do projeto pode não corresponder ao estado crítico.',wraplength=550).grid(row=3,column=0,columnspan=2,sticky='w')
    label(4,'Tipo de interface'); combo=ttk.Combobox(outer,textvariable=condition,values=list(INTERFACES),state='readonly',width=48); combo.grid(row=4,column=1,sticky='ew')
    label(5,'δ/φcv'); ratio_entry=ttk.Entry(outer,textvariable=ratio);ratio_entry.grid(row=5,column=1,sticky='ew')
    def set_ratio(*_):
        val=INTERFACES.get(condition.get()); ratio_entry.configure(state='normal')
        if val is not None: ratio.set(str(val)); ratio_entry.configure(state='readonly')
        else: ratio.set('')
    condition.trace_add('write',set_ratio)
    label(6,'ν — coef. de Poisson do SOLO'); ttk.Entry(outer,textvariable=nu).grid(row=6,column=1,sticky='ew')
    ttk.Label(outer,text='0,30 é apenas uma hipótese inicial editável; não é o ν do betão.',wraplength=550).grid(row=7,column=0,columnspan=2,sticky='w')
    label(8,'ks — módulo vertical [kN/m³]'); ttk.Label(outer,text='; '.join(f'{k}: {v:g}' for k,v in ks.items()),wraplength=330).grid(row=8,column=1,sticky='w')
    label(9,'Origem / hipótese de estudo'); ttk.Entry(outer,textvariable=source).grid(row=9,column=1,sticky='ew')
    ttk.Label(outer,text='μk = tan(δ); δ = (δ/φcv) × φcv,k\nkt ≈ ks × 2(1−ν)/(2−ν)\n'+EC7+'; '+GAZETAS+'\nBase circular rígida superficial, semiespaço homogéneo elástico, rigidezes estáticas por igual área. Não representa diretamente ensaio de interface; sem efeitos de forma, profundidade ou estratificação.',wraplength=550,justify='left').grid(row=10,column=0,columnspan=2,sticky='w',pady=(12,5))
    output=tk.StringVar(value='Selecione a interface e confirme os parâmetros.')
    ttk.Label(outer,textvariable=output,wraplength=550,justify='left',font=('Segoe UI',10,'bold')).grid(row=11,column=0,columnspan=2,sticky='w',pady=8)
    def estimates():
        if condition.get() not in INTERFACES: raise ValueError('Selecione a condição da interface.')
        return {key:estimate_interface(phi.get(),ratio.get(),nu.get(),v) for key,v in ks.items()}
    def refresh(*_):
        confirmed.set(False)
        try:
            vals=estimates();output.set('\n'.join(f'{key}: δ={v.delta:.2f}° | μk={v.mu:.6f} | kt={v.kt:.2f} kN/m³' for key,v in vals.items()))
        except ValueError as exc: output.set(str(exc))
    for var in (phi,ratio,nu,condition,source): var.trace_add('write',refresh)
    ttk.Checkbutton(outer,text='Confirmo as hipóteses para estudo preliminar (não validação geotécnica).',variable=confirmed).grid(row=12,column=0,columnspan=2,sticky='w',pady=5)
    footer=ttk.Frame(outer); footer.grid(row=13,column=0,columnspan=2,sticky='ew',pady=(10,0))
    def apply():
        try:
            if not confirmed.get(): raise ValueError('Confirme expressamente as hipóteses.')
            vals=estimates()
            result[0]={key:(v,v.reference(source.get(),condition.get())) for key,v in vals.items()}
            win.destroy()
        except ValueError as exc: messagebox.showerror(title,str(exc),parent=win)
    ttk.Button(footer,text='Cancelar',command=win.destroy).pack(side='right')
    ttk.Button(footer,text='Aplicar estimativa',command=apply).pack(side='right',padx=8)
    win.bind('<Escape>',lambda _e:win.destroy())
    previous=parent.grab_current(); win.grab_set()
    try: parent.wait_window(win)
    finally:
        if previous is not None and previous.winfo_exists(): previous.grab_set()
    return result[0]
