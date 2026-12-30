"""Edit selected beams only. The caller owns persistence and registry validation."""
import math
import tkinter as tk
from tkinter import ttk, messagebox

FIELDS=(
    ('cover_mm','Recobrimento nominal (mm)',''),
    ('stirrup_mm','Diâmetro do estribo (mm)','10'),
    ('aggregate_mm','Dimensão máxima do agregado (mm)',''),
    ('min_pitch_mm','Espaçamento mínimo entre eixos (mm)','100'),
    ('diameters','Diâmetros longitudinais (mm)','10 12 16 20 25'),
    ('search_limit','Máximo de disposições a verificar','1'),
    ('biaxial_divisions','Divisões para N–My–Mz (opcional)',''),
)


def parse_options(values):
    out={}
    for key,label,_ in FIELDS:
        raw=values[key].strip()
        if key=='biaxial_divisions' and not raw:
            continue
        try:
            if key=='diameters':
                bars=sorted(set(map(int,raw.split())))
                if not bars or set(bars)-{10,12,16,20,25,32}:
                    raise ValueError
                out[key]=bars
                continue
            n=float(raw.replace(',','.'))
            if not math.isfinite(n) or n<=0:
                raise ValueError
            if key=='min_pitch_mm' and n<100:
                raise ValueError
            if key=='stirrup_mm' and n not in (6,8,10,12,16):
                raise ValueError
            if key in ('search_limit','biaxial_divisions'):
                if not n.is_integer() or (key=='biaxial_divisions' and n>40):
                    raise ValueError
                n=int(n)
            out[key]=n
        except ValueError:
            raise ValueError('Valor inválido para '+label.lower()) from None
    return out


class BeamDialog:
    def __init__(self,parent,names,data,refresh):
        self.data=data
        self.refresh=refresh
        self.root=w=tk.Toplevel(parent)
        w.title('Vigas de equilíbrio | Triagem preliminar')
        w.transient(parent)
        base=ttk.Frame(w,padding=14)
        base.pack(fill='both',expand=True)
        base.columnconfigure(1,weight=1)
        ttk.Label(base,text='Selecione uma ou mais vigas',font=('Segoe UI',12,'bold')).grid(
            row=0,column=0,columnspan=2,sticky='w')
        left=ttk.Frame(base)
        left.grid(row=1,column=0,sticky='ns',padx=(0,16))
        self.listbox=lb=tk.Listbox(left,selectmode='extended',exportselection=False,width=25,height=10)
        sb=ttk.Scrollbar(left,command=lb.yview)
        lb.configure(yscrollcommand=sb.set)
        sb.pack(side='right',fill='y')
        lb.pack(fill='both',expand=True)
        for name in sorted(names):
            lb.insert('end',name)
        lb.bind('<<ListboxSelect>>',self.load)
        def select_all():
            lb.selection_set(0,'end')
            self.load()
        ttk.Button(base,text='Selecionar todas',command=select_all).grid(row=2,column=0,sticky='w')
        form=ttk.Frame(base)
        form.grid(row=1,column=1,sticky='ew')
        form.columnconfigure(1,weight=1)
        self.fields={}
        for i,(key,label,default) in enumerate(FIELDS):
            self.fields[key]=v=tk.StringVar(w,value=default)
            ttk.Label(form,text=label).grid(row=i,column=0,sticky='w',padx=(0,10),pady=4)
            ttk.Entry(form,textvariable=v,width=20).grid(row=i,column=1,sticky='ew')
        self.inner_tie=tk.BooleanVar(w,value=False)
        ttk.Checkbutton(base,text='Admitir 3.º ramo para corte (amarração por verificar)',
                        variable=self.inner_tie).grid(row=2,column=1,sticky='w')
        self.double_layer=tk.BooleanVar(w,value=False)
        ttk.Checkbutton(base,text='Permitir segunda camada alinhada por face (mínimo vertical igual ao horizontal)',
                        variable=self.double_layer).grid(row=3,column=0,columnspan=2,sticky='w')
        ttk.Label(base,wraplength=610,justify='left',text=(
            'Separe os diâmetros por espaços. Ø32 é excecional. O espaçamento mínimo é 100 mm.\n'
            'Use 1 para verificar a primeira disposição ou mais para procurar alternativas. '
            'Para flexão desviada, indique 1 a 40 divisões. Em branco, a análise biaxial fica desligada. '
            'Mais tentativas e divisões aumentam o tempo de cálculo. Os ELS são uniaxiais.'
        )).grid(row=4,column=0,columnspan=2,sticky='w',pady=10)
        bar=ttk.Frame(base)
        bar.grid(row=5,column=0,columnspan=2,sticky='e')
        for label,cmd in [('Cancelar',w.destroy),('Desativar nas selecionadas',lambda:self.apply(True)),
                          ('Aplicar às selecionadas',self.apply)]:
            ttk.Button(bar,text=label,command=cmd).pack(side='left',padx=3)
        if lb.size()==1:
            select_all()
        w.grab_set()

    def selected(self):
        return [self.listbox.get(i) for i in self.listbox.curselection()]

    def load(self,event=None):
        names=self.selected()
        if len(names)!=1:
            return
        cfg=self.data.get('beam_nm',{}).get(names[0],{}).get('auto',{})
        self.double_layer.set(cfg.get('double_layer',False))
        self.inner_tie.set(cfg.get('inner_tie',False))
        for key,_,default in FIELDS:
            value=cfg.get(key,default)
            self.fields[key].set(' '.join(map(str,value)) if isinstance(value,list) else value)

    def apply(self,remove=False):
        names=self.selected()
        if not names:
            return messagebox.showwarning('Vigas','Selecione pelo menos uma viga.',parent=self.root)
        options=dict(self.data.get('beam_nm',{}))
        try:
            cfg=None if remove else parse_options({k:v.get() for k,v in self.fields.items()})
            if cfg is not None and self.double_layer.get():
                cfg['double_layer']=True
            if cfg is not None and self.inner_tie.get():
                cfg['inner_tie']=True
        except ValueError as exc:
            return messagebox.showerror('Vigas',str(exc),parent=self.root)
        count=sum(n in options for n in names)
        if count and not messagebox.askyesno('Vigas',
                f'Substituir ou remover as configurações existentes de {count} viga(s), incluindo candidatos manuais?',
                parent=self.root):
            return
        from copy import deepcopy
        for n in names:
            if remove:
                options.pop(n,None)
            else:
                options[n]={'auto':deepcopy(cfg)}
        if options:
            self.data['beam_nm']=options
        else:
            self.data.pop('beam_nm',None)
        self.refresh()
        self.root.destroy()
