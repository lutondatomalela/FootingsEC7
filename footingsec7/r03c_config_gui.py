"""Typed forms for new and existing R03C settings (no JSON syntax editing).
Advanced settings use a structured tree of objects/lists and scalar values.
"""
import json
from pathlib import Path
import math
import tkinter as tk
from tkinter import font as tkfont,ttk,filedialog,messagebox,simpledialog
from .r03c_config import FIELDS,proposed_values,build_settings


class ConfigWindow:
    def __init__(self,parent,project,initial,on_saved,project_path=None):
        self.parent=parent;self.project=project;self.callback=on_saved;self.data=initial;self.project_path=Path(project_path).resolve() if project_path else None
        self.root=tk.Toplevel(parent);self.root.title('FootingsEC7 | Configuração do estudo');self.root.geometry('940x680');self.root.minsize(680,460)
        base=ttk.Frame(self.root,padding=12);base.pack(fill='both',expand=True)
        ttk.Label(base,text='Configuração do estudo R03C',font=('Segoe UI',17,'bold')).pack(anchor='w')
        ttk.Label(base,text='Gerar parâmetros ou editar a configuração existente. Rever todas as hipóteses antes de guardar.',wraplength=790).pack(anchor='w',pady=(4,9))
        book=ttk.Notebook(base);book.pack(fill='both',expand=True)
        basic=ttk.Frame(book);book.add(basic,text='Nova configuração')
        canvas=tk.Canvas(basic,highlightthickness=0);scroll=ttk.Scrollbar(basic,command=canvas.yview);canvas.configure(yscrollcommand=scroll.set);scroll.pack(side='right',fill='y');canvas.pack(side='left',fill='both',expand=True)
        form=ttk.Frame(canvas,padding=10);window=canvas.create_window(0,0,window=form,anchor='nw');form.bind('<Configure>',lambda _:canvas.configure(scrollregion=canvas.bbox('all')));canvas.bind('<Configure>',lambda e:canvas.itemconfigure(window,width=e.width))
        form.columnconfigure(1,weight=1);self.fields={};values=proposed_values(project)
        for row,(k,label) in enumerate(FIELDS):
            value=values.get(k);v=tk.StringVar(form,value='' if value is None else str(value));self.fields[k]=v
            ttk.Label(form,text=label,wraplength=400).grid(row=row,column=0,sticky='w',padx=(0,10),pady=3);ttk.Entry(form,textvariable=v).grid(row=row,column=1,sticky='ew',pady=3)
        self.patches=tk.BooleanVar(form,value=False);self.cages=tk.BooleanVar(form,value=True)
        ttk.Checkbutton(form,text='Propor áreas físicas a partir das secções declaradas no projeto (rever a classificação).',variable=self.patches).grid(row=len(FIELDS),column=0,columnspan=2,sticky='w',pady=6)
        ttk.Checkbutton(form,text='Gerar catálogo longitudinal simétrico, sem armadura transversal presumida.',variable=self.cages).grid(row=len(FIELDS)+1,column=0,columnspan=2,sticky='w')
        self.point_axes=tk.BooleanVar(form,value=False)
        ttk.Checkbutton(form,text='Paredes com apoios pontuais independentes — assumir bx e ly nos eixos globais X e Y.',
                        variable=self.point_axes).grid(row=len(FIELDS)+2,column=0,columnspan=2,sticky='w')
        ttk.Button(form,text='Gerar configuração para revisão',command=self.generate).grid(row=len(FIELDS)+3,column=0,columnspan=2,sticky='w',pady=10)
        adv=ttk.Frame(book,padding=8);book.add(adv,text='Revisão e configuração avançada');self.book=book;self.adv=adv
        self.tree=ttk.Treeview(adv,columns=('type','value'),show='tree headings',selectmode='browse');self.tree.heading('#0',text='Parâmetro');self.tree.heading('type',text='Tipo');self.tree.heading('value',text='Valor');self.tree.column('#0',width=280);self.tree.column('type',width=75,stretch=False);self.tree.column('value',width=470)
        sx=ttk.Scrollbar(adv,orient='horizontal',command=self.tree.xview)
        sx.pack(side='bottom',fill='x')
        self.tree.configure(xscrollcommand=sx.set)
        self.tree.column('#0',minwidth=260)
        self.tree.column('type',minwidth=90,width=90)
        sy=ttk.Scrollbar(adv,command=self.tree.yview);self.tree.configure(yscrollcommand=sy.set);sy.pack(side='right',fill='y');self.tree.pack(fill='both',expand=True);self.tree.bind('<Double-1>',lambda _:self.edit())
        bar=ttk.Frame(adv);bar.pack(side='bottom',fill='x',pady=(8,0),before=sx)
        for label,cmd in [('Editar valor',self.edit),('Adicionar',self.add),('Remover',self.remove),('Vigas…',self.beams),('Guardar como…',self.save)]:ttk.Button(bar,text=label,command=cmd).pack(side='left',padx=(0,6))
        self.refresh()
        if initial is not None:book.select(adv)

    def beams(self):
        from .r03c_registry import read_registry
        from .r03c_beam_gui import BeamDialog
        try:
            if not isinstance(self.data,dict):
                raise ValueError('Gere primeiro a configuração do estudo.')
            plan=read_registry(self.project,standalone_properties=self.data.get('standalone_properties'))
            if not plan.beams:
                raise ValueError('O projeto não contém vigas de equilíbrio.')
            BeamDialog(self.root,[b['name'] for b in plan.beams],self.data,self.refresh)
        except Exception as exc:
            messagebox.showerror('Vigas',str(exc),parent=self.root)

    def generate(self):
        try:
            if self.data is not None and not messagebox.askyesno('Substituir configuração','Gerar de novo substitui a configuração em edição, incluindo refinamentos e candidatos especiais. Continuar?',parent=self.root):return
            self.data=build_settings(self.project,{k:v.get() for k,v in self.fields.items()},generate_patches=self.patches.get(),generate_cages=self.cages.get(),point_axes_global=self.point_axes.get());self.refresh();self.book.select(self.adv)
            messagebox.showinfo('Revisão','Rever os parâmetros e áreas físicas de carga. Para malhas adicionais, partições, reforços e contornos, utilizar a árvore de configuração. Não são inferidos apoios de parede a partir dos IDs dos nós.',parent=self.root)
        except Exception as exc:messagebox.showerror('Configuração R03C',str(exc),parent=self.root)

    def refresh(self):
        self.tree.delete(*self.tree.get_children());self.paths={}
        font=tkfont.Font(root=self.root,font=ttk.Style(self.root).lookup('Treeview','font') or 'TkDefaultFont')
        widths=[260,240]
        def item(parent,key,v,path):
            widths[0]=max(widths[0],font.measure(str(key))+25*(len(path)+1)+12)
            if not isinstance(v,(dict,list)):
                widths[1]=max(widths[1],font.measure(str(v))+24)
            typ='objeto' if isinstance(v,dict) else 'lista' if isinstance(v,list) else 'nulo' if v is None else 'lógico' if isinstance(v,bool) else 'número' if isinstance(v,(int,float)) else 'texto'
            i=self.tree.insert(parent,'end',text=str(key),values=(typ,'' if isinstance(v,(dict,list)) else str(v)),open=len(path)<2);self.paths[i]=path
            if isinstance(v,dict):
                for k,x in v.items():item(i,k,x,path+(k,))
            elif isinstance(v,list):
                for k,x in enumerate(v):item(i,k,x,path+(k,))
        if self.data is not None:item('','Configuração',self.data,())

        for column,width in zip(('#0','value'),widths):
            self.tree.column(column,minwidth=width,width=width)
        self.tree.xview_moveto(0)

    def selected(self):
        sel=self.tree.selection()
        if not sel:raise ValueError('Selecionar um parâmetro.')
        path=self.paths[sel[0]];v=self.data
        for k in path:v=v[k]
        return path,v

    def parent_value(self,path):
        v=self.data
        for k in path[:-1]:v=v[k]
        return v

    def scalar(self,v):
        if isinstance(v,bool):
            q=messagebox.askyesnocancel('Valor lógico','Selecionar Sim (verdadeiro) ou Não (falso).',parent=self.root);return v if q is None else q
        if v is None:return simpledialog.askstring('Valor','Introduzir texto; cancelar para manter nulo.',parent=self.root)
        q=simpledialog.askstring('Valor','Novo valor:',initialvalue=str(v),parent=self.root)
        if q is None:return v
        if isinstance(v,int):return int(q)
        if isinstance(v,float):
            n=float(q.replace(',','.'))
            if not math.isfinite(n):raise ValueError('Número não finito.')
            return n
        return q

    def edit(self):
        try:
            path,v=self.selected()
            if isinstance(v,(dict,list)) or not path:return
            self.parent_value(path)[path[-1]]=self.scalar(v);self.refresh()
        except Exception as exc:messagebox.showerror('Configuração',str(exc),parent=self.root)

    def add(self):
        try:
            path,v=self.selected()
            if not isinstance(v,(dict,list)):raise ValueError('Selecionar um objeto ou lista.')
            k=len(v) if isinstance(v,list) else simpledialog.askstring('Nome','Nome do novo parâmetro:',parent=self.root)
            if k is None:return
            if isinstance(v,dict) and (not k.strip() or k in v):raise ValueError('Nome vazio ou existente.')
            typ=simpledialog.askstring('Tipo','Tipo: objeto, lista, texto, número, inteiro, lógico ou nulo',initialvalue='texto',parent=self.root)
            if typ is None:return
            defaults={'objeto':{},'lista':[],'texto':'','número':0.,'inteiro':0,'lógico':False,'nulo':None}
            if typ not in defaults:raise ValueError('Tipo inválido.')
            x=defaults[typ]
            if isinstance(v,list):v.append(x)
            else:v[k]=x
            self.refresh()
        except Exception as exc:messagebox.showerror('Configuração',str(exc),parent=self.root)

    def remove(self):
        try:
            path,v=self.selected()
            if not path:raise ValueError('Não remover a raiz.')
            if messagebox.askyesno('Remover','Remover o parâmetro selecionado?',parent=self.root):
                del self.parent_value(path)[path[-1]];self.refresh()
        except Exception as exc:messagebox.showerror('Configuração',str(exc),parent=self.root)

    def save(self):
        try:
            if not isinstance(self.data,dict):raise ValueError('Gerar primeiro uma configuração.')
            p=filedialog.asksaveasfilename(parent=self.root,title='Guardar configuração R03C',defaultextension='.json',filetypes=[('Configuração R03C','*.json')])
            if not p:return
            if self.project_path is not None and Path(p).resolve()==self.project_path:raise ValueError('Não substituir o ficheiro do projeto pela configuração.')
            Path(p).write_text(json.dumps(self.data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');self.callback(p);self.root.destroy()
        except Exception as exc:messagebox.showerror('Configuração',str(exc),parent=self.root)
