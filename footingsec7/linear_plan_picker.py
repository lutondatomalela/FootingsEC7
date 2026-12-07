"""Editor genérico de polilinhas por clique em nós com reações lineares importadas.

Sem dependência de nomes/cadastros específicos. A atribuição dos comprimentos
tributários acontece apenas na confirmação consciente do traçado.
"""
from __future__ import annotations
import math
import tkinter as tk
from tkinter import ttk, messagebox
from collections import Counter
from .linear_actions_workflow import build_mapped_actions, LinearWorkflowError, case_classes
from .linear_reactions import convert_line_case
from .wall_geometry import draw_wall_network, wall_network_bounds
from .extended import WallSegment


def _sort_id(value):
    return (0, int(value)) if str(value).isdigit() else (1, str(value))


class LinearPlanPicker:
    def __init__(self, parent, catalog, coords, kind, *, classifications,
                 on_apply, on_single=None, initial_paths=None, width_m=4., length_m=3., wall_thickness=.20,
                 compression_positive=True, invert_transverse=False):
        self.catalog, self.coords, self.kind, self.classifications = catalog, coords, kind, classifications
        self.compression_positive, self.invert_transverse = compression_positive, invert_transverse
        self.on_apply = on_apply
        self.on_single = on_single
        self.valid_nodes = {n: (float(coords[n]['x']),float(coords[n]['y']),float(coords[n].get('z',0)))
                            for n in catalog.eligible if n in coords and all(k in coords[n] for k in ('x','y'))}
        self.paths = [dict(nodes=list(p['nodes']),closed=bool(p.get('closed'))) for p in (initial_paths or [])]
        self.active=[]
        self.scale=1.; self.pan=(0.,0.)
        self.width_m, self.length_m = width_m, length_m
        self.win=tk.Toplevel(parent)
        self.win.title('Fundação · selecionar nós e desenhar paredes')
        self.win.geometry('1250x770');self.win.minsize(940,610)
        self.win.transient(parent)
        self.win.grab_set()
        main=ttk.Frame(self.win,padding=12);main.pack(fill='both',expand=True)
        ttk.Label(main,text='SELEÇÃO DOS NÓS E TRAÇADO DA FUNDAÇÃO',font=('Segoe UI',13,'bold')).pack(anchor='w')
        ttk.Label(main,text=('Clique nos nós por ordem para desenhar os eixos das paredes. '
                            'Termine uma parede ou feche um contorno; pode criar várias polilinhas independentes. '
                            'Só serão utilizadas as reações dos IDs incluídos.'),wraplength=1160).pack(anchor='w',pady=(3,8))
        bar=ttk.Frame(main);bar.pack(fill='x',pady=(0,8))
        self.floor=tk.StringVar(value='Todas as cotas')
        floors=sorted(set(round(p[2],2) for p in self.valid_nodes.values()))
        ttk.Label(bar,text='Cota Z').pack(side='left')
        sel=ttk.Combobox(bar,textvariable=self.floor,values=['Todas as cotas']+[f'{v:.2f}' for v in floors],state='readonly',width=16)
        sel.pack(side='left',padx=(5,15));sel.bind('<<ComboboxSelected>>',lambda _e:self.draw())
        ttk.Label(bar,text='Adicionar nó por ID').pack(side='left')
        self.node=tk.StringVar();ent=ttk.Entry(bar,textvariable=self.node,width=16);ent.pack(side='left',padx=4)
        ent.bind('<Return>',lambda _e:self.add_node(self.node.get()))
        ttk.Button(bar,text='Adicionar',command=lambda:self.add_node(self.node.get())).pack(side='left',padx=(2,14))
        if kind=='strip' and on_single is not None:
            ttk.Button(bar,text='Usar um ID (carga uniforme)',command=self.apply_single).pack(side='left',padx=(2,8))
        ttk.Button(bar,text='Concluir parede',command=lambda:self.finish(False)).pack(side='left',padx=3)
        ttk.Button(bar,text='Fechar contorno',command=lambda:self.finish(True)).pack(side='left',padx=3)
        ttk.Button(bar,text='Desfazer ponto',command=self.undo).pack(side='left',padx=3)
        ttk.Button(bar,text='Remover último traçado',command=self.remove_last).pack(side='left',padx=3)
        body=ttk.Panedwindow(main,orient='horizontal');body.pack(fill='both',expand=True)
        left=ttk.Frame(body);right=ttk.Frame(body)
        body.add(left,weight=3);body.add(right,weight=2)
        self.canvas=tk.Canvas(left,bg='#f8fafc',highlightbackground='#d4dfe9',highlightthickness=1)
        self.canvas.pack(fill='both',expand=True)
        self.canvas.bind('<Configure>',lambda _e:self.draw())
        self.canvas.bind('<Button-1>',self.clicked)
        self.canvas.bind('<MouseWheel>',self.zoom)
        self.canvas.bind('<Button-4>',lambda e:self.zoom(e,1.15))
        self.canvas.bind('<Button-5>',lambda e:self.zoom(e,1/1.15))
        self.canvas.bind('<ButtonPress-2>',self.pan_start)
        self.canvas.bind('<B2-Motion>',self.pan_move)
        self.positions={}
        self.summary=tk.StringVar(value='');ttk.Label(right,textvariable=self.summary,wraplength=420).pack(anchor='w',pady=(0,6))
        self.paths_list=tk.Listbox(right,height=3,exportselection=False)
        self.paths_list.pack(fill='x',pady=4)
        ttk.Label(right,text='REAÇÕES DOS NÓS SELECIONADOS',font=('Segoe UI',10,'bold')).pack(anchor='w',pady=(6,4))
        self.kind_filter=tk.StringVar(value='Todas')
        cmb=ttk.Combobox(right,textvariable=self.kind_filter,state='readonly',width=26,
                         values=('Todas','ELU','ELS característica','ELS frequente','ELS quase permanente','Não classificadas'))
        cmb.pack(anchor='w',pady=3);cmb.bind('<<ComboboxSelected>>',lambda _e:self.update_reactions())
        treeframe=ttk.Frame(right);treeframe.pack(fill='both',expand=True,pady=5)
        cols=('id','case','type','fz','mx','my')
        self.tree=ttk.Treeview(treeframe,columns=cols,show='headings',height=9)
        for k,label,w in zip(cols,('Nó','Comb.','Tipo','FZ kN/m','MX kNm/m','MY kNm/m'),(75,68,114,85,92,92)):
            self.tree.heading(k,text=label);self.tree.column(k,width=w,stretch=k=='type',anchor='center')
        self.tree.pack(side='left',fill='both',expand=True)
        sc=ttk.Scrollbar(treeframe,orient='vertical',command=self.tree.yview);sc.pack(side='right',fill='y')
        self.tree.configure(yscrollcommand=sc.set)
        foot=ttk.Frame(main);foot.pack(fill='x',pady=(10,0))
        ttk.Label(foot,text='Espessura parede [m]').pack(side='left')
        self.thickness=tk.StringVar(value=str(wall_thickness));ttk.Entry(foot,textvariable=self.thickness,width=9).pack(side='left',padx=6)
        self.auto_size=tk.BooleanVar(value=False)
        self.exclude_unclassified=tk.BooleanVar(value=False)
        ttk.Checkbutton(foot,text='Propor B/L pela extensão XY (+0,40 m)',variable=self.auto_size).pack(side='left',padx=8)
        ttk.Checkbutton(foot,text='Excluir casos não classificados (ex.: CQC)',
                        variable=self.exclude_unclassified).pack(side='left',padx=6)
        ttk.Button(foot,text='Cancelar',command=self.win.destroy).pack(side='right',padx=4)
        ttk.Button(foot,text='Aplicar nós e ações',command=self.apply,style='Accent.TButton').pack(side='right',padx=6)
        ttk.Label(main,text=('Nota: cada ligação entre nós é dividida ao meio entre os dois IDs. '
                             'Numa extremidade livre, assume-se que o eixo físico termina no nó extremo; '
                             'confirme esta hipótese na planta. Não utilizar como geometria comprovada sem essa revisão.'),
                  wraplength=1160,foreground='#805d22').pack(anchor='w',pady=(5,0))
        self.draw();self.update_reactions()

    def listed(self):
        return [str(n) for p in self.paths for n in p['nodes']] + self.active

    def _visible(self):
        if self.floor.get()=='Todas as cotas':return self.valid_nodes
        z=float(self.floor.get())
        return {n:p for n,p in self.valid_nodes.items() if abs(p[2]-z)<0.011}

    def draw(self):
        c=self.canvas;c.delete('all');w=max(100,c.winfo_width());h=max(100,c.winfo_height())
        pts=self._visible()
        if not pts:
            c.create_text(w/2,h/2,text='Sem nós elegíveis para esta cota',fill='#64748b');return
        xs=[p[0] for p in pts.values()];ys=[p[1] for p in pts.values()]
        self.minxy=(min(xs),min(ys))
        dx=max(max(xs)-min(xs),0.5);dy=max(max(ys)-min(ys),0.5)
        scaling=min((w-65)/dx,(h-65)/dy)*self.scale
        cx=(max(xs)+min(xs))/2;cy=(max(ys)+min(ys))/2
        def point(x,y):return (w/2+(x-cx)*scaling+self.pan[0],h/2-(y-cy)*scaling+self.pan[1])
        self.positions={n:point(p[0],p[1]) for n,p in pts.items()}
        selected=set(self.listed())
        # Visualização correta dos troços reais, incluindo os oblíquos e as
        # sucessivas mudanças de direção. O eixo e a secção são desenhados
        # ANTES dos nós, para não ocultar a seleção e as etiquetas.
        try:
            thickness=float(self.thickness.get().replace(',', '.'))
        except (ValueError, AttributeError):
            thickness=0.20
        segments=[]
        for path in self.paths + ([{'nodes':self.active,'closed':False}] if self.active else []):
            nodes=path['nodes']
            ordered=list(zip(nodes,nodes[1:]+nodes[:1] if path['closed'] else nodes[1:]))
            for a,b in ordered:
                if a in pts and b in pts and thickness>0:
                    ax,ay,_=pts[a];bx,by,_=pts[b]
                    segments.append(WallSegment(ax,ay,bx,by,thickness,a))
        if segments:
            draw_wall_network(c, segments, point, fill='#8abac5', outline='#175c70')
        for n,(x,y) in self.positions.items():
            color='#c06a16' if n in selected else '#8ca0b0'
            r=5 if n in selected else 3
            c.create_oval(x-r,y-r,x+r,y+r,fill=color,outline='white',width=1)
            if n in selected or len(self.positions)<55:
                c.create_text(x+7,y-7,anchor='w',text=n,fill='#12374e',font=('Segoe UI',8))
        self.paths_list.delete(0,'end')
        for i,p in enumerate(self.paths,1):
            self.paths_list.insert('end',f'{i}. {"Fechada" if p["closed"] else "Aberta"} · {len(p["nodes"])} nós: '+','.join(p['nodes'][:7]))
        nactive=f' · A desenhar: {", ".join(self.active)}' if self.active else ''
        self.summary.set(f'{len(self.paths)} traçados concluídos · {len(selected)} nós selecionados{nactive}')

    def clicked(self,e):
        if not self.positions:return
        n,d=min(((node,math.hypot(e.x-x,e.y-y)) for node,(x,y) in self.positions.items()),key=lambda x:x[1])
        if d<=15:self.add_node(n)

    def add_node(self,n):
        n=str(n).strip()
        if n not in self.valid_nodes:
            messagebox.showwarning('Selecionar nós',f'ID {n} não tem simultaneamente coordenadas e ações lineares completas.',parent=self.win);return
        if n in self.listed():
            messagebox.showwarning('Selecionar nós',f'ID {n} já foi incluído; não deve ser contado duas vezes.',parent=self.win);return
        self.active.append(n)
        self.draw();self.update_reactions()

    def finish(self,closed):
        if len(self.active)<(3 if closed else 2):
            messagebox.showwarning('Traçado', 'Selecione pelo menos '+('três' if closed else 'dois')+' nós.',parent=self.win);return
        self.paths.append({'nodes':self.active[:],'closed':closed})
        self.active=[];self.draw();self.update_reactions()

    def undo(self):
        if self.active:self.active.pop();self.draw();self.update_reactions()

    def remove_last(self):
        if self.paths:self.paths.pop();self.draw();self.update_reactions()

    def zoom(self,e,fac=None):
        fac = fac if fac is not None else (1.12 if e.delta>0 else 1/1.12)
        self.scale=max(.3,min(60,self.scale*fac));self.draw()

    def pan_start(self,e):self._drag=(e.x,e.y,self.pan)
    def pan_move(self,e):
        x,y,p=self._drag;self.pan=(p[0]+e.x-x,p[1]+e.y-y);self.draw()

    def update_reactions(self):
        for item in self.tree.get_children():self.tree.delete(item)
        try:types=case_classes(*self.classifications(),self.catalog.all_cases)
        except ValueError:
            types={}
        groups={'ELU':'ELU','ELS característica':'ELS_C','ELS frequente':'ELS_F',
                'ELS quase permanente':'ELS_QP','Não classificadas':'?' }
        target=groups.get(self.kind_filter.get())
        by=self.catalog.eligible
        count=0
        for n in self.listed():
            for row in sorted(by[n],key=lambda r:_sort_id(r.case)):
                kind=types.get(row.case,'?')
                if target and target!=kind:continue
                self.tree.insert('','end',values=(n,row.case,kind,f'{row.FZ:.2f}',f'{row.MX:.2f}',f'{row.MY:.2f}'))
                count+=1
        # Mostrar até 1000 registos só para desempenho; os dados não são truncados no cálculo.

    def apply_single(self):
        """Caso corrente simplificado: um ID por metro, distribuído em toda L.

        A geometria não é inferida; o utilizador assume explicitamente que
        o ID representa a parede inteira, centrada em X=0 e de comprimento L.
        """
        if self.kind!='strip' or self.on_single is None:return
        if len(self.active)!=1 or self.paths:
            messagebox.showwarning('Sapata corrida',
                'Para uma parede uniforme, selecione apenas um ID, sem polilinhas concluídas.',parent=self.win)
            return
        try:
            node=self.active[0]
            types=case_classes(*self.classifications(),self.catalog.all_cases)
            not_classified=self.catalog.all_cases.difference(types)
            if not_classified and not self.exclude_unclassified.get():
                raise LinearWorkflowError('Existem combinações não classificadas; identifique-as na aba Ações ou confirme a sua exclusão.')
            if not any(t=='ELU' for t in types.values()):
                raise LinearWorkflowError('Indique as combinações ELU na aba Ações.')
            if self.length_m<=0 or self.width_m<=0:
                raise LinearWorkflowError('Defina dimensões B/L positivas para a sapata corrida.')
            thickness=float(self.thickness.get().replace(',','.'))
            if not math.isfinite(thickness) or thickness<=0 or thickness>self.width_m:
                raise LinearWorkflowError('A espessura da parede deve caber em B.')
            rows=[convert_line_case(row,types[row.case],self.compression_positive,self.invert_transverse)
                  for row in self.catalog.eligible[node] if row.case in types]
            if not messagebox.askyesno('Confirmar caso uniforme',
                f'ID {node} · L={self.length_m:.3f} m · B={self.width_m:.3f} m.\n'
                'Pretende aplicar a reação por metro deste ID UNIFORMEMENTE a toda L, '
                'com o eixo da parede em X=0? A geometria real deve corresponder a esta hipótese.\n'
                f'{len(rows)} combinações utilizadas; {len(not_classified)} excluídas.',parent=self.win):return
            self.on_single(node,rows,types)
            self.win.destroy()
        except (ValueError,KeyError) as exc:
            messagebox.showerror('Importação não aplicada',str(exc),parent=self.win)

    def apply(self):
        if self.active:
            messagebox.showwarning('Traçado por concluir','Conclua a polilinha em edição antes de aplicar.',parent=self.win);return
        if not self.paths:
            messagebox.showwarning('Sem seleção','Selecione e ligue pelo menos dois nós.',parent=self.win);return
        try:
            wall_thickness=float(self.thickness.get().replace(',','.'))
            walls,origin,lengths,actions,types=build_mapped_actions(
                self.catalog,self.paths,self.coords,*self.classifications(),thickness=wall_thickness,
                compression_positive=self.compression_positive,invert_transverse=self.invert_transverse,
                exclude_unclassified=self.exclude_unclassified.get())
            if self.kind=='core' and len(lengths)<3:
                raise LinearWorkflowError('Núcleo: selecione pelo menos três nós; confirme um contorno ou vários troços físicos.')
            if self.auto_size.get():
                xmin,ymin,xmax,ymax=wall_network_bounds(walls)
                # Origem local fixa pelo centro dos nós (não necessariamente
                # pelo centro físico da faixa). B/L devem envolver os limites
                # físicos reais à direita e à esquerda desta origem.
                B=2*max(abs(xmin),abs(xmax))+.40
                L=2*max(abs(ymin),abs(ymax))+.40
            else:
                B,L=self.width_m,self.length_m
            xmin,ymin,xmax,ymax=wall_network_bounds(walls)
            if xmin<-B/2-1e-8 or xmax>B/2+1e-8 or ymin<-L/2-1e-8 or ymax>L/2+1e-8:
                raise LinearWorkflowError('Há paredes (incluindo a espessura oblíqua) fora de B/L. Ative «Propor B/L» ou ajuste as dimensões.')
            lines=['Resumo do traçado (revisão obrigatória):',f'{len(lengths)} nós · {len(walls)} parcelas tributárias',
                   f'B/L: {B:.2f} × {L:.2f} m · espessura {wall_thickness:.2f} m',
                   'Origem local XY: '+f'({origin[0]:.3f}, {origin[1]:.3f})',
                   'Cada aresta foi dividida pelo seu ponto médio; as curvas são aproximadas pelos segmentos desenhados.',
                   'Confirmar que a discretização descreve adequadamente a parede curva real.',
                   'Os apoios/pilares nodais concentrados NÃO foram adicionados automaticamente.',
                   'Confirma que os nós, a geometria física e os comprimentos tributários estão corretos?']
            if not messagebox.askyesno('Confirmar geometria e ações','\n'.join(lines),parent=self.win):return
            self.on_apply(walls,actions,self.paths,origin,(B,L),lengths,types)
            self.win.destroy()
        except (ValueError,KeyError) as exc:
            messagebox.showerror('Importação não aplicada',str(exc),parent=self.win)
