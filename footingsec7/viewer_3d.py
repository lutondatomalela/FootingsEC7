"""Visualizador local de resultados MEF reais; nunca simula campos inexistentes.

Usa a geometria exata usada na montagem do MEF. Quando não há resposta
OpenSeesPy executada, só permite desenhar a geometria não deformada.
"""
from __future__ import annotations
from math import isfinite
import tempfile
from pathlib import Path
from .data import tk, ttk, filedialog, messagebox


class OpenSeesViewer(ttk.Frame):
    BASE_MODES = ('Malha 3D', 'Volumes nominais (esquema)', 'Pressão de contacto (kPa)', 'Assentamento (mm)',
                  'Viga — My (kNm)', 'Viga — Vz (kN)', 'Viga — T (kNm)')
    OPSVIS_MODES = ('OpsVis — Modelo', 'OpsVis — Deformada', 'OpsVis — N',
                    'OpsVis — Vy', 'OpsVis — Vz', 'OpsVis — T',
                    'OpsVis — My', 'OpsVis — Mz')
    MODES = BASE_MODES + OPSVIS_MODES

    def __init__(self, master):
        super().__init__(master, padding=10)
        self.result=None
        self.geometry=None
        self.geometry_mesh=None
        self.figure=None
        self.canvas=None
        self.toolbar=None
        self.on_opsvis_request=None
        self.opsvis_capture=None
        self._opsvis_directory=tempfile.TemporaryDirectory(prefix="footingsec7_opsvis_")
        head=ttk.Frame(self); head.pack(fill='x',pady=(1,9))
        ttk.Label(head,text='OpenSeesPy · INSPEÇÃO DO MODELO',style='Title.TLabel').pack(anchor='w')
        ttk.Label(head,text='A geometria pode ser visualizada sem solver; campos e esforços exigem execução real.',
                  style='Sub.TLabel').pack(anchor='w',pady=(2,0))
        controls=ttk.Frame(self);controls.pack(fill='x',pady=5)
        ttk.Label(controls,text='Combinação:').pack(side='left',padx=(0,5))
        self.case_var=tk.StringVar(value='—')
        self.case_box=ttk.Combobox(controls,textvariable=self.case_var,width=23,state='readonly',values=['—'])
        self.case_box.pack(side='left',padx=(0,12))
        self.case_box.bind('<<ComboboxSelected>>',lambda _event:self.refresh())
        ttk.Label(controls,text='Pós-processamento:').pack(side='left',padx=(0,5))
        self.engine_var=tk.StringVar(value='FootingsEC7')
        self.engine_box=ttk.Combobox(controls,textvariable=self.engine_var,
                                    values=['FootingsEC7','OpsVis'],width=14,state='readonly')
        self.engine_box.pack(side='left',padx=(0,12))
        self.engine_box.bind('<<ComboboxSelected>>',self._switch_engine)
        ttk.Label(controls,text='Vista:').pack(side='left',padx=(0,5))
        self.mode_var=tk.StringVar(value=self.MODES[0])
        self.mode_box=ttk.Combobox(controls,textvariable=self.mode_var,values=self.BASE_MODES,
                                   state='readonly',width=29)
        self.mode_box.pack(side='left',padx=(0,10))
        self.mode_box.bind('<<ComboboxSelected>>',lambda _event:self.refresh())
        ttk.Button(controls,text='Atualizar',command=self.refresh).pack(side='left')
        ttk.Button(controls,text='Processar no OpsVis',command=self.request_opsvis).pack(side='left',padx=(9,0))
        exports=ttk.Frame(self);exports.pack(fill='x',pady=(0,6))
        ttk.Button(exports,text='Exportar cargas STM 3D',command=self.export_stm_patches).pack(side='left')
        ttk.Button(exports,text='Avaliar STM 3D (EC2)',command=self.audit_stm_resistance).pack(side='left',padx=(8,0))
        ttk.Button(exports,text='Exportar sólidos VTK',command=self.export_joint_solids).pack(side='left',padx=(8,0))
        ttk.Label(exports,text='Prismas nominais ≠ elementos sólidos FE / STM resistente.',
                  style='Sub.TLabel').pack(side='left',padx=(14,0))
        self.status_var=tk.StringVar(value='Sem conjunto calculado. Calcule uma viga de equilíbrio na Planta.')
        ttk.Label(self,textvariable=self.status_var,wraplength=1150).pack(anchor='w',pady=(0,6))
        self.paned=ttk.Panedwindow(self,orient='horizontal');self.paned.pack(fill='both',expand=True)
        self.plot_frame=ttk.Frame(self.paned); self.paned.add(self.plot_frame,weight=3)
        details=ttk.Frame(self.paned);self.paned.add(details,weight=2)
        ttk.Label(details,text='Esforços locais da viga — extremos dos elementos',
                  font=('Segoe UI',10,'bold')).pack(anchor='w',pady=(0,5))
        columns=('element','end','N','Vy','Vz','T','My','Mz')
        holder=ttk.Frame(details);holder.pack(fill='both',expand=True)
        self.force_tree=ttk.Treeview(holder,columns=columns,show='headings',height=13)
        for k,w in zip(columns,(78,53,85,85,85,85,85,85)):
            self.force_tree.heading(k,text=k);self.force_tree.column(k,width=w,anchor='center',stretch=True)
        hbar=ttk.Scrollbar(holder,orient='horizontal',command=self.force_tree.xview)
        vbar=ttk.Scrollbar(holder,orient='vertical',command=self.force_tree.yview)
        self.force_tree.configure(xscrollcommand=hbar.set,yscrollcommand=vbar.set)
        self.force_tree.grid(row=0,column=0,sticky='nsew')
        vbar.grid(row=0,column=1,sticky='ns');hbar.grid(row=1,column=0,sticky='ew')
        holder.grid_columnconfigure(0,weight=1);holder.grid_rowconfigure(0,weight=1)
        ttk.Label(details,text='N, Vy, Vz em kN · T, My, Mz em kNm. '
                  'Valores nos extremos i/j; sinais locais OpenSeesPy.',
                  style='Sub.TLabel',wraplength=320).pack(anchor='w',pady=8)
        ttk.Label(details,text='Transferência nodal para as sapatas — eixos globais',
                  font=('Segoe UI',10,'bold')).pack(anchor='w',pady=(6,3))
        cols=('pad','Fx','Fy','Fz','Mx','My','Mz')
        self.joint_tree=ttk.Treeview(details,columns=cols,show='headings',height=3)
        for k,w in zip(cols,(85,65,65,65,65,65,65)):
            self.joint_tree.heading(k,text=k)
            self.joint_tree.column(k,width=w,anchor='center',stretch=True)
        self.joint_tree.pack(fill='x')
        ttk.Label(details,text='Ação na placa = pilar − resistência nodal da viga. '
                  'kN e kNm; DIAGNÓSTICO, sem dimensionamento das ligações EC2.',
                  style='Sub.TLabel',wraplength=340).pack(anchor='w',pady=(2,5))
        ttk.Label(details,text='Contacto GEO — limites necessários H–Mz',
                  font=('Segoe UI',10,'bold')).pack(anchor='w',pady=(6,3))
        torsion_cols=('scope','H','Mz','eta_h','eta_mz','lambda_min','lambda_max')
        self.torsion_tree=ttk.Treeview(details,columns=torsion_cols,
                                      show='headings',height=3)
        for col,width in zip(torsion_cols,(88,56,58,62,62,75,75)):
            self.torsion_tree.heading(col,text=col)
            self.torsion_tree.column(col,width=width,anchor='center',stretch=True)
        self.torsion_tree.pack(fill='x')
        ttk.Label(details,text='H (kN), Mz (kNm); ηH e ηMz são limites inferiores '
                  'separados; λmín/λmáx delimitam a interação idealizada. Sem aprovação EC7.',
                  style='Sub.TLabel',wraplength=350).pack(anchor='w',pady=(2,5))
        self._placeholder=ttk.Label(self.plot_frame,text='Sem visualização disponível.',
                                    style='Sub.TLabel')
        self._placeholder.pack(expand=True)

    def _switch_engine(self, _event=None):
        opsvis=self.engine_var.get()=='OpsVis'
        values=self.OPSVIS_MODES if opsvis else self.BASE_MODES
        self.mode_box.configure(values=values)
        if self.mode_var.get() not in values:
            self.mode_var.set(values[0])
        self.refresh()

    def clear(self):
        self.result=None;self.geometry=None;self.geometry_mesh=None
        self.opsvis_capture=None
        self.case_var.set('—');self.case_box.configure(values=['—'])
        for item in self.force_tree.get_children():self.force_tree.delete(item)
        for item in self.joint_tree.get_children():self.joint_tree.delete(item)
        for item in self.torsion_tree.get_children():self.torsion_tree.delete(item)
        self.status_var.set('Sem conjunto calculado. Calcule uma viga de equilíbrio na Planta.')
        if self.figure is not None:
            self.figure.clear()
            self.figure.add_subplot(111).set_axis_off()
            self.canvas.draw_idle()

    def bind_result(self,result,geometry):
        self.result=result
        self.opsvis_capture=None
        self.geometry=geometry
        self.geometry_mesh=None
        try:
            from .strap import build_strap_site_mesh
            self.geometry_mesh=build_strap_site_mesh(result.model,geometry)
        except (ValueError, KeyError, ArithmeticError, ImportError) as exc:
            self.status_var.set('Erro na geometria do modelo: '+str(exc))
        available=[f'{c.case} / {c.combination}' for c in result.cases if c.opensees_3d is not None]
        self.case_box.configure(values=available or ['—'])
        self.case_var.set(next((f'{c.case} / {c.combination}' for c in result.cases
                                if c.opensees_3d is not None and c.opensees_3d.executed),
                               available[0] if available else '—'))
        self.refresh()

    def export_stm_patches(self):
        """Exporta somente ações 6D equivalentes da seleção; NUNCA gera STM automaticamente."""
        import json
        from .stm_joint_patch import prepare_strap_joint_patches
        case=self._selected_case()
        if case is None or self.geometry_mesh is None or self.result is None:
            messagebox.showwarning('STM 3D','Calcule e selecione uma combinação ELU MEF 3D.')
            return
        try:
            payload=prepare_strap_joint_patches(
                case,self.geometry_mesh,self.result.model.beam_b,self.result.model.beam_h)
        except (ValueError,ArithmeticError) as exc:
            messagebox.showwarning('STM 3D — domínio insuficiente',str(exc))
            return
        path=filedialog.asksaveasfilename(parent=self,defaultextension='.json',
                filetypes=[('JSON','*.json')],initialfile=(
                f'STM_PATCHES_{case.case}_{case.combination}.json'))
        if not path:return
        try:
            Path(path).write_text(json.dumps(payload,ensure_ascii=False,
                     indent=2,allow_nan=False)+'\n',encoding='utf-8')
        except OSError as exc:
            messagebox.showerror('STM 3D',f'Não foi possível exportar: {exc}')
            return
        status=payload.get('physical_domain',{}).get('status','VERIFICAR')
        self.status_var.set('STM 3D · '+status+'. Exportados esforços 6D, geometria e auditoria; '
                            'nenhuma topologia está dimensionada.')

    def audit_stm_resistance(self):
        """Audita modelo STM do projetista contra geometria/ações MEF reais.

        O GUI nunca gera uma topologia de escoras nem devolve segurança OK.
        """
        import json
        from tkinter import simpledialog
        from .stm_joint_patch import prepare_strap_joint_patches
        from .stm_joint_model_validation import audit_explicit_joint_topology
        from .stm_spatial import model_3d_from_dict, solve_stm_3d
        from .stm_resistance import parse_nodal_zones, screen_nodal_faces
        from .stm_ties import parse_tie_details,review_stm_ties
        from .stm_bar_geometry import parse_bar_paths,audit_stm_bar_paths
        case=self._selected_case()
        if case is None or self.geometry_mesh is None or self.result is None:
            messagebox.showwarning('STM 3D', 'Calcule e selecione uma combinação ELU com OpenSeesPy real.')
            return
        path=filedialog.askopenfilename(parent=self,title='Modelo STM 3D explícito do projetista',
                                        filetypes=[('JSON','*.json')])
        if not path:return
        pad=simpledialog.askinteger('Ligação STM', 'Índice da sapata: 0 = bordo; 1 = interior',
                                    parent=self,minvalue=0,maxvalue=1)
        if pad is None:return
        try:
            model=json.loads(Path(path).read_text(encoding='utf-8'))
            payload=prepare_strap_joint_patches(case,self.geometry_mesh,
                            self.result.model.beam_b,self.result.model.beam_h)
            j=next(x for x in payload['joints'] if x['pad_index']==pad)
            n,m,s,mat=model_3d_from_dict(model)
            domain=audit_explicit_joint_topology(self.geometry_mesh,pad,j['patch'],n,m,s)
            out={'schema':'footingsec7.gui.stm.nodal_review.v144',
                 'combination':payload['combination'],'pad_index':pad,
                 'physical_domain':domain.to_dict(),
                 'engineering_status':'VERIFICAR — NÃO É DIMENSIONAMENTO EC2/EC7',
                 'equilibrium':None,'nodal_strength':None,'tie_strength':None,'bar_geometry':None}
            if not domain.status.startswith('TOPOLOGIA BLOQUEADA'):
                eq=solve_stm_3d(n,m,s,mat)
                out['equilibrium']=eq.to_dict()
                if eq.status=='EQUILÍBRIO ESTÁTICO 3D — VERIFICAR':
                    out['nodal_strength']=screen_nodal_faces(n,m,s,mat,eq,
                      parse_nodal_zones(model.get('nodal_zones',[])),
                      coefficients=model.get('ec2_nodal_coefficients')).to_dict()
                    tie_details=parse_tie_details(model.get('tie_details',[]))
                    out['tie_strength']=review_stm_ties(m,eq,mat,tie_details).to_dict()
                    out['bar_geometry']=audit_stm_bar_paths(self.geometry_mesh,pad,n,m,
                      tie_details,parse_bar_paths(model.get('bar_paths',[]))).to_dict()
        except (ValueError,KeyError,TypeError,ArithmeticError,ImportError,OSError) as exc:
            messagebox.showerror('STM 3D — auditoria',str(exc))
            self.status_var.set('STM 3D: auditoria não executada — '+str(exc))
            return
        outfile=filedialog.asksaveasfilename(parent=self,defaultextension='.json',
             filetypes=[('JSON','*.json')],initialfile=f'STM_EC2_{pad}_{case.case}_{case.combination}.json')
        if not outfile:return
        try:Path(outfile).write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
        except OSError as exc:
            messagebox.showerror('STM 3D',str(exc));return
        verdict=(out['nodal_strength']['status'] if out['nodal_strength'] else domain.status)
        tie_verdict=(out['tie_strength']['status'] if out['tie_strength'] else 'sem triagem de tirantes')
        bar_verdict=('; traçados em falta: '+str(len(out['bar_geometry']['missing_bar_paths']))
                     if out['bar_geometry'] else '; sem controlo geométrico de varões')
        self.status_var.set('STM 3D: '+verdict+'; '+tie_verdict+bar_verdict+' — SEM APROVAÇÃO EC2/EC7. '
                            'Auditoria guardada em '+Path(outfile).name)

    def export_joint_solids(self):
        """Exporta três sólidos de referência (sem resultados de elementos de volume)."""
        if self.result is None or self.geometry_mesh is None:
            self.status_var.set('Sólidos: geometria das duas sapatas e viga indisponível.')
            return
        from .joint_solids import export_joint_prisms_vtk, audit_joint_solids
        try:
            report=audit_joint_solids(self.geometry_mesh,self.result.model.beam_b,self.result.model.beam_h)
            vtk=export_joint_prisms_vtk(self.geometry_mesh,self.result.model.beam_b,self.result.model.beam_h)
        except ValueError as exc:
            self.status_var.set('Sólidos: '+str(exc))
            return
        path=filedialog.asksaveasfilename(parent=self,defaultextension='.vtk',
             filetypes=[('VTK (volumes nominais)','*.vtk')],
             initialfile=f'SOLIDOS_NOMINAIS_{self.result.model.name}.vtk')
        if not path:return
        try:Path(path).write_text(vtk,encoding='utf-8')
        except OSError as exc:
            messagebox.showerror('Geometria 3D',f'Exportação falhou: {exc}')
            return
        self.status_var.set(report['status']+' · Exportados 3 prismas geométricos. '
                             'Não são sólidos de elementos finitos nem modelo STM verificado.')

    def _selected_case(self):
        if self.result is None:return None
        token=self.case_var.get()
        return next((c for c in self.result.cases if f'{c.case} / {c.combination}'==token),None)

    def _figure_canvas(self):
        if self.canvas is not None:return True
        try:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        except (ImportError, OSError) as exc:
            self.status_var.set('Para visualização gráfica instale matplotlib: '+str(exc))
            return False
        self._placeholder.pack_forget()
        self.figure=Figure(figsize=(8.6,5.7),dpi=96,facecolor='white')
        self.canvas=FigureCanvasTkAgg(self.figure,master=self.plot_frame)
        self.canvas.get_tk_widget().pack(fill='both',expand=True)
        self.toolbar=NavigationToolbar2Tk(self.canvas,self.plot_frame,pack_toolbar=False)
        self.toolbar.update();self.toolbar.pack(fill='x')
        return True

    def refresh(self):
        for item in self.force_tree.get_children():self.force_tree.delete(item)
        for item in self.joint_tree.get_children():self.joint_tree.delete(item)
        for item in self.torsion_tree.get_children():self.torsion_tree.delete(item)
        if self.result is None or self.geometry_mesh is None:
            self.status_var.set('Sem modelo compatível. Calcule o conjunto e confirme as coordenadas.')
            return
        case=self._selected_case()
        solution=case.opensees_3d if case is not None else None
        valid=solution is not None and solution.executed
        if valid:
            from .mesh_export import _extract_fields
            try:
                fields=_extract_fields(self.geometry_mesh,solution)
            except ValueError as exc:
                valid=False;fields=None
                self.status_var.set('Resultados MEF incompatíveis com a geometria: '+str(exc))
        else:fields=None
        if valid:
            self.status_var.set(f'{self.result.model.name} · {case.case}/{case.combination}: '
                                'OpenSeesPy EXECUTADO — VERIFICAR; resultados elásticos, sem aprovação EC2/EC7.')
            for tag,forces in solution.beam_forces_local:
                for idx,end in ((0,'i'),(6,'j')):
                    self.force_tree.insert('','end',values=(tag,end,*[f'{v:.3f}' for v in forces[idx:idx+6]]))
            a=getattr(solution,'joint_transfer_audit',None)
            if a is not None and a.joints:
                for jt in a.joints:
                    self.joint_tree.insert('','end',values=(
                        'Bordo' if jt.pad_index==0 else 'Interior',
                        *[f'{v:.3f}' for v in jt.pad_joint_force_kN+jt.pad_joint_moment_kNm]))
            geo=getattr(case,'geo_review_3d',None)
            for screen in getattr(geo,'sliding_torsion_screens',()):
                scope=('Conjunto' if screen.pad_index is None else
                       ('Bordo' if screen.pad_index==0 else 'Interior'))
                self.torsion_tree.insert('','end',values=(
                    scope,f'{screen.shear_kN:.2f}',f'{screen.torsion_kNm:.2f}',
                    f'{screen.eta_H_lower_bound:.3f}' if screen.eta_H_lower_bound is not None else '—',
                    f'{screen.eta_Mz_lower_bound:.3f}' if screen.eta_Mz_lower_bound is not None else '—',
                    f'{screen.interaction.lambda_outer:.3f}' if screen.interaction and screen.interaction.lambda_outer is not None else '—',
                    f'{screen.interaction.lambda_inner:.3f}' if screen.interaction and screen.interaction.lambda_inner is not None else '—'))
        else:
            self.status_var.set(f'{self.result.model.name}: '
                                'APENAS GEOMETRIA — não existem campos de resultados MEF 3D '
                                'executados e compatíveis para esta combinação.')
        mode=self.mode_var.get()
        if mode.startswith('OpsVis'):
            self._display_opsvis(mode, case)
            return
        if mode not in (self.MODES[0], 'Volumes nominais (esquema)') and not valid:
            self.status_var.set(self.status_var.get()+' Apenas a malha pode ser visualizada.')
            self.mode_var.set(self.MODES[0])
            mode=self.MODES[0]
        if not self._figure_canvas():return
        self.figure.clear()
        if mode=='Volumes nominais (esquema)':
            self._plot_solids()
        elif mode.startswith('Viga'):
            if valid:self._plot_forces(solution,mode)
            else:
                ax=self.figure.add_subplot(111)
                ax.text(.5,.5,'SEM RESULTADOS OPENSEESPY',transform=ax.transAxes,
                        ha='center',va='center',fontsize=13,color='#64748b')
                ax.set_axis_off()
        else:self._plot_mesh(fields if valid else None,mode)
        self.figure.tight_layout(pad=2)
        self.canvas.draw_idle()

    def request_opsvis(self):
        """Reexecuta exclusivamente o caso escolhido; sem utilizar domínio obsoleto."""
        case=self._selected_case()
        if case is None or case.opensees_3d is None or not case.opensees_3d.executed:
            self.status_var.set('OpsVis: selecione uma combinação com MEF 3D executado.')
            return
        if not callable(self.on_opsvis_request):
            self.status_var.set('OpsVis: integração com o projeto indisponível.')
            return
        try:
            import importlib.util
            if importlib.util.find_spec('opsvis') is None:
                self.status_var.set('OpsVis não instalado. Execute: '
                                    'py -3.12 -m pip install -r requirements-viewer-optional.txt')
                return
            result=self.on_opsvis_request(case,self._opsvis_directory.name)
            self.opsvis_capture=result
            if result.paths:
                self.engine_var.set('OpsVis')
                self.mode_box.configure(values=self.OPSVIS_MODES)
                self.mode_var.set('OpsVis — Modelo' if 'Modelo' in result.paths
                                  else 'OpsVis — '+next(iter(result.paths)))
            self.refresh()
            report=f'{len(result.paths)} visualizações OpsVis; {len(result.errors)} avisos.'
            if result.errors:
                report+=' '+ '; '.join(f'{key}: {str(msg)[:110]}' for key,msg in result.errors.items())
            self.status_var.set(f'{case.case}/{case.combination} · '+report+
                                ' Reanálise MEF apenas para pós-processamento; VERIFICAR EC2/EC7.')
        except (ValueError, ArithmeticError, RuntimeError, OSError, ImportError) as exc:
            self.status_var.set(f'OpsVis: não foi possível gerar visualizações: {exc}')

    def _display_opsvis(self, mode, case):
        title=mode.removeprefix('OpsVis — ')
        capture=self.opsvis_capture
        if case is None or capture is None or (str(case.case),case.combination)!=(capture.case,capture.combination):
            self.status_var.set('OpsVis: prima «Processar no OpsVis» para esta combinação. '
                                'Nunca se apresentam gráficos de outro caso.')
            return
        path=capture.paths.get(title)
        if path is None or not Path(path).is_file():
            self.status_var.set('OpsVis: gráfico não disponível para este elemento/modelo: '+
                                capture.errors.get(title,'Processamento ainda não solicitado.'))
            return
        if not self._figure_canvas():return
        from matplotlib.image import imread
        self.figure.clear()
        ax=self.figure.add_subplot(111)
        ax.imshow(imread(str(path)))
        ax.set_axis_off()
        self.figure.tight_layout(pad=0.6)
        self.canvas.draw_idle()
        self.status_var.set(f'{capture.case}/{capture.combination} · {title} via OpsVis; '
                            'pós-processamento experimental, sem validação GEO/EC2.')

    def _plot_mesh(self,fields,mode):
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        mesh=self.geometry_mesh;g=self.geometry
        ox,oy=g['origin_x'],g['origin_y']
        ax=self.figure.add_subplot(111,projection='3d')
        bytag={n.tag:n for n in mesh.nodes}
        draw_deflection=fields is not None and mode=='Assentamento (mm)'
        # Amplificação deliberadamente visível, sem alterar as unidades dos valores.
        amplifier=10. if draw_deflection else 0.
        zs={n.tag:-(fields[i][1]/1000.)*amplifier if draw_deflection else 0.
            for i,n in enumerate(mesh.nodes)}
        for pad in (0,1):
            polygons=[[(bytag[k].x+ox,bytag[k].y+oy,zs[k]) for k in quad[1:]]
                      for quad in mesh.quads if quad[0]==pad]
            ax.add_collection3d(Poly3DCollection(polygons,facecolor=('#aec3d4' if pad==0 else '#d1dfeb'),
                                                 edgecolor='#516e82',linewidth=.5,alpha=.35))
        a,b=mesh.beam_line_xy or tuple((bytag[tag].x,bytag[tag].y) for tag in mesh.centers)
        ax.plot([a[0]+ox,b[0]+ox],[a[1]+oy,b[1]+oy],[0.,0.],color='#a36538',linewidth=4)
        ax.scatter([a[0]+ox,b[0]+ox],[a[1]+oy,b[1]+oy],[0.,0.],s=40,color='#1e587a')
        if fields is not None and mode!='Malha 3D':
            values=[f[0] if mode=='Pressão de contacto (kPa)' else f[1] for f in fields]
            z=[zs[n.tag] for n in mesh.nodes]
            scat=ax.scatter([n.x+ox for n in mesh.nodes],[n.y+oy for n in mesh.nodes],z,
                            c=values,cmap='viridis',s=14,depthshade=False)
            self.figure.colorbar(scat,ax=ax,shrink=.59,pad=.12,label=mode)
        xs=[n.x+ox for n in mesh.nodes];ys=[n.y+oy for n in mesh.nodes]
        ax.set_xlim(min(xs)-.25,max(xs)+.25);ax.set_ylim(min(ys)-.25,max(ys)+.25)
        zz=list(zs.values())+[0.]
        ax.set_zlim(min(zz)-.2,max(zz)+.2)
        ax.set_xlabel('X global [m]');ax.set_ylabel('Y global [m]');ax.set_zlabel('Z [m]')
        ax.view_init(elev=28,azim=-58)
        ax.set_title('Geometria real XY · '+mode+( ' · deformada ×10' if draw_deflection else ''),fontsize=10)

    def _plot_solids(self):
        """Desenha prismas ideais das sapatas/viga; não desenha tensões volumétricas."""
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        from .joint_solids import beam_footprint,audit_joint_solids
        from .opensees_3d import _footprint_xy
        mesh=self.geometry_mesh
        model=self.result.model
        report=audit_joint_solids(mesh,model.beam_b,model.beam_h)
        ax=self.figure.add_subplot(111,projection='3d')
        offset=(self.geometry['origin_x'],self.geometry['origin_y'])
        items=[(_footprint_xy(p,mesh.azimuth_deg),p.h,'#9dbacb') for p in mesh.pads]
        items.append((beam_footprint(mesh,model.beam_b),model.beam_h,'#c29a70'))
        coords=[]
        for footprint,depth,color in items:
            bot=[(x+offset[0],y+offset[1],-depth/2) for x,y in footprint]
            top=[(x+offset[0],y+offset[1], depth/2) for x,y in footprint]
            polygons=[bot,top]+[[bot[i],bot[(i+1)%4],top[(i+1)%4],top[i]] for i in range(4)]
            ax.add_collection3d(Poly3DCollection(polygons,facecolors=color,
                 edgecolors='#475569',linewidths=.7,alpha=.28 if color!='#c29a70' else .7))
            coords+=bot+top
        xx=[p[0] for p in coords];yy=[p[1] for p in coords];zz=[p[2] for p in coords]
        ax.set_xlim(min(xx)-.25,max(xx)+.25)
        ax.set_ylim(min(yy)-.25,max(yy)+.25)
        ax.set_zlim(min(zz)-.18,max(zz)+.18)
        ax.set_xlabel('X [m]');ax.set_ylabel('Y [m]');ax.set_zlabel('Z [m]')
        ax.view_init(elev=25,azim=-57)
        ax.set_title('Prismas nominais de betão · '+report['status']+'\n'
                     'Representação geométrica; NÃO é MEF sólido/STM EC2',fontsize=9)

    def _plot_forces(self,solution,mode):
        col={'Viga — My (kNm)':(4,'My [kNm]'),
             'Viga — Vz (kN)':(2,'Vz [kN]'),
             'Viga — T (kNm)':(3,'T [kNm]')}
        k,label=col[mode]
        ax=self.figure.add_subplot(111)
        vals=[];xt=[];names=[]
        for tag,forces in solution.beam_forces_local:
            for offset,end in ((0,'i'),(6,'j')):
                vals.append(forces[k+offset]);xt.append(len(xt));names.append(f'{tag}:{end}')
        ax.axhline(0.,color='#6b7b87',linewidth=1)
        ax.scatter(xt,vals,color='#295b7b',s=50)
        for x,v in zip(xt,vals):ax.annotate(f'{v:.2f}',(x,v),xytext=(0,7),textcoords='offset points',ha='center',fontsize=8)
        ax.set_xticks(xt,names,rotation=30)
        ax.set_ylabel(label);ax.set_xlabel('Elemento : extremo (i/j)')
        ax.grid(True,alpha=.2)
        ax.set_title('Esforços locais OpenSeesPy — extremos, sem interpolação',fontsize=10)
