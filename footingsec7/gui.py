"""FootingsEC7: módulo gui."""
from __future__ import annotations
import argparse
import csv
import html
import io
import json
import copy
import math
import os
import re
import sys
import tempfile
import zipfile
import traceback
import webbrowser
import threading
import queue
import time
from functools import lru_cache
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple
from types import SimpleNamespace
import numpy as np
from .data import tk, ttk, filedialog, messagebox, simpledialog

from . import calc as engine
from .data import APP_NAME, ActionSet, CUSTOM_CONCRETE, CUSTOM_STEEL, CalculationError, CalculationResult, EC2_CONCRETE_CLASSES, FOUNDATION_TYPES, GUI_ANALYSIS_MODES, GUI_COLUMN_SHAPES, GUI_EC7_MODES, GUI_FZ_SIGNS, GUI_POSITION_X, GUI_POSITION_Y, GUI_SIGMA_TYPES, GUI_SOIL_INPUT_MODES, GUI_LIMIT_STATES, GUI_QRD_SCOPES, Geometry, LNEC_STEEL_CLASSES, LONGITUDINAL_BAR_DIAMETERS_MM, Materials, ProjectData, ReactionRow, ReactionTableConfig, Soil, SoilLayer, VERSION, _gui_label, validate_foundation_registry
from .batch import BatchCalculationResult, _batch_node_summary, auto_size_project, available_reaction_nodes, batch_matches_project, calculate_node_batch, export_batch_full_zip, export_batch_xlsx, parse_node_selection, preflight_node_batch, results_match_project
from .extended import ExtendedInputError, ExtendedResult, _finite, _typology_name, extended, format_support
from .contact_friction_3d import FrictionContact3D
from .strap import StrapModel, StrapResult, _strap_pad_corners, _strap_reactions_geometry, _strap_xy, strap_footprint_polygon, calculate_strap, strap_result_to_html
from .reports import _governing_transverse_reinforcement, export_pdf, export_xlsx, fmt, result_to_html, summarized_technical_warnings
from .calc import calculate_project, validate_project
from .foundation import column_edge_distances, column_offset_at_edge, position_constraint_label
from .inputs import node_coordinates_from_file, parse_case_spec, reaction_rows_from_file, reaction_rows_from_text, reaction_to_action, selected_reaction_rows, supports_from_global_nodes
from .linear_reactions import load_linear_reactions
from .linear_import_wizard import LinearImportWizard, ImportResult
from .linear_actions_workflow import catalog_to_dict, catalog_from_dict, case_classes
from .linear_plan_picker import LinearPlanPicker
from .wall_geometry import draw_wall_network, wall_network_bounds
from .core_plate_fem import solve_core_plate, CorePlateError
from .core_plate_ec2_review import review_core_plate_ec2
from .core_plate_sections import review_core_plate_sections, screen_core_one_way_shear
from .core_plate_physical_ec2 import review_core_physical_ec2
from .linear_info_catalog import load_foundation_info, find_adjacent_foundation_info
from .workspace import read_project_workspace, write_project_revision
from .geometry import strip_axis_from_nodes, strip_to_global
from .site_plan_geometry import plan_origin, plan_point, mapped_path_nodes, preview_source_points, distance_to_wall_axis, physical_wall_eccentricity
from .registry import rename_registered_foundation, reconcile_isolated, strap_from_existing_pads, invalidate_related, associated_straps
from .network_dependencies import (associated_assemblies, invalidate_dependent_assemblies,
    sign_network_sources, network_source_issues, rename_network_member_references,
    network_components, compose_networks, member_names)
from .project_export import list_exportable, export_calculated_project_zip, record_calculation, foundation_input_fingerprint
from .connected_workflow import (archive_equivalent_models, connected_sources, derive_component,
    install_component, current_component, is_model, role)
from . import network_export
from .results_unified import summarize, exceptional_settlements
from .report_professional import professionally_format_strap_report
from .viewer_3d import OpenSeesViewer
from .foundation_network import network_report, NetworkError
from .network_catalog import proposed_pad_geometry, solve_registered_network

class ScrollableFrame(ttk.Frame):
    def __init__(self, parent: Any, fit_width: bool = False) -> None:
        super().__init__(parent)
        self.fit_width=fit_width
        self.canvas = tk.Canvas(self, highlightthickness=0)
        scrollbar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas)
        self.inner.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.window = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.configure(yscrollcommand=scrollbar.set)
        self.canvas.bind("<Configure>", self._resize_contents)
        barx=ttk.Scrollbar(self,orient="horizontal",command=self.canvas.xview)
        self.canvas.configure(xscrollcommand=barx.set)
        # Em ecrãs pequenos o conteúdo continua totalmente acessível na horizontal.
        scrollbar.pack(side="right",fill="y")
        barx.pack(side="bottom",fill="x")
        self.canvas.pack(side="left", fill="both", expand=True)

    def _resize_contents(self,event:Any)->None:
        desired=event.width if self.fit_width else max(event.width,self.inner.winfo_reqwidth())
        self.canvas.itemconfigure(self.window,width=desired)
        self.canvas.configure(scrollregion=self.canvas.bbox("all"))


class FootingsEC7GUI:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self._auto_queue: "queue.Queue[Tuple[str, Any]]" = queue.Queue()
        self._batch_queue: "queue.Queue[Tuple[str, Any]]" = queue.Queue()
        self._batch_cancel_event: Optional[threading.Event] = None
        self._batch_worker: Optional[threading.Thread] = None
        self.batch_result: Optional[BatchCalculationResult] = None
        self.extended_result: Optional[extended.ExtendedResult] = None
        self.ext_core_line_cases = {}
        self.linear_actions_catalog = None
        self.linear_selected_paths = []
        self.ext_allow_split_segments = False
        self.ext_line_source_id = ""
        self.strap_result: Optional[StrapResult] = None
        self.network_result = None
        self._network_calculation_snapshot = None
        self._network_calculation_busy = False
        self._network_calculation_queue = queue.Queue()
        self.network_mesh_audit = None
        self._network_mesh_busy = False
        self._network_mesh_queue = queue.Queue()
        self._extended_queue: "queue.Queue[Tuple[str, Any]]" = queue.Queue()
        self._extended_busy = False
        self._extended_inputs_snapshot = None
        self.node_geometry_overrides: Dict[str,Dict[str,Any]] = {}
        self.batch_node_spec: str = ""
        self._export_queue: "queue.Queue[Tuple[str, Any]]" = queue.Queue()
        self._project_export_queue: "queue.Queue[Tuple[str, Any]]" = queue.Queue()
        self._project_export_worker: Optional[threading.Thread] = None
        self._project_export_cancel: Optional[threading.Event] = None
        self._export_worker: Optional[threading.Thread] = None
        self._auto_cancel_event: Optional[threading.Event] = None
        self._auto_worker: Optional[threading.Thread] = None
        self.root.title(f"{APP_NAME} {VERSION}")
        self.root.geometry("1360x830")
        self.root.minsize(760, 520)
        try:
            maxw, maxh = self.root.winfo_screenwidth()-50, self.root.winfo_screenheight()-85
            self.root.geometry(f"{min(1360,max(760,maxw))}x{min(830,max(520,maxh))}")
        except tk.TclError:
            pass
        self.root.configure(background="#edf2f7")
        self._icon_image = None
        self._set_application_icon()
        self._workspace_meta: Dict[str, Any] = {"revision": 0, "history": []}
        self.project_path: Optional[str] = None
        self.result: Optional[CalculationResult] = None
        self.vars: Dict[str, tk.Variable] = {}
        self.layer_rows: List[Tuple[tk.StringVar, tk.StringVar, tk.StringVar]] = []
        self.reaction_rows: List[ReactionRow] = []
        self.reaction_source_name: str = ""
        self.node_coordinates: Dict[str, Dict[str, Any]] = {}
        self.node_coordinates_source: str = ""
        self.foundation_registry: List[Dict[str,Any]] = []
        self.node_foundation_names: Dict[str,str] = {}
        self._plan_selected_nodes: List[str] = []
        self._plan_points_screen: Dict[str,Tuple[float,float]] = {}
        self._plan_hover_id: Optional[str] = None
        self._plan_zoom = 1.0
        self._plan_pan = (0.0,0.0)
        self._configure_style()
        self._build()
        self.load_project_to_gui(ProjectData(layers=[],action_reference_policy="footing_top",independent_mef_settings={"enabled":True}))

        self._mark_project_clean()
        self.root.protocol("WM_DELETE_WINDOW", self._close_editor)

    def _mark_project_clean(self, project=None):
        try:
            self._saved_inputs = asdict(project if project is not None else self.project_from_gui())
        except Exception:
            # Incomplete imported inputs must still be protected on exit.
            self._saved_inputs = None

    def _allow_project_change(self, action):
        try:
            if self._saved_inputs == asdict(self.project_from_gui()):
                return True
        except Exception:
            # Invalid edits must be recoverable even when saving is impossible.
            pass
        answer = messagebox.askyesnocancel(
            APP_NAME, f"Guardar as alterações antes de {action}?",
            detail="Sim guarda o projeto. Não descarta as alterações. Cancelar mantém a edição.",
            default=messagebox.CANCEL, parent=self.root)
        if answer is None:
            return False
        return not answer or bool(self.save_project())

    def _close_editor(self):
        if self._allow_project_change("fechar"):
            self.root.destroy()

    def _set_application_icon(self) -> None:
        """Usa o ícone do pacote, mantendo arranque se os recursos não estiverem."""
        asset_dir = Path(__file__).resolve().parent
        if sys.platform == "win32":
            ico = asset_dir / "FootingsEC7.ico"
            if ico.is_file():
                try:
                    self.root.iconbitmap(str(ico))
                except tk.TclError:
                    pass
        png = asset_dir / "FootingsEC7_icon.png"
        if png.is_file():
            try:
                self._icon_image = tk.PhotoImage(file=str(png))
                self.root.iconphoto(True, self._icon_image)
            except tk.TclError:
                pass

    def _configure_style(self) -> None:
        style = ttk.Style(self.root)
        try:
            style.theme_use("clam")
        except tk.TclError:
            pass
        bg = "#edf2f7"
        paper = "#ffffff"
        ink = "#142c42"
        primary = "#135b8e"
        style.configure(".", font=("Segoe UI", 10), background=bg, foreground=ink)
        style.configure("TFrame", background=bg)
        style.configure("TLabel", background=bg, foreground=ink)
        style.configure("TEntry", fieldbackground=paper, bordercolor="#c5d3df", padding=(6, 5))
        style.configure("TCombobox", fieldbackground=paper, padding=(6, 5))
        style.map('TCombobox',fieldbackground=[('readonly',paper)],selectbackground=[('readonly',paper)],selectforeground=[('readonly',ink)])
        style.configure('TMenubutton',background='#e4edf5',foreground=ink,padding=(8,5))
        style.configure('TNotebook',background=bg,borderwidth=0)
        style.configure('TNotebook.Tab',background='#e0e7ee',foreground=ink,padding=(10,6))
        style.map('TNotebook.Tab',background=[('selected',primary),('active','#d0e5f5')],foreground=[('selected','white')])
        style.configure("TButton", padding=(11, 7), borderwidth=0,
                        background="#e4edf5", foreground=ink)
        style.map("TButton", background=[("active", "#cddff0"), ("disabled", "#e5e9ed")])
        style.configure("Accent.TButton", background=primary, foreground="white", font=("Segoe UI", 10, "bold"), padding=(13, 9))
        style.map("Accent.TButton", background=[("active", "#0c4772"), ("disabled", "#a1b3c2")])
        style.configure("Title.TLabel", font=("Segoe UI", 20, "bold"), foreground="#0b3153")
        style.configure("Section.TLabel", font=("Segoe UI", 13, "bold"), foreground=ink)
        style.configure("Sub.TLabel", font=("Segoe UI", 9), foreground="#557087")
        style.configure("Card.TLabelframe", background=paper, bordercolor="#d8e2ec")
        style.configure("Card.TLabelframe.Label", background=paper, font=("Segoe UI", 10, "bold"))
        style.configure("Nav.TFrame", background="#0d2943")
        style.configure("Nav.TLabel", background="#0d2943", foreground="white")
        style.configure("Nav.TButton", background="#0d2943", foreground="#d9e7f3",
                        font=("Segoe UI", 10), padding=(16, 13), anchor="w", borderwidth=0)
        style.map("Nav.TButton", background=[("active", "#174665")])
        style.configure("NavActive.TButton", background="#126596", foreground="white",
                        font=("Segoe UI", 10, "bold"), padding=(16, 13), anchor="w", borderwidth=0)
        style.configure("Work.TNotebook", background=bg, borderwidth=0, padding=0)
        style.layout("Work.TNotebook", [("Notebook.client", {"sticky": "nswe"})])
        style.layout("Work.TNotebook.Tab", [])
        style.configure("Work.TNotebook.Tab", padding=(12, 8), font=("Segoe UI", 10))
        style.configure("Treeview", rowheight=27, background="white", fieldbackground="white", foreground=ink)
        style.configure("Treeview.Heading", background="#e2e8ee", foreground="#142c42", font=("Segoe UI", 9, "bold"), padding=6)
        style.map("Treeview", background=[("selected", "#d0e5f5")], foreground=[("selected", ink)])

    def _build(self) -> None:
        """Área de trabalho adaptativa: barra curta, navegação recolhível e conteúdo rolável."""
        header = ttk.Frame(self.root, padding=(12, 6, 12, 5))
        header.pack(fill="x")
        headrow = ttk.Frame(header)
        headrow.pack(fill="x")
        ttk.Label(headrow, text="FootingsEC7", style="Title.TLabel").pack(side="left")
        ttk.Label(headrow, text=f"v{VERSION}", style="Sub.TLabel").pack(side="left", padx=6)
        self.section_title = tk.StringVar(value="Projeto")
        ttk.Label(headrow, textvariable=self.section_title, style="Section.TLabel").pack(side="left", padx=12)
        self.nav_toggle = ttk.Menubutton(headrow, text="Navegação")
        self.nav_menu = tk.Menu(self.nav_toggle, tearoff=False)
        self.nav_toggle.configure(menu=self.nav_menu)
        self.nav_toggle.pack(side="right")
        project_button = ttk.Menubutton(headrow, text="Ficheiro")
        project_menu = tk.Menu(project_button, tearoff=False)
        for label, command, shortcut in (
                ("Novo", self.new_project, ""), ("Abrir…", self.open_project, "Ctrl+O"),
                ("Guardar", self.save_project, "Ctrl+S"), ("Guardar como…", self.save_project_as, "Ctrl+Shift+S"),
                ("Guardar revisão…", self.save_named_revision, ""), ("Histórico de revisões", self.show_project_history, "")):
            project_menu.add_command(label=label, command=command, accelerator=shortcut)
        project_menu.add_separator()
        def open_r03c():
            from .r03c_gui import open_study_window
            open_study_window(self.root,self.project_path)
        project_menu.add_command(label='Estudo integrado R03C...',command=open_r03c)
        project_button.configure(menu=project_menu)
        project_button.pack(side="right", padx=5)
        self.status_var = tk.StringVar(value="Pronto")
        self._body = ttk.Frame(self.root)
        self._body.pack(fill="both", expand=True, padx=(7,7), pady=(2,0))
        self.nav = ttk.Frame(self._body, style="Nav.TFrame", width=212)
        self.nav.pack(side="left", fill="y", padx=(0,7))
        self.nav.pack_propagate(False)
        ttk.Label(self.nav, text="  ÁREAS DE TRABALHO", style="Nav.TLabel",
                  font=("Segoe UI",9,"bold")).pack(anchor="w",pady=(16,12))
        self._nav_visible = True
        self.notebook = ttk.Notebook(self._body, style="Work.TNotebook")
        self.notebook.pack(side="left", fill="both", expand=True)
        self.tabs = {}
        sections = (
            ("project", "Projeto"), ("actions", "Ações e combinações"),
            ("soil", "Terreno"),
            ("geometry", "Geometria e materiais"),
            ("layers", "Camadas e assentamentos"),
            ("plan", "Planta de fundações"), ("results", "Resultados"),
            ("opensees", "Análise 3D"), ("help", "Manual"),
        )
        self._navigation = {}
        for key,title in sections:
            if key in ("results","help"):
                frame = ttk.Frame(self.notebook,padding=8)
            else:
                sf=ScrollableFrame(self.notebook)
                frame=sf.inner
                self.tabs[key+"_container"]=sf
            self.tabs[key]=frame
            self.notebook.add(self.tabs.get(key+"_container",frame),text=title)
            btn=ttk.Button(self.nav,text="  "+title,style="Nav.TButton",
                           command=lambda k=key:self._navigate(k))
            btn.pack(fill="x",padx=5,pady=2)
            self._navigation[key]=btn
            self.nav_menu.add_command(label=title, command=lambda k=key:self._navigate(k))
        self.notebook.bind("<<NotebookTabChanged>>",self._sync_navigation)

        # ÚNICA aba para as quatro tipologias, geometria e materiais partilhados.
        parent=self.tabs["geometry"]
        pick=ttk.Frame(parent)
        pick.pack(fill="x",padx=4,pady=(2,9))
        ttk.Label(pick,text="TIPO DE FUNDAÇÃO",font=("Segoe UI",10,"bold")).pack(side="left",padx=(0,10))
        self.foundation_type_var=tk.StringVar(value="Sapata isolada")
        self.foundation_type_combo=ttk.Combobox(pick,textvariable=self.foundation_type_var,
                          values=list(FOUNDATION_TYPES),state="readonly",width=23)
        self.foundation_type_combo.pack(side="left",padx=(0,8))
        self.foundation_type_combo.bind("<<ComboboxSelected>>",lambda event:self._show_foundation_form())
        ttk.Button(pick,text="Materiais ↓",command=lambda:self.tabs["geometry_container"].canvas.yview_moveto(1.0)).pack(side="left",padx=3)
        ttk.Button(pick,text="Aplicar alterações",style="Accent.TButton",command=self.confirm_geometry_materials_gui).pack(side="left",padx=5)
        self.isolated_panel=ttk.Frame(parent)
        self.extended_panel=ttk.Frame(parent)
        self.materials_panel=ttk.Frame(parent)
        self.tabs["geometry"]=self.isolated_panel
        self.tabs["extended"]=self.extended_panel

        self._build_project_tab()
        self._build_geometry_tab()
        self._build_soil_tab()
        self._build_actions_tab()
        self._build_extended_tab()
        self._build_materials_panel()
        self._build_layers_tab()
        self._build_site_plan_tab()
        self._build_results_tab()
        self._build_opensees_tab()
        for key in ('opensees','plan'):
            sf=self.tabs[key+'_container']
            sf.canvas.bind('<Configure>',lambda e,sf=sf:sf.canvas.itemconfigure(
                sf.window,height=max(e.height,sf.inner.winfo_reqheight())),add='+')
        self._build_help_tab()
        self.materials_panel.pack(fill="x",padx=4,pady=(6,12))
        self._show_foundation_form()

        toolbar=ttk.Frame(self.root,padding=(8,5))
        toolbar.pack(fill="x")
        toolbar1=ttk.Frame(toolbar)
        toolbar1.pack(fill="x")
        self.run_button=ttk.Button(toolbar1,text="Calcular seleção",style="Accent.TButton",command=self.calculate_contextual_gui)
        self.run_button.pack(side="left",padx=2)
        self.run_project_button=ttk.Button(toolbar1,text="Calcular projeto",command=self.calculate_whole_project_gui)
        self.run_project_button.pack(side="left",padx=2)
        self.calculation_menu=ttk.Menubutton(toolbar1,text="Outros cálculos")
        calc_menu=tk.Menu(self.calculation_menu,tearoff=False)
        calc_menu.add_command(label="Selecionar várias fundações…",command=lambda:self.calculate_whole_project_gui(selected_only=True))
        calc_menu.add_command(label="Lote de nós isolados (referência)…",command=self.run_node_batch)
        self._reuse_mef=tk.BooleanVar(value=True)
        self._parallel_mef=tk.BooleanVar(value=False)
        calc_menu.add_checkbutton(label="Reutilizar resultados atuais e respostas MEF nesta sessão",variable=self._reuse_mef)
        calc_menu.add_checkbutton(label="Cálculo paralelo (2 processos; experimental)",variable=self._parallel_mef)
        self.calculation_menu.configure(menu=calc_menu);self.calculation_menu.pack(side="left",padx=2)
        self.auto_button=ttk.Button(toolbar1,text="Dimensionar · isolada",command=self.auto_size)
        self.auto_button.pack(side="left",padx=2)
        self.cancel_auto_button=ttk.Button(toolbar1,text="Cancelar",command=self.cancel_auto_size,state="disabled")

        self.batch_button=ttk.Button(toolbar1,text="Calcular lote",command=self.run_node_batch)
        # Calcular lote está disponível no mesmo comando principal, por âmbito.
        self.batch_cancel_button=ttk.Button(toolbar1,text="Cancelar lote",command=self.cancel_node_batch,state="disabled")

        toolbar2=ttk.Frame(toolbar)
        self.export_toolbar=toolbar2
        toolbar2.pack(fill="x",pady=(3,0))
        ttk.Label(toolbar2,text="EXPORTAR",style="Sub.TLabel").pack(side="left",padx=(2,8))
        for text,command in (("XLSX",lambda:self.export_selected_gui("xlsx")),
                             ("PDF",lambda:self.export_selected_gui("pdf")),
                             ("HTML",lambda:self.export_selected_gui("html"))):
            ttk.Button(toolbar2,text=text,command=command).pack(side="left",padx=2)
        self.batch_export_btn=ttk.Button(toolbar2,text="Lote · ZIP / XLSX",
                                         command=self.export_node_batch_gui,state="disabled")
        self.batch_export_btn.pack(side="left",padx=4)
        ttk.Button(toolbar2,text="Projeto · ZIP",command=self.export_project_gui).pack(side="left",padx=4)
        footer=ttk.Frame(self.root,padding=(8,3))
        # Reservar sempre as barras inferiores, inclusive a 800×560 px.
        toolbar.pack_forget()
        footer.pack(side="bottom",fill="x",before=self._body)
        toolbar.pack(side="bottom",fill="x",before=self._body)
        ttk.Label(footer,textvariable=self.status_var,style="Sub.TLabel").pack(side="left",fill="x",expand=True)
        self.workspace_label=tk.StringVar(value="Sem ficheiro")
        ttk.Label(footer,textvariable=self.workspace_label,style="Sub.TLabel").pack(side="right")
        self.root.bind_all("<Control-s>",lambda event:self.save_project())
        self.root.bind_all("<Control-Shift-S>",lambda event:self.save_project_as())
        self.root.bind_all("<Control-o>",lambda event:self.open_project())
        self.root.bind_all("<MouseWheel>",self._on_mouse_wheel,add="+")
        self.root.bind_all("<Button-4>",self._on_mouse_wheel,add="+")
        self.root.bind_all("<Button-5>",self._on_mouse_wheel,add="+")
        self.root.bind("<Configure>",self._on_window_resize,add="+")
        self._sync_navigation()
        self._show_foundation_form()

    def confirm_geometry_materials_gui(self):
        """Apply one foundation; shared material edits invalidate the whole project."""
        try:
            return self._commit_geometry_materials(allow_create=True,notify=True)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root);return False

    def _commit_geometry_materials(self,*,allow_create=False,notify=False):
        from .project_calculation import physical_entries
        from .connected_workflow import sync_registered_geometry
        from .session_results import prune_results
        g,m=self._geometry_materials_from_gui()
        kind=FOUNDATION_TYPES.get(self.foundation_type_var.get(),'isolated')
        node=str(self.vars['reaction.selected_node'].get()).strip()
        name=str(self.vars['foundation_name'].get()).strip() if kind=='isolated' else str(self.ext_vars['name'].get()).strip()
        candidate=copy.deepcopy(self.foundation_registry)
        item=next((x for x in candidate if x['kind']==kind and (x['nodes']==[node] if kind=='isolated' else x['name']==name)),None)
        validate_project(ProjectData(geometry=g if kind=='isolated' else Geometry(),materials=m,layers=[]))
        new_item=item is None and allow_create and kind=='isolated' and bool(node)
        if new_item:
            if kind!='isolated':raise CalculationError('Carregue primeiro a fundação registada na planta.')
            if not node or node not in {str(x.node) for x in self.reaction_rows} and node not in self.node_coordinates:
                raise CalculationError('Selecione um nó importado antes de aplicar a geometria.')
            if not name:raise CalculationError('Indique o nome da sapata.')
            if any(node in e['nodes'] for e in physical_entries(candidate)):raise CalculationError('O nó pertence a outra fundação física. Reveja o cadastro.')
            item=dict(name=name,kind=kind,nodes=[node],geometry=asdict(g));candidate.append(item)
        old=copy.deepcopy(item)
        if item is not None and kind=='isolated':item['geometry']=asdict(g)
        elif item is not None:
            ext=self._extended_config_from_gui()
            if not all(math.isfinite(x) and x>0 for x in (ext.B,ext.L,ext.h,ext.D)) or ext.h>ext.D:
                raise CalculationError('Dimensões B/L/h/D inválidas; h deve ser ≤ D.')
            item['extended']=ext.to_dict()
        changed=new_item or item!=old
        affected={item['name']} if changed else set()
        if changed:
            item.pop('calculation',None)
            affected.update(invalidate_dependent_assemblies(candidate,item['name']))
            if not new_item:sync_registered_geometry(candidate,self.node_coordinates,old)
        material_change=getattr(self,'_confirmed_materials',asdict(m))!=asdict(m)
        candidate=validate_foundation_registry(candidate)
        overrides=copy.deepcopy(self.node_geometry_overrides)
        if item is not None and kind=='isolated' and (changed or (node in overrides and overrides[node]!=asdict(g))):
            if node in overrides and overrides[node]!=asdict(g):affected.add(item['name'])
            overrides[node]=asdict(g)
        # Construct the post-edit project before committing; the old registry and
        # old cache are untouched if validation fails. A geometry edit is allowed
        # even when unrelated input forms are not yet numerically complete.
        try:
            project=self.project_from_gui();project.foundation_registry=candidate;project.node_geometries=overrides
        except (ValueError,TypeError,KeyError,tk.TclError):project=None
        if project is not None:
            kept=prune_results(project,self._whole_results,affected=affected,global_change=material_change)
            candidate=project.foundation_registry
        else:
            kept={k:j for k,j in self._whole_results.items() if not material_change and k not in affected and not set(j['members'])&affected}
            for e in candidate:
                if material_change or e['name'] in affected or (e['kind']=='network' and set(member_names(e))&affected):e.pop('calculation',None)
        self.foundation_registry=candidate;self.node_geometry_overrides=overrides
        if item is not None and kind=='isolated':self.node_foundation_names[node]=item['name']
        removed=set(self._whole_results)-set(kept)
        self._confirmed_materials=asdict(m);self._whole_results=kept
        if changed or affected or material_change or removed:
            self.result=None;self.extended_result=None;self.batch_result=None
            self._extended_inputs_snapshot=None
            snap=self._network_calculation_snapshot
            if material_change or (snap and snap[0] not in kept):
                self.network_result=None;self._network_display_result=None;self._network_calculation_snapshot=None;self.network_mesh_audit=None;self.network_ec2_report=None
        self._refresh_project_result_rows()
        self._refresh_foundation_registry();self._schedule_site_plan()
        if notify:
            status=('Materiais comuns alterados: recálculo de todo o projeto necessário.' if material_change else
                    f'{item["name"]}: alterações aplicadas. Resultados independentes preservados.' if affected else
                    f'{item["name"]}: sem alterações de cálculo.' if item else 'Sem alterações de cálculo na fundação registada.')
            self.status_var.set(status+' Guarde (Ctrl+S).')
            self.project_results_status.set(f'{len(kept)} modelos com resultados preservados. '+status)
        return True

    def _refresh_project_result_rows(self):
        from .project_calculation import element_rows
        self._project_row_records=[(f'{key}:{i}',key,row) for key,job in self._whole_results.items() for i,row in enumerate(element_rows(job))]
        self._render_project_result_rows()

    def _render_project_result_rows(self):
        from .ui_workflow import visible_rows,row_counts,RESULT_COLUMNS
        tree=self.project_results_tree
        selected=tree.selection()
        tree.delete(*tree.get_children());self._whole_row_jobs={}
        records=self._project_row_records
        rows=visible_rows(records,self.project_search.get(),self.project_state_filter.get(),*self._project_sort)
        counts=row_counts(records)
        self.project_kpis.set(f'{len(records)} elementos · {counts["NÃO OK"]} não conformes · {counts["BLOQUEADO"]} bloqueados · {counts["VERIFICAR"]} por verificar · {counts["OK"]} OK')
        self.project_visible_count.set(f'{len(rows)} / {len(records)} visíveis')
        for iid,key,row in rows:
            vals=[row[k] if row[k] is not None else '—' for k in RESULT_COLUMNS]
            vals=[f'{v:.2f}' if isinstance(v,float) else v for v in vals]
            tree.insert('','end',iid=iid,values=vals,tags=(row['state'],));self._whole_row_jobs[iid]=key
        if selected and tree.exists(selected[0]):tree.selection_set(selected[0]);tree.see(selected[0])

    def _sort_project_results(self,column):
        previous,desc=self._project_sort
        self._project_sort=(column,not desc if previous==column else False)
        self._render_project_result_rows()

    def _reset_project_filters(self):
        self.project_search.set('');self.project_state_filter.set('Todos');self._project_sort=('name',False)
        self._render_project_result_rows()

    def _remember_individual_result(self,entry,result):
        from .session_results import cache_job,prune_results,current_entry
        project=self.project_from_gui();job=cache_job(project,entry,result)
        changed=getattr(self,'_confirmed_materials',asdict(project.materials))!=asdict(project.materials)
        self._whole_results=prune_results(project,self._whole_results,global_change=changed)
        self._confirmed_materials=asdict(project.materials)
        # Preserve the just-calculated entry's signed historical status.
        for live in project.foundation_registry:
            if live['name']==entry['name'] and entry.get('calculation'):live['calculation']=copy.deepcopy(entry['calculation'])
        self.foundation_registry=project.foundation_registry
        if current_entry(project,entry,job['signature']):self._whole_results[entry['name']]=job
        self._refresh_project_result_rows()
        self.project_results_status.set(f'{len(self._whole_results)} modelos com resultados atuais nesta sessão.')

    def _build_project_results_view(self):
        self.project_results_frame=ttk.Frame(self.results_mode_tabs,padding=10)
        self.results_mode_tabs.add(self.project_results_frame,text='Elementos calculados')
        f=self.project_results_frame
        self._project_result_title=ttk.Label(f,text='Resultados do projeto',style='Title.TLabel');self._project_result_title.pack(anchor='w')
        self.project_results_status=tk.StringVar(value='Sem resultados nesta sessão.')
        self._project_result_status_label=ttk.Label(f,textvariable=self.project_results_status,wraplength=1050,style='Sub.TLabel');self._project_result_status_label.pack(anchor='w',pady=(2,4))
        self.project_kpis=tk.StringVar();self.project_visible_count=tk.StringVar()
        ttk.Label(f,textvariable=self.project_kpis,style='Section.TLabel').pack(anchor='w',pady=(0,5))
        filters=ttk.Frame(f);filters.pack(fill='x',pady=(0,5))
        self.project_search=tk.StringVar();self.project_state_filter=tk.StringVar(value='Todos')
        self._project_sort=('name',False);self._project_row_records=[]
        ttk.Label(filters,text='Pesquisar').pack(side='left')
        search=ttk.Entry(filters,textvariable=self.project_search,width=19);search.pack(side='left',padx=4,fill='x',expand=True)
        ttk.Combobox(filters,textvariable=self.project_state_filter,values=('Todos','NÃO OK','BLOQUEADO','VERIFICAR','OK'),state='readonly',width=12).pack(side='left',padx=3)
        ttk.Button(filters,text='Limpar',command=self._reset_project_filters).pack(side='left',padx=3)
        ttk.Label(filters,textvariable=self.project_visible_count,style='Sub.TLabel').pack(side='right')
        actions=ttk.Frame(f);actions.pack(fill='x',pady=5)
        ttk.Button(actions,text='Detalhe do elemento',command=self._show_whole_selection).pack(side='left')
        ttk.Button(actions,text='Detalhe do conjunto',command=lambda:self._show_whole_selection(whole=True)).pack(side='left',padx=4)
        ttk.Button(actions,text='Auditar malha',command=self._audit_whole_selection).pack(side='left',padx=4)
        export=ttk.Menubutton(actions,text='Exportar relatório…');menu=tk.Menu(export,tearoff=False)
        for fmt in ('xlsx','pdf','html'):menu.add_command(label='Elemento — '+fmt.upper(),command=lambda fmt=fmt:self._export_whole_selection(fmt))
        menu.add_separator()
        for fmt in ('pdf','xlsx','html'):menu.add_command(label='Conjunto — '+fmt.upper(),command=lambda fmt=fmt:self._export_whole_selection(fmt,whole=True))
        export.configure(menu=menu);export.pack(side='left',padx=4)
        ttk.Label(f,text='Envolventes parciais · Confirmar cobertura e sobreposições viga–sapata · Pendências não equivalem a aprovação.',style='Sub.TLabel',wraplength=690).pack(anchor='w',pady=(0,3))
        wrap=ttk.Frame(f);wrap.pack(fill='both',expand=True)
        cols=('name','type','state','q','w','M','V','T','detail')
        self.project_results_tree=ttk.Treeview(wrap,columns=cols,show='headings',selectmode='browse')
        for k,title,width in zip(cols,('Elemento','Tipo','Estado','q′ máx. ELS (kPa)','w máx. (mm)','|My| ELU (kN·m)','|Vz| ELU (kN)','|T| ELU (kN·m)','Âmbito / cobertura'),(145,90,110,130,100,130,115,130,420)):
            self.project_results_tree.heading(k,text=title,command=lambda col=k:self._sort_project_results(col));self.project_results_tree.column(k,width=width,stretch=False)
        y=ttk.Scrollbar(wrap,orient='vertical',command=self.project_results_tree.yview);x=ttk.Scrollbar(wrap,orient='horizontal',command=self.project_results_tree.xview)
        self.project_results_tree.configure(yscrollcommand=y.set,xscrollcommand=x.set)
        self.project_results_tree.grid(row=0,column=0,sticky='nsew');y.grid(row=0,column=1,sticky='ns');x.grid(row=1,column=0,sticky='ew');wrap.rowconfigure(0,weight=1);wrap.columnconfigure(0,weight=1)
        self.project_results_tree.tag_configure('NÃO OK',background='#fde7e7');self.project_results_tree.tag_configure('BLOQUEADO',background='#e7e9ed');self.project_results_tree.tag_configure('VERIFICAR',background='#fff4db')
        self.project_results_tree.bind('<Double-1>',lambda e:self._show_whole_selection())
        self.project_results_tree.bind('<Return>',lambda e:self._show_whole_selection())
        search.bind('<Escape>',lambda e:self._reset_project_filters())
        self._whole_results={};self._whole_row_jobs={}
        self.project_search.trace_add("write",lambda *_:self._render_project_result_rows())
        self.project_state_filter.trace_add("write",lambda *_:self._render_project_result_rows())
        self._render_project_result_rows()

    def _confirm_project_continuities(self,registry,coords,*,scope=None):
        from .project_calculation import continuity_candidates,add_confirmed_continuity
        candidates,warnings=continuity_candidates(registry,coords,scope=scope)
        if warnings and not messagebox.askyesno('Deteção geométrica','Não foi possível verificar os contornos de:\n'+'\n'.join(warnings)+'\n\nProsseguir sem inferir ligações para estes elementos?',parent=self.root):return None
        if not candidates:return registry
        # All choices unchecked; close/cancel never modifies the project.
        win=tk.Toplevel(self.root);win.title('Confirmar continuidades físicas');win.transient(self.root);win.geometry('800x560')
        outer=ttk.Frame(win,padding=12);outer.pack(fill='both',expand=True)
        ttk.Label(outer,text='Interfaces detetadas na implantação',style='Section.TLabel').pack(anchor='w')
        ttk.Label(outer,text='Selecione apenas as ligações monolíticas reais, com continuidade de armaduras. Proximidade não cria rigidez. Sobreposições coplanares não confirmadas impedem o cálculo dos elementos afetados.',wraplength=750).pack(anchor='w',pady=6)
        table=ScrollableFrame(outer,fit_width=True);table.pack(fill='both',expand=True)
        choices=[]
        for c in candidates:
            var=tk.BooleanVar(value=False);choices.append((c,var))
            label=f'{c["a"]} — {c["b"]}: '+(f'sobreposição {c["area"]:.4f} m²' if c['kind']=='overlap' else 'bordo comum' if c['kind']=='edge' else f'distância {1000*c["distance"]:.1f} mm (sem ligação automática)')
            if not c['compatible']:label+=' · cotas/espessuras por rever'
            ttk.Checkbutton(table.inner,text=label,variable=var,state='normal' if c['compatible'] and c['kind']!='near' else 'disabled').pack(anchor='w',pady=3)
        ttk.Label(outer,text='Parâmetros para membros ainda sem contacto definido (introdução explícita). Nos membros existentes preservam-se os valores.',wraplength=750).pack(anchor='w',pady=5)
        params=ttk.Frame(outer);params.pack(fill='x')
        variables={}
        for i,(key,label) in enumerate((('ks','ks (kN/m³)'),('kt','kt (kN/m³)'),('mu','μ'),('reference','Origem / hipótese'))):
            ttk.Label(params,text=label).grid(row=0,column=i,sticky='w');v=tk.StringVar();variables[key]=v;ttk.Entry(params,textvariable=v,width=15 if i<3 else 37).grid(row=1,column=i,sticky='ew',padx=2)
        params.columnconfigure(3,weight=1)
        mesh=ttk.Frame(outer);mesh.pack(fill='x',pady=4)
        nx_var=tk.StringVar(value='8');ny_var=tk.StringVar(value='6')
        ttk.Label(mesh,text='Malha nominal comum aos conjuntos reunidos (nx / ny):').pack(side='left')
        ttk.Entry(mesh,textvariable=nx_var,width=5).pack(side='left',padx=4);ttk.Entry(mesh,textvariable=ny_var,width=5).pack(side='left')
        ttk.Label(outer,text='A malha dos conjuntos reunidos será atualizada; dimensões e ações mantidas.',wraplength=750).pack(anchor='w')
        result=[]
        def accept():
            try:
                pairs=[(c['a'],c['b']) for c,v in choices if v.get()]
                denied=[(c['a'],c['b']) for c,v in choices if not v.get() and c['kind']=='overlap' and c['base_delta_m']<=1e-5]
                if denied:
                    # No duplicate bearing area. Require review, not independent calculations of overlapping bases.
                    if not messagebox.askyesno('Sobreposição por resolver','Os modelos afetados ficarão bloqueados: '+', '.join(a+' / '+b for a,b in denied)+'. Continuar com os restantes?',parent=win):return
                if pairs:
                    nums={k:float(variables[k].get().replace(',','.')) for k in ('ks','kt','mu')}
                    updated=add_confirmed_continuity(registry,coords,pairs,**nums,reference=variables['reference'].get().strip(),nx=int(nx_var.get()),ny=int(ny_var.get()))
                else:updated=registry
                result.append(updated);win.destroy()
            except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=win)
        bar=ttk.Frame(outer);bar.pack(fill='x',pady=8)
        ttk.Button(bar,text='Cancelar',command=win.destroy).pack(side='right');ttk.Button(bar,text='Confirmar e continuar',style='Accent.TButton',command=accept).pack(side='right',padx=6)
        win.grab_set();self.root.wait_window(win)
        return result[0] if result else None

    def calculate_whole_project_gui(self,selected_only=False,*,selected_names=None):
        from .project_calculation import plan_project,physical_entries,synchronize_all,calculate_jobs,selection_scope
        if self._network_calculation_busy or self._network_mesh_busy or self._extended_busy or any(t is not None and t.is_alive() for t in (self._project_export_worker,self._auto_worker,getattr(self,'_batch_worker',None))):
            messagebox.showwarning(APP_NAME,'Existe outro cálculo ou exportação em curso.');return
        try:
            project=self.project_from_gui()
            selected=list(selected_names) if selected_names is not None else None
            if selected is None and selected_only:
                names=[e['name'] for e in physical_entries(project.foundation_registry)]
                win=tk.Toplevel(self.root);win.title('Fundações a calcular');win.transient(self.root)
                lb=tk.Listbox(win,selectmode='multiple',width=45,height=min(20,max(3,len(names))),exportselection=False);lb.pack(fill='both',expand=True,padx=10,pady=8)
                for name in names:lb.insert('end',name)
                chosen=[]
                def confirm():chosen.extend(names[i] for i in lb.curselection());win.destroy()
                ttk.Button(win,text='Confirmar seleção',command=confirm).pack(pady=5);win.grab_set();self.root.wait_window(win)
                if not chosen:return
                selected=chosen
            scope=selection_scope(project.foundation_registry,selected)
            registry,changed,errors=synchronize_all(project.foundation_registry,project.node_coordinates,selected=selected)
            if changed and not messagebox.askyesno('Atualizar implantação','Sincronizar as ligações:\n'+'\n'.join(changed)+'\n\nSem modificar as sapatas nem ações?',parent=self.root):return
            if errors and not messagebox.askyesno('Ligações por rever','Os conjuntos afetados poderão ficar bloqueados:\n'+'\n'.join(errors)+'\n\nProsseguir com os restantes?',parent=self.root):return
            registry=self._confirm_project_continuities(registry,project.node_coordinates,scope=scope if selected is not None else None)
            if registry is None:return
            project.foundation_registry=registry
            jobs=plan_project(project,selected)
            if not jobs:raise CalculationError('Não existem fundações registadas para calcular.')
            from .point_supports import pending_candidates
            pending=pending_candidates(project,{n for j in jobs for n in j['members']})
            if pending and not messagebox.askyesno('Pilares por confirmar',
                'Existem nós candidatos ainda não associados às fundações:\n'+'\n'.join(n+': '+', '.join(ids) for n,ids in pending.items())+
                '\n\nEstas reações NÃO serão incluídas. Confirme os pilares na planta, ou prossiga apenas para diagnóstico preliminar. Continuar?',parent=self.root):return
            from .session_results import prune_results,split_current_jobs
            global_change=getattr(self,'_confirmed_materials',asdict(project.materials))!=asdict(project.materials)
            jobs,reused=split_current_jobs(project,jobs,self._whole_results,reuse=self._reuse_mef.get() and not global_change)
            if not jobs:
                self.foundation_registry=project.foundation_registry
                self._whole_results=prune_results(project,self._whole_results,global_change=global_change)
                self._whole_results.update(reused)
                self._refresh_project_result_rows();self._refresh_foundation_registry();self._schedule_site_plan()
                self._navigate('results');self.results_mode_tabs.select(self.project_results_frame)
                if selected is not None:
                    row=next((i for i in self.project_results_tree.get_children() if str(self.project_results_tree.item(i,'values')[0]) in selected),None)
                    if row is not None:self.project_results_tree.selection_set(row);self.project_results_tree.see(row)
                message=f'{len(reused)} modelo(s) atual(is) reutilizado(s) nesta sessão; nenhum novo cálculo. Estados e cobertura mantidos.'
                self.project_results_status.set(message);self.status_var.set(message)
                return
            count=sum(len(j['members']) for j in jobs)
            if selected is None or count>len(set(selected)):
                names_text=', '.join(n for j in jobs for n in j['members']) if selected is not None else ''
                from .review_overview import input_review
                missing=[row[0] for row in input_review(project.soil,project.reaction_table) if row[1]=='PENDENTE']
                preflight=('\nDados/validação por confirmar: '+ '; '.join(missing)+'.\nO cálculo numérico não encerra estas verificações.\n') if missing else ''
                if not messagebox.askyesno('Calcular fundações',f'{count} fundações em {len(jobs)} modelos físicos.\n'+(names_text+'\n' if names_text else '')+(f'{len(reused)} modelos atuais reutilizados.\n' if reused else '')+preflight+'Geometrias guardadas, sem redimensionamento. Continuar?',parent=self.root):return
            self.foundation_registry=project.foundation_registry
            for j in jobs:
                # Mark old states invalid for all affected jobs, even on failure/cancel.
                for e in self.foundation_registry:
                    if e['name'] in j['members'] or (e['kind']=='network' and set(member_names(e))&set(j['members'])):e.pop('calculation',None)
            self._whole_results=prune_results(project,self._whole_results,affected={n for j in jobs for n in j['members']},global_change=global_change)
            self._whole_results.update(reused)
            self._confirmed_materials=asdict(project.materials)
            self.foundation_registry=project.foundation_registry
            self._refresh_project_result_rows()
            self.result=None;self.extended_result=None;self.network_result=None;self.batch_result=None
            self._network_calculation_snapshot=None;self._extended_inputs_snapshot=None
            self._network_calculation_busy=True;self._set_calculation_buttons_state('disabled');self._whole_queue=queue.Queue();self._whole_cancel=threading.Event()
            win=tk.Toplevel(self.root);self._whole_progress=win;win.title('Cálculo da seleção' if selected is not None else 'Cálculo do projeto');win.transient(self.root);win.resizable(False,False)
            frame=ttk.Frame(win,padding=18);frame.pack(fill='both',expand=True)
            self._whole_progress_label=tk.StringVar(value='A preparar modelos…');ttk.Label(frame,textvariable=self._whole_progress_label,wraplength=460).pack(anchor='w')
            monitor=self._build_calculation_monitor(frame,self._whole_cancel)
            self._whole_monitor=monitor
            self._whole_progress_bar=monitor['bar']
            win.protocol('WM_DELETE_WINDOW',monitor['request_cancel']);win.grab_set()
            response_dir=None
            if self._reuse_mef.get():
                try:
                    from tempfile import TemporaryDirectory
                    if getattr(self,'_response_cache',None) is None:self._response_cache=TemporaryDirectory(prefix='FootingsEC7_MEF_')
                    response_dir=self._response_cache.name
                except OSError:pass # cache opcional: a análise real continua
            parallel=self._parallel_mef.get() and len(jobs)>1
            case_workers=2 if self._parallel_mef.get() and len(jobs)==1 else 1
            def worker():
                try:
                    run=calculate_jobs
                    if parallel:
                        from .project_parallel import parallel_jobs
                        run=parallel_jobs
                    for j in run(project,jobs,lambda i,n,name:self._whole_queue.put(('progress',(i,n,name))),self._whole_cancel,
                            stage_progress=lambda *v:self._whole_queue.put(('stage',v)),response_checkpoint_dir=response_dir,**({'case_workers':case_workers} if not parallel else {})):self._whole_queue.put(('result',j))
                except Exception as exc:self._whole_queue.put(('error',str(exc)))
                finally:self._whole_queue.put(('done',None))
            self._whole_thread=threading.Thread(target=worker,daemon=True,name='FootingsEC7-whole-project');self._whole_thread.start();self.root.after(120,self._poll_whole_project)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _build_calculation_monitor(self,frame,cancel):
        """Tk is touched only by the main thread. The clock is not a progress estimate."""
        label=tk.StringVar(value='Preparação do cálculo…')
        detail=tk.StringVar(value='A validar os dados de entrada.')
        clock=tk.StringVar(value='Tempo decorrido: 00:00')
        ttk.Label(frame,textvariable=label,style='Section.TLabel').pack(anchor='w',pady=(8,2))
        ttk.Label(frame,textvariable=detail,wraplength=460).pack(anchor='w')
        bar=ttk.Progressbar(frame,maximum=1,length=460,mode='indeterminate');bar.pack(fill='x',pady=8);bar.start(15)
        ttk.Label(frame,textvariable=clock).pack(anchor='w')
        ttk.Label(frame,text='A barra representa a fase atual; não é uma previsão do tempo total.',wraplength=460).pack(anchor='w',pady=4)
        def request_cancel():
            cancel.set();button.configure(state='disabled');label.set('Cancelamento solicitado')
            detail.set('A concluir a operação em curso. O modelo incompleto será descartado.')
        button=ttk.Button(frame,text='Cancelar cálculo',command=request_cancel);button.pack(anchor='e',pady=(6,0))
        return dict(label=label,detail=detail,clock=clock,bar=bar,start=time.monotonic(),cancel=cancel,request_cancel=request_cancel)

    def _update_calculation_monitor(self,monitor,event=None):
        elapsed=int(time.monotonic()-monitor['start']);minutes,seconds=divmod(elapsed,60)
        monitor['clock'].set(f'Tempo decorrido: {minutes//60:02d}:{minutes%60:02d}:{seconds:02d}')
        if event is None or monitor['cancel'].is_set():return
        stage,completed,total,detail=event
        bar=monitor['bar'];monitor['label'].set(f'{stage} · {completed}/{total} concluídos' if total else stage)
        monitor['detail'].set(detail)
        if total:
            if str(bar['mode'])!='determinate':bar.stop();bar.configure(mode='determinate')
            bar.configure(maximum=total,value=completed)
        elif str(bar['mode'])!='indeterminate':
            bar.configure(mode='indeterminate',maximum=100);bar.start(15)

    def _poll_whole_project(self):
        from .project_calculation import element_rows,result_status
        done=False
        try:
            while True:
                event,value=self._whole_queue.get_nowait()
                if event=='progress':
                    i,n,name=value;self._whole_progress_label.set(f'Modelo {i}/{n} · {name}')
                elif event=='stage':self._update_calculation_monitor(self._whole_monitor,value)
                elif event=='result':
                    job=value;e=job['entry'];key=e['name'] if e else ', '.join(job['members'])
                    if job['result'] is not None:
                        live=next((x for x in self.foundation_registry if x['name']==key),None)
                        p=self.project_from_gui()
                        if live is None or foundation_input_fingerprint(p,live)!=job['signature']:
                            job=dict(job,result=None,error='Dados alterados durante o cálculo.')
                        else:
                            from .foundation_network import NetworkResult
                            source='cálculo integral MEF 3D' if live['kind']!='network' and isinstance(job['result'],NetworkResult) else 'cálculo integral'
                            record_calculation(p,live,result_status(job['result']),source)
                    self._whole_results[key]=job
                    self._project_row_records=[r for r in self._project_row_records if r[1]!=key]+[(f'{key}:{i}',key,row) for i,row in enumerate(element_rows(job))]
                    self._render_project_result_rows()
                elif event=='error':messagebox.showerror(APP_NAME,value,parent=self.root)
                elif event=='done':done=True;break
        except queue.Empty:pass
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root);done=True
        self._update_calculation_monitor(self._whole_monitor)
        if not done:self.root.after(120,self._poll_whole_project);return
        self._network_calculation_busy=False;self._set_calculation_buttons_state('normal')
        self._whole_monitor['bar'].stop();self._whole_progress.grab_release();self._whole_progress.destroy()
        failed=sum(j['result'] is None for j in self._whole_results.values())
        self.project_results_status.set(f'{len(self._whole_results)} modelos processados · {failed} bloqueados por dados/execução. '+('Cancelado; resultados parciais.' if self._whole_cancel.is_set() else 'Verificar estados e cobertura de combinações.'))
        self._refresh_foundation_registry();self._schedule_site_plan();self._navigate('results');self.results_mode_tabs.select(self.project_results_frame);self.status_var.set(self.project_results_status.get())

    def _whole_selected_job(self):
        selection=self.project_results_tree.selection()
        if not selection:raise CalculationError('Selecione um elemento na síntese do projeto.')
        j=self._whole_results[self._whole_row_jobs[selection[0]]]
        if j['result'] is None:raise CalculationError(j['error'])
        entry=next((e for e in self.foundation_registry if e['name']==j['entry']['name']),None)
        p=self.project_from_gui()
        if entry is None or foundation_input_fingerprint(p,entry)!=j['signature']:
            raise CalculationError('Os dados foram alterados; recalcule o projeto.')
        if entry['kind']=='network':
            current=current_component(self.foundation_registry,self.node_coordinates,entry)
            if current is None or current['network']!=entry['network']:raise CalculationError('Conectividade alterada; recalcule o projeto.')
        elif connected_sources(self.foundation_registry,entry):raise CalculationError('A fundação passou a pertencer a um conjunto; recalcule.')
        return j,entry

    def _show_whole_selection(self,*,whole=False):
        try:
            j,e=self._whole_selected_job();r=j['result']
            if e['kind']=='network':
                if whole:
                    self.network_result=r;self._network_calculation_snapshot=(e['name'],j['signature'],False);self._show_network_result(r);self._set_unified_results(r,'network');self.results_mode_tabs.select(self.network_result_frame)
                else:
                    name=str(self.project_results_tree.item(self.project_results_tree.selection()[0],'values')[0])
                    from .element_report import tables
                    from .element_detail_ui import ElementDetailWindow
                    from .report_network_presentation import report_config
                    cfg=report_config(e['network'],self.project_from_gui())
                    ElementDetailWindow(self.root,name,str(r.status),tables(r,cfg,name))
            else:
                from .foundation_network import NetworkResult
                if isinstance(r,NetworkResult):
                    # The independent MEF result has the same physical-result
                    # contract. Reuse the paginated individual detail instead of
                    # maintaining a second text-only view.
                    from .independent_mef import configured_independent
                    from .element_report import tables
                    from .element_detail_ui import ElementDetailWindow
                    from .report_network_presentation import report_config
                    project=self.project_from_gui()
                    cfg=report_config(configured_independent(e,project),project)
                    ElementDetailWindow(self.root,e['name'],str(r.status),tables(r,cfg,e['name']))
                    return
                # Do not silently load geometry into editable forms. Open the
                # current result in its dedicated summary; export via project tab.
                win=tk.Toplevel(self.root);win.title('Verificações — '+e['name']);win.geometry('880x520');win.transient(self.root)
                ttk.Label(win,text=e['name']+' · '+str(getattr(r,'overall_status',getattr(r,'status','VERIFICAR'))),style='Title.TLabel').pack(anchor='w',padx=10,pady=8)
                f=ttk.Frame(win);f.pack(fill='both',expand=True,padx=10,pady=5)
                tree=ttk.Treeview(f,columns=('name','value','limit','unit','state'),show='headings')
                for col,label,w in zip(('name','value','limit','unit','state'),('Verificação','Atuante','Limite','Unidade','Estado'),(430,100,100,85,110)):
                    tree.heading(col,text=label);tree.column(col,width=w)
                sb=ttk.Scrollbar(f,command=tree.yview);tree.configure(yscrollcommand=sb.set);tree.pack(side='left',fill='both',expand=True);sb.pack(side='right',fill='y')
                for c in r.checks:tree.insert('','end',values=(c.name,c.value,c.limit,c.unit,c.status))
                ttk.Button(win,text='Fechar',command=win.destroy).pack(pady=5)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _export_whole_selection(self,fmt,*,whole=False):
        try:
            j,e=self._whole_selected_job();r=j['result']
            if e['kind']=='network':
                if whole:
                    self.network_result=r;self._network_calculation_snapshot=(e['name'],j['signature'],False);self._export_network_gui(fmt);return
                name=str(self.project_results_tree.item(self.project_results_tree.selection()[0],'values')[0])
                from .element_report import export_element
                from .report_network_presentation import report_config
                cfg=report_config(e['network'],self.project_from_gui())
                path=filedialog.asksaveasfilename(defaultextension='.'+fmt,initialfile=name+'.'+fmt,filetypes=[(fmt.upper(),'*.'+fmt)])
                if path:self._start_single_report_export(lambda data,target:export_element(data,target,cfg,name,fmt),r,path)
                return
            path=filedialog.asksaveasfilename(defaultextension='.'+fmt,initialfile=e['name']+'.'+fmt,filetypes=[(fmt.upper(),'*.'+fmt)])
            if not path:return
            from .foundation_network import NetworkResult
            if isinstance(r,NetworkResult):
                from .independent_mef import configured_independent
                from .report_network_presentation import report_config
                project=self.project_from_gui()
                cfg=report_config(configured_independent(e,project),project)
                exporter={'xlsx':network_export.export_xlsx,'pdf':network_export.export_pdf,'html':network_export.export_html}[fmt]
                self._start_single_report_export(lambda data,target:exporter(data,target,cfg),r,path)
            elif e['kind']=='isolated':
                exporter={'xlsx':export_xlsx,'pdf':export_pdf,'html':lambda data,target:Path(target).write_text(result_to_html(data),encoding='utf-8')}[fmt]
                self._start_single_report_export(exporter,r,path)
            else:
                exporter={'xlsx':extended.extended_export_xlsx,'pdf':extended.extended_export_pdf,'html':extended.extended_export_html}[fmt]
                self._start_single_report_export(exporter,r,path)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _show_foundation_form(self) -> None:
        """Alterna só os dados específicos, mantendo materiais visíveis para todos."""
        if not hasattr(self,"extended_panel"):return
        for panel in (self.isolated_panel,self.extended_panel):
            panel.pack_forget()
        mode=FOUNDATION_TYPES.get(self.foundation_type_var.get(),"isolated")
        if mode=="isolated":
            self.isolated_panel.pack(fill="x",before=self.materials_panel,padx=4)
        else:
            if hasattr(self,"ext_kind_var"):self.ext_kind_var.set(mode)
            self.extended_panel.pack(fill="x",before=self.materials_panel,padx=4)
            self._apply_extended_typology_visibility()
            self._schedule_extended_preview()
        if hasattr(self,"auto_button"):
            state="normal" if mode=="isolated" else "disabled"
            self.auto_button.configure(state=state)
            self.batch_button.configure(state=state)
        if hasattr(self,'export_toolbar'):
            if mode=="isolated":
                self.batch_export_btn.pack(side="left",padx=4)
            else:
                self.batch_export_btn.pack_forget()
        self.status_var.set("Tipologia: "+self.foundation_type_var.get()+" · Materiais comuns abaixo da geometria")

    def _set_calculation_buttons_state(self,state):
        for name in ('run_button','run_project_button','calculation_menu'):
            widget=getattr(self,name,None)
            if widget is not None:widget.configure(state=state)

    def calculate_explicit_model_gui(self):
        selection=self.plan_tree.selection()
        if not selection:
            messagebox.showwarning(APP_NAME,'Selecione primeiro um modelo no cadastro.',parent=self.root);return
        entry=self.foundation_registry[int(selection[0])]
        if entry['kind']!='network':
            messagebox.showinfo(APP_NAME,'Para fundações físicas utilize Calcular seleção. O cálculo apenas do modelo destina-se aos modelos de rede.',parent=self.root);return
        if role(entry)!='alternative' and len(connected_sources(self.foundation_registry,entry))>1:
            if not messagebox.askyesno(APP_NAME,'Este modelo não inclui todas as ligações físicas. Calcular apenas como alternativa de análise?',parent=self.root):return
        self._site_calculate_registered(entry=entry,explicit_model=True)

    def calculate_contextual_gui(self) -> None:
        """ÚNICO comando Calcular, contextual e sem ambiguidade no cadastro."""
        if self._network_calculation_busy:return
        if self._project_export_worker is not None and self._project_export_worker.is_alive() or self._network_mesh_busy:
            messagebox.showwarning(APP_NAME,'Aguarde a conclusão da análise ou da exportação em curso.');return
        if self.notebook.select()==str(self.tabs.get('results')) and self.results_mode_tabs.select()==str(self.project_results_frame):
            selection=self.project_results_tree.selection()
            if not selection:
                messagebox.showwarning(APP_NAME,'Selecione um elemento na síntese do projeto.',parent=self.root);return
            job=self._whole_results.get(self._whole_row_jobs.get(selection[0]))
            if job:self.calculate_whole_project_gui(selected_names=job['members'])
            return
        if self.notebook.select()==str(self.tabs.get('results')) and (self.results_mode_tabs.select()==str(self.network_result_frame) or (self.results_mode_tabs.select()==str(self.overview_frame) and self._overview_kind=='network')):
            entry=self._network_live_entry()
            if entry is not None:
                self._site_calculate_registered(entry=entry)
                return
        selection=self.plan_tree.selection() if hasattr(self,'plan_tree') else ()
        if self.notebook.select()==str(self.tabs.get('plan_container',self.tabs.get('plan'))):
            if not selection:
                messagebox.showwarning(APP_NAME,'Selecione uma fundação ou conjunto na planta.',parent=self.root);return
            chosen=self.foundation_registry[int(selection[0])]
            if chosen is self._active_registered_foundation():
                if not self._site_update_active_registry():return
                chosen=next(e for e in self.foundation_registry if e['name']==chosen['name'])
            self._site_calculate_registered(entry=chosen)
            return
        self.calculate_selected_gui()

    def _active_registered_foundation(self):
        kind=FOUNDATION_TYPES.get(self.foundation_type_var.get(),"isolated")
        name=(str(self.vars['foundation_name'].get()).strip() if kind=='isolated'
              else str(self.ext_vars['name'].get()).strip())
        node=str(self.vars['reaction.selected_node'].get()).strip()
        return next((e for e in self.foundation_registry if e['kind']==kind and
                     (e['nodes']==[node] if kind=='isolated' else e['name']==name)),None)

    def calculate_selected_gui(self) -> None:
        entry=self._active_registered_foundation()
        if entry:
            # Persist explicit edits before checking network source signatures.
            if not self._site_update_active_registry():return
            entry=next(e for e in self.foundation_registry if e['name']==entry['name'])
            self._site_calculate_registered(entry=entry)
        elif FOUNDATION_TYPES.get(self.foundation_type_var.get())=="isolated":
            self.calculate()
        else:
            self.calculate_extended_gui()

    def export_selected_gui(self,fmt:str) -> None:
        # Export the displayed calculation, not the last geometry-form typology.
        if self.notebook.select()==str(self.tabs.get('results')):
            tab=self.results_mode_tabs.select()
            if tab==str(getattr(self,"project_results_frame",None)):
                self._export_whole_selection(fmt);return
            if tab==str(self.network_result_frame) or (getattr(self,'_overview_kind','')=='network' and tab==str(self.results_mode_tabs.tabs()[0])):
                self._export_network_gui(fmt);return
            if tab==str(self.ext_results_frame):
                self.export_extended_gui(fmt);return
            if tab==str(self.isolated_result_frame):
                {'xlsx':self.export_xlsx_gui,'pdf':self.export_pdf_gui,'html':self.export_html_gui}[fmt]();return
        if FOUNDATION_TYPES.get(self.foundation_type_var.get())!="isolated":
            self.export_extended_gui(fmt)
        elif fmt=="xlsx":self.export_xlsx_gui()
        elif fmt=="pdf":self.export_pdf_gui()
        else:self.export_html_gui()

    def _on_window_resize(self,event:Any=None)->None:
        if event is not None and event.widget is not self.root:return
        width=self.root.winfo_width()
        height=self.root.winfo_height()
        if min(width,height)>1:
            compact=width<1010 or height<720
            if compact and self._nav_visible:
                self.nav.pack_forget()
                self._nav_visible=False
            elif not compact and not self._nav_visible:
                self.nav.pack(side="left",fill="y",before=self.notebook,padx=(0,7))
                self._nav_visible=True
        if hasattr(self,'_results_header') and min(width,height)>1:
            small=height<660
            if small and self._results_header.winfo_manager():
                self._results_header.pack_forget();self._project_result_title.pack_forget()
            elif not small and not self._results_header.winfo_manager():
                self._results_header.pack(fill='x',padx=7,pady=(4,6),before=self.results_mode_tabs)
                self._project_result_title.pack(anchor='w',before=self._project_result_status_label)
        if hasattr(self,'ext_kpi_panels'):
            columns=2 if width<1050 else 4
            if columns!=self._extended_card_columns:
                for i,panel in enumerate(self.ext_kpi_panels):
                    panel.grid_forget()
                    panel.grid(row=i//columns,column=i%columns,sticky='nsew',padx=4,pady=2)
                for j in range(4):self.ext_kpi_cards.columnconfigure(j,weight=1 if j<columns else 0)
                self._extended_card_columns=columns

    def _on_mouse_wheel(self,event:Any)->Optional[str]:
        """Roda do rato no painel atual; preserva scroll próprio de textos e tabelas."""
        try:
            cursor=self.root.winfo_containing(event.x_root,event.y_root)
            if cursor is None:return None
            widget=cursor
            while widget is not None:
                if isinstance(widget,(tk.Text,tk.Listbox,ttk.Treeview)):
                    return None
                parent=widget.winfo_parent()
                if not parent:break
                widget=widget._nametowidget(parent)
            index=self.notebook.index(self.notebook.select())
            tab=self.notebook.tabs()[index]
            scroll=None
            for key in ("project","geometry","soil","actions","layers","plan","opensees"):
                sf=self.tabs.get(key+"_container")
                if sf is not None and str(sf)==tab:
                    scroll=sf
                    break
            if scroll is not None and (isinstance(cursor,tk.Canvas) and cursor is not scroll.canvas):
                return None
            if scroll is not None and event.state & 1:
                scroll.canvas.xview_scroll(-3 if event.num==4 or event.delta>0 else 3,"units")
                return "break"
            if scroll is None and tab==str(self.tabs["results"]):
                if hasattr(self,"ext_results_scroll") and self.results_mode_tabs.select()==str(self.ext_results_frame):
                    scroll=self.ext_results_scroll
            if scroll is None:return None
            if event.num==4:amount=-3
            elif event.num==5:amount=3
            else:amount=-int(event.delta/120)*3 if abs(event.delta)>=120 else (-1 if event.delta>0 else 1)
            if amount:
                scroll.canvas.yview_scroll(amount,"units")
                return "break"
        except (tk.TclError,AttributeError,ValueError):pass
        return None

    def _navigate(self, key: str) -> None:
        if key=="extended":
            self.foundation_type_var.set("Sapata dupla")
            self._show_foundation_form()
            key="geometry"
        container = self.tabs.get(key + "_container", self.tabs[key])
        self.notebook.select(container)
        self._sync_navigation()

    def _sync_navigation(self, _event: Any = None) -> None:
        try:
            current = self.notebook.select()
            self.section_title.set(self.notebook.tab(current,"text"))
            for key, btn in self._navigation.items():
                target = self.tabs.get(key + "_container", self.tabs[key])
                btn.configure(style="NavActive.TButton" if str(target) == current else "Nav.TButton")
        except (AttributeError, tk.TclError):
            return

    def _v(self, key: str, default: Any = "") -> tk.Variable:
        if isinstance(default, bool):
            var: tk.Variable = tk.BooleanVar(value=default)
        else:
            var = tk.StringVar(value=str(default))
        self.vars[key] = var
        return var

    def _entry(self, parent: Any, row: int, label: str, key: str, unit: str = "", default: Any = "", width: int = 14, col: int = 0) -> None:
        ttk.Label(parent, text=label).grid(row=row, column=col, sticky="w", padx=5, pady=4)
        ttk.Entry(parent, textvariable=self._v(key, default), width=width).grid(row=row, column=col+1, sticky="ew", padx=5, pady=4)
        ttk.Label(parent, text=unit).grid(row=row, column=col+2, sticky="w", padx=(0,10), pady=4)

    def _section(self, parent: Any, text: str, row: int, columns: int = 6) -> None:
        ttk.Label(parent, text=text, font=("Segoe UI", 11, "bold")).grid(row=row, column=0, columnspan=columns, sticky="w", pady=(12,5))
        ttk.Separator(parent).grid(row=row+1, column=0, columnspan=columns, sticky="ew", pady=(0,4))

    def _build_project_tab(self) -> None:
        f = self.tabs["project"]
        self._section(f, "Identificação", 0)
        self._entry(f, 2, "Designação do projeto", "project_name", default="", width=31)
        self._entry(f, 3, "Autor", "author", default="", width=31)
        self._entry(f, 6, "Designação da sapata selecionada", "foundation_name", default="", width=31)
        ttk.Label(f, text="Notas").grid(row=4, column=0, sticky="nw", padx=5, pady=4)
        self.notes_text = tk.Text(f, width=38, height=7, wrap="word")
        self.notes_text.grid(row=4, column=1, columnspan=4, sticky="nsew", padx=5, pady=4)
        ttk.Label(f, text="Os esforços deverão ser introduzidos como valores de cálculo já combinados no modelo global.", foreground="#7a4b00").grid(row=5, column=0, columnspan=5, sticky="w", padx=5, pady=8)

    def _build_geometry_tab(self) -> None:
        f = self.tabs["geometry"]
        self._section(f, "Geometria da sapata", 0)
        fields = [
            ("B — dimensão X", "geo.B", "m", 2.40),
            ("L — dimensão Y", "geo.L", "m", 2.40),
            ("h — espessura", "geo.h", "m", 0.55),
            ("Profundidade D", "geo.D", "m", 1.00),
            ("Altura das reações (automática = h nos projetos novos)", "geo.action_height_above_base", "m", 0.55),
            ("Inclinação da base (apenas 0° nesta versão)", "geo.base_inclination_deg", "°", 0.0),
            ("Peso volúmico do betão", "geo.gamma_concrete", "kN/m³", 25.0),
            ("Peso volúmico do aterro", "geo.gamma_backfill", "kN/m³", 18.0),
        ]
        for i, item in enumerate(fields):
            self._entry(f, 2+i, *item)

        self._section(f, "Pilar e posição em planta", 11)
        ttk.Label(f, text="Forma do pilar").grid(row=13, column=0, sticky="w", padx=5, pady=4)
        ttk.Combobox(f, textvariable=self._v("geo.column_shape", "Retangular"),
                     values=list(GUI_COLUMN_SHAPES), state="readonly", width=16).grid(
                         row=13, column=1, sticky="w", padx=5, pady=4)
        ttk.Label(f, text="Pilar circular: bx = diâmetro (ly ignorado).", foreground="#555").grid(
            row=13, column=2, columnspan=3, sticky="w")
        fields2 = [
            ("bx — dimensão X / diâmetro", "geo.bx", "m", 0.40),
            ("ly — dimensão Y", "geo.ly", "m", 0.40),
            ("Excentricidade do CENTRO do pilar — X", "geo.column_offset_x", "m", 0.0),
            ("Excentricidade do CENTRO do pilar — Y", "geo.column_offset_y", "m", 0.0),
        ]
        for i, item in enumerate(fields2):
            self._entry(f, 14+i, *item)
        ttk.Label(f, text=("Origem (0,0): centro geométrico da sapata. X positivo para a direita; "
                           "Y positivo para cima. Para pilar encostado ao bordo, introduza a posição do CENTRO do pilar."),
                  wraplength=1000, foreground="#7a4b00").grid(
            row=18, column=0, columnspan=5, sticky="w", padx=5, pady=5)
        ttk.Label(f, text="Referência X ao redimensionar").grid(row=19,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("geo.position_reference_x",list(GUI_POSITION_X)[0]),
                     values=list(GUI_POSITION_X),state="readonly",width=43).grid(row=19,column=1,columnspan=2,sticky="w",padx=5,pady=4)
        ttk.Label(f, text="Referência Y ao redimensionar").grid(row=20,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("geo.position_reference_y",list(GUI_POSITION_Y)[0]),
                     values=list(GUI_POSITION_Y),state="readonly",width=43).grid(row=20,column=1,columnspan=2,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="Ao DIMENSIONAR AUTOMATICAMENTE: conserva o bordo encostado; nos restantes eixos conserva eX/eY. Após alterar B/L manualmente, use novamente o botão de bordo.",
                  foreground="#7a4b00",wraplength=950).grid(row=21,column=0,columnspan=5,sticky="w",padx=5,pady=4)
        toolbar = ttk.Frame(f)
        toolbar.grid(row=22, column=0, columnspan=5, sticky="w", padx=5, pady=5)
        for text, edge in (("Centrar", "center"), ("Bordo esquerdo", "left"),
                           ("Bordo direito", "right"), ("Bordo inferior", "bottom"),
                           ("Bordo superior", "top")):
            ttk.Button(toolbar, text=text, command=lambda e=edge: self._position_column_at_edge(e)).pack(
                side="left", padx=(0,5))
        corners=ttk.Frame(f)
        corners.grid(row=23,column=0,columnspan=5,sticky="w",padx=5,pady=3)
        for title,edge in (("Canto inferior esquerdo","bottom_left"),("Canto inferior direito","bottom_right"),
                           ("Canto superior esquerdo","top_left"),("Canto superior direito","top_right")):
            ttk.Button(corners,text=title,command=lambda e=edge:self._position_column_at_edge(e)).pack(side="left",padx=(0,5))
        self.column_preview = tk.Canvas(f, width=360, height=235, background="white",
                                        highlightthickness=1, highlightbackground="#b8c1cc")
        self.column_preview.grid(row=24, column=0, columnspan=5, sticky="w", padx=5, pady=6)
        self.column_preview_summary = tk.StringVar(value="")
        ttk.Label(f, textvariable=self.column_preview_summary, wraplength=1100,
                  foreground="#344054").grid(row=25, column=0, columnspan=5, sticky="w", padx=5, pady=3)
        for name in ("geo.B", "geo.L", "geo.bx", "geo.ly", "geo.column_shape",
                     "geo.column_offset_x", "geo.column_offset_y", "geo.position_reference_x", "geo.position_reference_y"):
            self.vars[name].trace_add("write", lambda *_: self._refresh_column_preview())

        self._refresh_column_preview()

    def _build_materials_panel(self) -> None:
        f=self.materials_panel
        self._section(f,"Materiais comuns às quatro tipologias · EC2 / LNEC",0)
        ttk.Button(f,text="↑ Voltar à geometria",command=lambda:self.tabs["geometry_container"].canvas.yview_moveto(0.0)).grid(row=0,column=3,sticky="e",padx=3)
        ttk.Label(f,text="Classe de betão (EC2, Quadro 3.1)").grid(row=2,column=0,sticky="w",padx=5,pady=4)
        self.concrete_class_var=tk.StringVar(value="C25/30")
        ttk.Combobox(f,textvariable=self.concrete_class_var,
                     values=[*EC2_CONCRETE_CLASSES,CUSTOM_CONCRETE],
                     state="readonly",width=23).grid(row=2,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="Classe de aço (LNEC)").grid(row=3,column=0,sticky="w",padx=5,pady=4)
        self.steel_class_var=tk.StringVar(value="A500 NR")
        ttk.Combobox(f,textvariable=self.steel_class_var,
                     values=[*LNEC_STEEL_CLASSES,CUSTOM_STEEL],
                     state="readonly",width=23).grid(row=3,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="fck cilíndrico").grid(row=4,column=0,sticky="w",padx=5,pady=4)
        cvar=self._v("mat.fck",25.0)
        self.fck_entry=ttk.Entry(f,textvariable=cvar,width=14,state="readonly")
        self.fck_entry.grid(row=4,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="MPa").grid(row=4,column=2,sticky="w")
        ttk.Label(f,text="fyk característico").grid(row=5,column=0,sticky="w",padx=5,pady=4)
        svar=self._v("mat.fyk",500.0)
        self.fyk_entry=ttk.Entry(f,textvariable=svar,width=14,state="readonly")
        self.fyk_entry.grid(row=5,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="MPa").grid(row=5,column=2,sticky="w")
        self.concrete_class_var.trace_add("write",lambda *_:self._update_material_classes())
        self.steel_class_var.trace_add("write",lambda *_:self._update_material_classes())
        self._update_material_classes()
        fields=[
            ("γc", "mat.gamma_c", "", 1.50),
            ("γs", "mat.gamma_s", "", 1.15),
            ("αcc", "mat.alpha_cc", "", 1.00),
            ("Recobrimento nominal", "geo.c_nom", "m", 0.075),
            ("cmin,dur", "mat.c_min_dur_mm", "mm", 50.0),
            ("Δcdev", "mat.delta_c_dev_mm", "mm", 10.0),
            ("Diâmetro máximo do agregado", "mat.max_aggregate_mm", "mm", 20.0),
            ("Limite fendilhação wk", "mat.crack_width_limit_mm", "mm", 0.30),
            ("Limite σs / fyk", "mat.steel_stress_limit_ratio", "", 0.80),
            ("Limite σc / fck", "mat.concrete_stress_limit_ratio", "", 0.60),
        ]
        for i,item in enumerate(fields,7):self._entry(f,i,*item)
        ttk.Label(f,text="Diâmetro nominal inicial").grid(row=18,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("geo.nominal_bar_diameter_mm","16"),
                     values=[str(v) for v in LONGITUDINAL_BAR_DIAMETERS_MM],
                     state="readonly",width=12).grid(row=18,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="mm").grid(row=18,column=2,sticky="w")
        ttk.Label(f,text=("Diâmetros: longitudinal Ø10/12/16/20/25/32; transversal Ø10/12/16. "
                          "Confirme a classe de ductilidade e os Documentos de Classificação "
                          "e certificados do aço efetivamente fornecido. As classes não substituem "
                          "a verificação da durabilidade e do recobrimento."),
                  wraplength=650,foreground="#715113").grid(
                   row=19,column=0,columnspan=4,sticky="w",padx=5,pady=(6,10))

    def _update_material_classes(self) -> None:
        if not hasattr(self,"fck_entry"):return
        concrete=EC2_CONCRETE_CLASSES.get(self.concrete_class_var.get())
        steel=LNEC_STEEL_CLASSES.get(self.steel_class_var.get())
        self.fck_entry.configure(state="readonly" if concrete is not None else "normal")
        self.fyk_entry.configure(state="readonly" if steel is not None else "normal")
        if concrete is not None:self.vars["mat.fck"].set(str(concrete))
        if steel is not None:self.vars["mat.fyk"].set(str(steel))

    def _sync_material_classes_from_strengths(self) -> None:
        """Abre projetos antigos sem alterar fck/fyk de valor personalizado."""
        def value(key):
            try:return float(str(self.vars[key].get()).replace(",","."))
            except ValueError:return float("nan")
        ck=value("mat.fck");yk=value("mat.fyk")
        grade=next((k for k,v in EC2_CONCRETE_CLASSES.items() if abs(v-ck)<1e-9),CUSTOM_CONCRETE)
        steel=("A400 NR" if abs(yk-400)<1e-9 else "A500 NR" if abs(yk-500)<1e-9 else CUSTOM_STEEL)
        self.concrete_class_var.set(grade)
        self.steel_class_var.set(steel)
        self._update_material_classes()
        if grade==CUSTOM_CONCRETE:self.vars["mat.fck"].set(str(ck))
        if steel==CUSTOM_STEEL:self.vars["mat.fyk"].set(str(yk))


    def _position_column_at_edge(self, edge: str) -> None:
        try:
            width=self._float("geo.B")
            length=self._float("geo.L")
            bx=self._float("geo.bx")
            ly=self._float("geo.ly")
            shape=GUI_COLUMN_SHAPES.get(str(self.vars["geo.column_shape"].get()), "rectangular")
            geometry=Geometry(B=width, L=length, bx=bx, ly=ly, column_shape=shape)
            x,y=column_offset_at_edge(geometry,edge)
            self.vars["geo.column_offset_x"].set(f"{x:.4f}")
            self.vars["geo.column_offset_y"].set(f"{y:.4f}")
            reference_x="left" if "left" in edge else ("right" if "right" in edge else "center")
            reference_y="bottom" if "bottom" in edge else ("top" if "top" in edge else "center")
            self.vars["geo.position_reference_x"].set(_gui_label(GUI_POSITION_X,reference_x,list(GUI_POSITION_X)[0]))
            self.vars["geo.position_reference_y"].set(_gui_label(GUI_POSITION_Y,reference_y,list(GUI_POSITION_Y)[0]))
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def _refresh_column_preview(self) -> None:
        """Pré-visualização geométrica: não executa verificações resistentes."""
        canvas=getattr(self,"column_preview",None)
        if canvas is None:return
        canvas.delete("all")
        try:
            B=self._float("geo.B");L=self._float("geo.L")
            bx=self._float("geo.bx");ly=self._float("geo.ly")
            ex=self._float("geo.column_offset_x");ey=self._float("geo.column_offset_y")
            shape=GUI_COLUMN_SHAPES.get(str(self.vars["geo.column_shape"].get()),"rectangular")
            rx=GUI_POSITION_X.get(str(self.vars["geo.position_reference_x"].get()),"auto")
            ry=GUI_POSITION_Y.get(str(self.vars["geo.position_reference_y"].get()),"auto")
            g=Geometry(B=B,L=L,bx=bx,ly=ly,column_shape=shape,column_offset_x=ex,column_offset_y=ey,
                       position_reference_x=rx,position_reference_y=ry)
            if min(B,L,bx,ly)<=0: raise ValueError("Dimensões positivas necessárias.")
            distances=column_edge_distances(g)
            valid=all(v>=-1e-9 for v in distances.values())
            W,H=360,235
            sf=min(265/B,150/L)
            xorigin,yorigin=180,113
            X=lambda x:xorigin+x*sf
            Y=lambda y:yorigin-y*sf
            canvas.create_rectangle(X(-B/2),Y(L/2),X(B/2),Y(-L/2),
                                    outline="#364152",width=2,fill="#e7eef3")
            canvas.create_line(X(-B/2)-15,yorigin,X(B/2)+15,yorigin,fill="#788fa4",dash=(4,3))
            canvas.create_line(xorigin,Y(L/2)-15,xorigin,Y(-L/2)+15,fill="#788fa4",dash=(4,3))
            canvas.create_line(xorigin,yorigin,X(ex),Y(ey),fill="#aa590b",width=2,dash=(4,2))
            cv="#9a3412" if not valid else "#d9a15e"
            w_y=bx if shape=="circular" else ly
            if shape=="circular":
                canvas.create_oval(X(ex-bx/2),Y(ey+bx/2),X(ex+bx/2),Y(ey-bx/2),
                                   fill=cv,outline="#9a3412",width=2)
            else:
                canvas.create_rectangle(X(ex-bx/2),Y(ey+w_y/2),X(ex+bx/2),Y(ey-w_y/2),
                                        fill=cv,outline="#9a3412",width=2)
            canvas.create_oval(xorigin-3,yorigin-3,xorigin+3,yorigin+3,fill="#225c91",outline="")
            canvas.create_oval(X(ex)-3,Y(ey)-3,X(ex)+3,Y(ey)+3,fill="#8c2b0e",outline="")
            canvas.create_text(X(B/2)+18,yorigin-7,text="+X",fill="#225c91",font=("Courier New",9))
            canvas.create_text(xorigin+15,Y(L/2)-10,text="+Y",fill="#225c91",font=("Courier New",9))
            canvas.create_text(xorigin,18,text=f"Base: {B:.2f} × {L:.2f} m",font=("Courier New",10,"bold"))
            canvas.create_text(xorigin,H-12,text=f"Centro do pilar: X={ex:+.3f} m | Y={ey:+.3f} m",font=("Courier New",9))
            status="GEOMETRIA VÁLIDA" if valid else "PILAR FORA DA BASE"
            near=[key for key,val in distances.items() if abs(val)<=1e-9]
            sides={"left":"esquerdo","right":"direito","top":"superior","bottom":"inferior"}
            flag=" | Pilar encostado ao(s) bordo(s): "+", ".join(sides[k] for k in near) if near else ""
            summary=(f"{status} | Distâncias da face do pilar aos bordos: "
                     f"esquerdo={distances['left']:.3f} m; direito={distances['right']:.3f} m; "
                     f"inferior={distances['bottom']:.3f} m; superior={distances['top']:.3f} m"+flag+
                     " | " + position_constraint_label(g))
            self.column_preview_summary.set(summary)
        except (ValueError,CalculationError,ZeroDivisionError):
            canvas.create_text(180,113,text="Introduza dimensões e descentramentos válidos.",
                               fill="#9a3412",font=("Courier New",10))
            self.column_preview_summary.set("Pré-visualização indisponível: valores incompletos ou inválidos.")

    def _build_soil_tab(self) -> None:
        f = self.tabs["soil"]
        self._section(f, "Condição de cálculo", 0)
        ttk.Label(f, text="Condições de análise").grid(row=2,column=0,sticky="w",padx=5,pady=4)
        combo=ttk.Combobox(f,textvariable=self._v("soil.analysis_mode","Drenada e não drenada"),values=list(GUI_ANALYSIS_MODES.keys()),state="readonly",width=25)
        combo.grid(row=2,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="Selecione as condições de curto e/ou longo prazo aplicáveis.").grid(row=2,column=2,columnspan=3,sticky="w")

        self._section(f,"Parâmetros resistentes",4)
        fields=[("φ'k","soil.phi_k_deg","°",30.0),("c'k","soil.c_k","kPa",0.0),("cu,k","soil.cu_k","kPa",75.0),("δ/φ' na interface","soil.interface_delta_ratio","",1.0)]
        for i,item in enumerate(fields): self._entry(f,6+i,*item)
        ttk.Checkbutton(f,text="Considerar possível acesso de ar ou água à interface em condição não drenada",variable=self._v("soil.base_air_water_access",False)).grid(row=10,column=0,columnspan=4,sticky="w",padx=5,pady=4)

        self._section(f,"Resistência passiva — opcional",12)
        ttk.Checkbutton(
            f, text="Incluir resistência passiva frontal explicitamente definida",
            variable=self._v("soil.include_passive_resistance", False),
        ).grid(row=14,column=0,columnspan=4,sticky="w",padx=5,pady=4)
        self._entry(f,15,"Resistência passiva característica/avaliada","soil.passive_resistance_kN","kN",0.0)
        self._entry(f,16,"Fracção mobilizada","soil.passive_mobilisation_factor","",0.0)
        ttk.Label(f,text="Ativar apenas quando a permanência do terreno frontal e a mobilização da resistência estiverem devidamente justificadas.",foreground="#7a4b00").grid(row=17,column=0,columnspan=5,sticky="w",padx=5,pady=4)

        self._section(f,"Pesos volúmicos e nível freático",19)
        fields2=[("γ não saturado","soil.gamma_unsat","kN/m³",18.0),("γ saturado","soil.gamma_sat","kN/m³",20.0),("γ água","soil.gamma_water","kN/m³",9.81),("Profundidade do N.F.","soil.water_table_depth","m",10.0)]
        for i,item in enumerate(fields2): self._entry(f,21+i,*item)

        self._section(f,"Critérios de serviço definidos pelo projeto",26)
        self._entry(f,28,"Limite de pressão em serviço (opcional)","soil.q_sls_limit","kPa",0.0)
        self._entry(f,29,"Área mínima em contacto (opcional)","soil.min_contact_ratio_sls_pct","%",0.0)
        self._entry(f,30,"Assentamento total-limite","soil.settlement_limit_mm","mm",25.0)
        self._entry(f,31,"Assentamento diferencial-limite","soil.differential_settlement_limit_mm","mm",15.0)
        self._entry(f,32,"Distorção angular-limite 1/n","soil.angular_distortion_limit_ratio","n",500.0)
        ttk.Label(f,text="Os limites de pressão e de área em contacto só devem ser preenchidos quando definidos pelo projeto ou pelo estudo geotécnico; não constituem limites universais do EC7.",foreground="#7a4b00",wraplength=900).grid(row=33,column=0,columnspan=5,sticky="w",padx=5,pady=5)
        self._section(f,"Método de cálculo geotécnico",35)
        ttk.Label(f,text="Método").grid(row=37,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("soil.geotechnical_input_mode","Analítico — parâmetros do terreno (EC7)"),values=list(GUI_SOIL_INPUT_MODES),state="readonly",width=43).grid(row=37,column=1,sticky="w",padx=5,pady=4)
        ttk.Label(f,text="Se tensão limite, estado limite").grid(row=38,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("soil.limit_state","Tensão admissível — ELS (σadm)"),values=list(GUI_LIMIT_STATES),state="readonly",width=43).grid(row=38,column=1,sticky="w",padx=5,pady=4)
        self._entry(f,39,"σadm — apenas ELS","soil.sigma_adm_kpa","kPa",0.0)
        ttk.Label(f,text="σadm bruta ou líquida").grid(row=40,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("soil.sigma_adm_type","Bruta (gross)"),values=list(GUI_SIGMA_TYPES),state="readonly",width=26).grid(row=40,column=1,sticky="w",padx=5,pady=4)
        self._entry(f,41,"σv0 — apenas σadm líquida","soil.sigma0_reference_kpa","kPa",-1.0)
        self._entry(f,42,"Fonte de σadm — estudo / data","soil.sigma_adm_source","", "", width=55)
        self._entry(f,43,"qRd — apenas ELU, pressão efetiva","soil.q_rd_kpa","kPa",0.0)
        ttk.Label(f,text="Combinações cobertas por qRd").grid(row=44,column=0,sticky="w",padx=5,pady=4)
        ttk.Combobox(f,textvariable=self._v("soil.q_rd_scope",""),values=list(GUI_QRD_SCOPES),state="readonly",width=26).grid(row=44,column=1,sticky="w",padx=5,pady=4)
        self._entry(f,45,"Fonte / âmbito de qRd — estudo / data","soil.q_rd_source","", "", width=55)
        ttk.Checkbutton(f,text="Adotar estimativa ELU (hipótese do projetista; base bruta seca)",variable=self._v("soil.estimated_elu_enabled",False)).grid(row=47,column=0,columnspan=5,sticky="w",padx=5,pady=4)
        self._entry(f,48,"Fator da estimativa ELU × σadm","soil.estimated_elu_factor","",1.5)
        ttk.Label(f,text="σadm (ELS) e qRd documentado (ELU) são independentes. A estimativa ELU é opcional e não qualifica GEO. "
                  "No modo de tensão limite, deslizamento e assentamentos exigem dados adicionais; "
                  "qRd tem de corresponder à área efetiva, à combinação, às ações e ao N.F. declarados.",
                  foreground="#7a4b00",wraplength=900).grid(row=46,column=0,columnspan=5,sticky="w",padx=5,pady=6)
        # Guardar os campos por método; manter parâmetros de água e solo visíveis
        # porque também são usados na interação solo-estrutura e no peso próprio.
        limit_widgets={r:[] for r in range(38,49)}
        for widget in f.winfo_children():
            info=widget.grid_info()
            if info and int(info.get("row",-1)) in limit_widgets:
                limit_widgets[int(info["row"])].append(widget)
        self._soil_limit_widgets=limit_widgets
        # Coloca o modo de entrada geotécnica no topo da aba; parâmetros completos permanecem acessíveis abaixo.
        for child in f.winfo_children():
            info=child.grid_info()
            if info and "row" in info:
                r=int(info["row"])
                child.grid_configure(row=r-35 if r>=35 else r+14)
        ttk.Button(f,text="Estimar módulo de reação vertical (ks)…",command=self._site_estimate_vertical).grid(row=49,column=0,columnspan=3,sticky="w",padx=5,pady=8)
        self._section(f,"Motor de análise — fundações independentes",51)
        ttk.Checkbutton(f,text="OpenSeesPy 3D (desmarcar apenas para referência analítica)",variable=self._v("imef.enabled",False)).grid(row=53,column=0,columnspan=5,sticky="w",padx=5,pady=4)
        self._entry(f,54,"Módulo de reação vertical ks","imef.ks_kN_m3","kN/m³",0.)
        self._entry(f,55,"Módulo de reação tangencial kt","imef.kt_kN_m3","kN/m³",0.)
        self._entry(f,56,"Coeficiente de atrito μ","imef.mu","",0.)
        self._entry(f,57,"Referência dos parâmetros de contacto","imef.reference","","",width=55)
        self._entry(f,58,"Malha nominal X","imef.mesh_nx","",12)
        self._entry(f,59,"Malha nominal Y","imef.mesh_ny","",12)
        ttk.Label(f,text="Apenas no cálculo integral. Os conjuntos conservam os seus parâmetros. Não existe conversão automática da tensão admissível em rigidez; kt=μ=0 implica contacto exclusivamente vertical. O cálculo individual clássico permanece disponível.",wraplength=900,foreground="#7a4b00").grid(row=60,column=0,columnspan=5,sticky="w",padx=5,pady=6)
        self.vars["soil.geotechnical_input_mode"].trace_add("write",lambda *_:self._update_soil_limit_fields())
        self.vars["soil.limit_state"].trace_add("write",lambda *_:self._update_soil_limit_fields())
        self._update_soil_limit_fields()

    def _soil_reference_hints(self):
        from .vertical_estimate import soil_reference_limits
        v=self.vars
        mode=v['soil.geotechnical_input_mode'].get();state=v['soil.limit_state'].get()
        return soil_reference_limits(GUI_SOIL_INPUT_MODES.get(mode,mode),GUI_LIMIT_STATES.get(state,state),*(v['soil.'+k].get() for k in ('sigma_adm_kpa','q_sls_limit','settlement_limit_mm')))

    def _update_soil_limit_fields(self) -> None:
        if not hasattr(self,"_soil_limit_widgets"):
            return
        mode=GUI_SOIL_INPUT_MODES.get(str(self.vars["soil.geotechnical_input_mode"].get()),"")
        legacy=mode=="sigma_adm"
        state=GUI_LIMIT_STATES.get(str(self.vars["soil.limit_state"].get()),"")
        enabled=mode=="limit" or legacy
        for row,widgets in self._soil_limit_widgets.items():
            visible=enabled and (row in (38,46) or (39<=row<=42 and (state=="sls" or legacy))
                                 or (43<=row<=45 and state=="uls" and not legacy)
                                 or (row in (47,48) and (state=="sls" or legacy)))
            for widget in widgets:
                (widget.grid if visible else widget.grid_remove)()

    def _build_actions_tab(self) -> None:
        f = self.tabs["actions"]
        for column in range(10):
            f.columnconfigure(column, weight=1 if column in (3, 4, 5, 6, 7, 8, 9) else 0)

        ttk.Label(
            f,
            text=(
                "FZ é a direcção axial; FX e FY são transversais. "
                "É possível calcular vários nós independentemente, conservando a geometria específica de cada sapata."
            ),
            foreground="#444",
        ).grid(row=0, column=0, columnspan=10, sticky="w", padx=5, pady=8)

        self._section(f, "1. Colar ou importar a tabela de reações", 1, columns=10)
        ttk.Label(
            f,
            text=(
                "Cole a tabela diretamente na caixa abaixo com Ctrl+V. "
                "A primeira linha deve conter os cabeçalhos Node/Case, FX, FY, FZ, MX, MY e MZ."
            ),
            wraplength=1050,
        ).grid(row=3, column=0, columnspan=10, sticky="w", padx=5, pady=(2, 5))

        paste_frame = ttk.Frame(f)
        paste_frame.grid(row=4, column=0, columnspan=10, sticky="nsew", padx=5, pady=4)
        self.reaction_paste_text = tk.Text(
            paste_frame,
            height=9,
            wrap="none",
            undo=True,
            font=("Courier New", 9),
        )
        paste_ysb = ttk.Scrollbar(paste_frame, orient="vertical", command=self.reaction_paste_text.yview)
        paste_xsb = ttk.Scrollbar(paste_frame, orient="horizontal", command=self.reaction_paste_text.xview)
        self.reaction_paste_text.configure(yscrollcommand=paste_ysb.set, xscrollcommand=paste_xsb.set)
        self.reaction_paste_text.grid(row=0, column=0, sticky="nsew")
        paste_ysb.grid(row=0, column=1, sticky="ns")
        paste_xsb.grid(row=1, column=0, sticky="ew")
        paste_frame.columnconfigure(0, weight=1)
        paste_frame.rowconfigure(0, weight=1)

        toolbar = ttk.Frame(f)
        toolbar.grid(row=5, column=0, columnspan=10, sticky="ew", padx=5, pady=4)
        ttk.Button(toolbar, text="Processar tabela colada", command=self.read_reaction_paste_box).pack(side="left")
        ttk.Button(
            toolbar,
            text="Colar e processar",
            command=self.paste_reaction_table,
        ).pack(side="left", padx=5)
        ttk.Button(toolbar, text="Importar reações nodais (kN, kN·m)", command=self.import_reaction_file).pack(side="left")
        ttk.Button(toolbar,text="Importar reações lineares (kN/m, kN·m/m)",
                   command=self.import_linear_actions_gui).pack(side="left",padx=(9,4))
        ttk.Button(toolbar, text="Limpar tabela", command=self.clear_reaction_table).pack(side="left", padx=5)
        coordinates_toolbar = ttk.Frame(f)
        coordinates_toolbar.grid(row=6, column=0, columnspan=10, sticky="w", padx=5, pady=(3,5))
        ttk.Button(coordinates_toolbar, text="Importar coordenadas dos nós (m)",
                   command=self.import_node_coordinate_file).pack(side="left", padx=(0,9))
        self.linear_actions_status=tk.StringVar(value="Reações lineares: não importadas")
        ttk.Label(coordinates_toolbar,textvariable=self.linear_actions_status,style="Sub.TLabel").pack(side="left",padx=10)
        ttk.Button(coordinates_toolbar,text="Consultar reações lineares",command=self.show_linear_actions_gui).pack(side="left",padx=4)
        self.node_coordinates_status = tk.StringVar(value="Sem coordenadas importadas")
        ttk.Label(coordinates_toolbar, textvariable=self.node_coordinates_status,
                  style="Sub.TLabel").pack(side="left")
        ttk.Button(toolbar,text="Validar nós e combinações",command=self.preflight_node_batch_gui).pack(side="left",padx=5)
        self.reaction_source_var = tk.StringVar(value="Modo manual")
        ttk.Label(toolbar, textvariable=self.reaction_source_var, foreground="#005a8d").pack(side="left", padx=12)

        self._section(f, "2. Selecionar o nó e classificar as combinações", 7, columns=10)
        ttk.Label(f, text="Nó a analisar").grid(row=9, column=0, sticky="w", padx=5, pady=4)
        self.node_combo = ttk.Combobox(
            f, textvariable=self._v("reaction.selected_node", ""), values=[], state="readonly", width=18
        )
        self.node_combo.grid(row=9, column=1, sticky="w", padx=5, pady=4)
        self.node_combo.bind("<<ComboboxSelected>>", self._on_selected_reaction_node)
        batch_bar=ttk.Frame(f)
        batch_bar.grid(row=8,column=0,columnspan=10,sticky="ew",padx=5,pady=5)
        ttk.Label(batch_bar,text="Nós para cálculo conjunto").pack(side="left")
        self.batch_spec_var=self._v("batch.nodes","")
        ttk.Entry(batch_bar,textvariable=self.batch_spec_var,width=28).pack(side="left",padx=7)
        ttk.Label(batch_bar,text="Ex.: 1-5, 8, 12 ou TODOS").pack(side="left",padx=(0,10))
        ttk.Button(batch_bar,text="Todos os nós",command=lambda:self.batch_spec_var.set("TODOS")).pack(side="left",padx=3)
        ttk.Button(batch_bar,text="Nó atual",command=lambda:self.batch_spec_var.set(self.vars["reaction.selected_node"].get())).pack(side="left",padx=3)
        ttk.Button(batch_bar,text="Geometrias por nó...",command=self.edit_node_geometries).pack(side="left",padx=3)
        self.batch_auto_var=self._v("batch.auto_size",False)
        ttk.Checkbutton(batch_bar,text="Dimensionar cada sapata automaticamente",variable=self.batch_auto_var).pack(side="left",padx=8)

        ttk.Label(f, text="ELS característica").grid(row=9, column=2, sticky="w", padx=5, pady=4)
        self.sls_entry = ttk.Entry(f, textvariable=self._v("reaction.sls_cases", ""), width=28)
        self.sls_entry.grid(row=9, column=3, columnspan=2, sticky="ew", padx=5, pady=4)
        self.sls_entry.bind("<KeyRelease>", lambda _e: self.refresh_reaction_tree())
        ttk.Label(f, text="Ex.: 361-376 ou 361, 365, 370").grid(
            row=9, column=5, columnspan=4, sticky="w", padx=5
        )

        ttk.Label(f, text="ELS frequente").grid(row=10, column=2, sticky="w", padx=5, pady=4)
        self.sls_frequent_entry = ttk.Entry(f, textvariable=self._v("reaction.sls_frequent_cases", ""), width=28)
        self.sls_frequent_entry.grid(row=10, column=3, columnspan=2, sticky="ew", padx=5, pady=4)
        self.sls_frequent_entry.bind("<KeyRelease>", lambda _e: self.refresh_reaction_tree())
        ttk.Label(f, text="Opcional").grid(row=10, column=5, sticky="w", padx=5)

        ttk.Label(f, text="ELS quase permanente").grid(row=11, column=2, sticky="w", padx=5, pady=4)
        self.sls_qp_entry = ttk.Entry(f, textvariable=self._v("reaction.sls_quasi_permanent_cases", ""), width=28)
        self.sls_qp_entry.grid(row=11, column=3, columnspan=2, sticky="ew", padx=5, pady=4)
        self.sls_qp_entry.bind("<KeyRelease>", lambda _e: self.refresh_reaction_tree())
        ttk.Label(f, text="Utilizada no cálculo dos assentamentos diferidos, quando especificada").grid(row=11, column=5, columnspan=4, sticky="w", padx=5)

        ttk.Label(f, text="Tratamento DA1").grid(row=12, column=0, sticky="w", padx=5, pady=4)
        mode = ttk.Combobox(
            f,
            textvariable=self._v("reaction.ec7_mode", "ELU genéricas — avaliação C1/M1 e C2/M2 (aproximação EC7)"),
            values=list(GUI_EC7_MODES.keys())[:2],
            state="readonly",
            width=62,
        )
        mode.grid(row=12, column=1, sticky="w", padx=5, pady=4)
        mode.bind("<<ComboboxSelected>>", lambda _e: self.refresh_reaction_tree())
        ttk.Label(f, text="Quando o programa estrutural só fornece ELU genéricas, use o modo de aproximação. Para DA1 integral são necessários efeitos C1/A1 e C2/A2 independentes.",wraplength=850).grid(
            row=12, column=2, columnspan=7, sticky="w", padx=5
        )

        ttk.Label(f, text="Combinações DA1-C1").grid(row=13, column=0, sticky="w", padx=5, pady=4)
        self.c1_entry = ttk.Entry(f, textvariable=self._v("reaction.c1_cases", ""), width=24)
        self.c1_entry.grid(row=13, column=1, columnspan=2, sticky="ew", padx=5, pady=4)
        self.c1_entry.bind("<KeyRelease>", lambda _e: self.refresh_reaction_tree())
        ttk.Label(f, text="DA1-C2").grid(row=13, column=3, sticky="e", padx=5, pady=4)
        self.c2_entry = ttk.Entry(f, textvariable=self._v("reaction.c2_cases", ""), width=24)
        self.c2_entry.grid(row=13, column=4, columnspan=2, sticky="ew", padx=5, pady=4)
        self.c2_entry.bind("<KeyRelease>", lambda _e: self.refresh_reaction_tree())
        ttk.Label(f, text="No modo com listas separadas, cada combinação ELU deve ser atribuída exclusivamente a C1 ou C2.").grid(
            row=13, column=6, columnspan=3, sticky="w", padx=5
        )

        self.linear_elu_cases_var=tk.StringVar(value="")
        ttk.Label(f,text="ELU lineares (explícitas)").grid(row=10,column=0,sticky="w",padx=5,pady=4)
        ttk.Entry(f,textvariable=self.linear_elu_cases_var,width=24).grid(row=10,column=1,sticky="ew",padx=5,pady=4)
        ttk.Label(f,text="Obrigatório para usar reações por metro; restantes combinações não são assumidas como ELU.",
                  style="Sub.TLabel",wraplength=650).grid(row=11,column=0,columnspan=2,sticky="w",padx=5,pady=3)
        ttk.Label(f, text="Origem DA1 A1/A2").grid(row=15, column=0, sticky="w", padx=5, pady=4)
        ttk.Entry(f,textvariable=self._v("reaction.da1_generation_reference", ""),
                  width=68).grid(row=15,column=1,columnspan=5,sticky="ew",padx=5,pady=4)
        ttk.Label(f,text="Referência da exportação C1/A1 e C2/A2. Não comprova automaticamente as ações.",
                  wraplength=430).grid(row=15,column=6,columnspan=3,sticky="w",padx=5)
        ttk.Label(f, text="Convenção de sinal da força axial FZ").grid(row=14, column=0, sticky="w", padx=5, pady=4)
        ttk.Combobox(
            f,
            textvariable=self._v("reaction.fz_compression_sign", "Compressão negativa"),
            values=list(GUI_FZ_SIGNS.keys()),
            state="readonly",
            width=18,
        ).grid(row=14, column=1, sticky="w", padx=5, pady=4)
        ttk.Checkbutton(
            f,
            text="Inverter FX, FY, MX, MY e MZ (reações de apoio para ações aplicadas à fundação)",
            variable=self._v("reaction.invert_transverse_and_moments", True),
        ).grid(row=14, column=2, columnspan=7, sticky="w", padx=5, pady=4)

        self._section(f, "3. Tabela processada e filtrada", 16, columns=10)
        tree_frame = ttk.Frame(f)
        tree_frame.grid(row=18, column=0, columnspan=10, sticky="nsew", padx=5, pady=4)
        cols = ("active", "node", "case", "type", "FX", "FY", "FZ", "MX", "MY", "MZ")
        self.reaction_tree = ttk.Treeview(tree_frame, columns=cols, show="headings", height=14)
        labels = {
            "active": "Usar", "node": "Nó", "case": "Combinação", "type": "Tipo",
            "FX": "FX [kN]", "FY": "FY [kN]", "FZ": "FZ [kN]",
            "MX": "MX [kN.m]", "MY": "MY [kN.m]", "MZ": "MZ [kN.m]",
        }
        widths = {
            "active": 50, "node": 70, "case": 95, "type": 85,
            "FX": 90, "FY": 90, "FZ": 90, "MX": 95, "MY": 95, "MZ": 95,
        }
        for col in cols:
            self.reaction_tree.heading(col, text=labels[col])
            self.reaction_tree.column(col, width=widths[col], anchor="center")
        ysb = ttk.Scrollbar(tree_frame, orient="vertical", command=self.reaction_tree.yview)
        xsb = ttk.Scrollbar(tree_frame, orient="horizontal", command=self.reaction_tree.xview)
        self.reaction_tree.configure(yscrollcommand=ysb.set, xscrollcommand=xsb.set)
        self.reaction_tree.grid(row=0, column=0, sticky="nsew")
        ysb.grid(row=0, column=1, sticky="ns")
        xsb.grid(row=1, column=0, sticky="ew")
        tree_frame.columnconfigure(0, weight=1)
        tree_frame.rowconfigure(0, weight=1)
        self.reaction_tree.tag_configure("ELS", background="#eaf3ff")
        self.reaction_tree.tag_configure("C1", background="#eef8ee")
        self.reaction_tree.tag_configure("C2", background="#fff5df")
        self.reaction_tree.bind("<Double-1>", self.toggle_reaction_row)

        ttk.Label(
            f,
            text="Utilize duplo clique para incluir ou excluir uma linha. A visualização é filtrada pelo nó selecionado.",
            foreground="#555",
        ).grid(row=19, column=0, columnspan=9, sticky="w", padx=5, pady=3)

        self._section(f, "Introdução manual - aplicável apenas quando não existe uma tabela importada", 21, columns=10)
        headers = ["Combinação", "N [kN]", "Hx [kN]", "Hy [kN]", "Mx [kN.m]", "My [kN.m]", "Mz [kN.m]"]
        for j, header in enumerate(headers):
            ttk.Label(f, text=header, font=("Segoe UI", 9, "bold")).grid(row=23, column=j, padx=5, pady=5)
        manual_rows = [
            ("C1", "DA1 - C1", 1000, 0, 0, 0, 0, 0),
            ("C2", "DA1 - C2", 850, 0, 0, 0, 0, 0),
            ("SLS", "ELS", 700, 0, 0, 0, 0, 0),
        ]
        for grid_row, (key, name, N, Hx, Hy, Mx, My, Mz) in enumerate(manual_rows, start=24):
            ttk.Label(f, text=name).grid(row=grid_row, column=0, sticky="w", padx=5, pady=4)
            for column, (suffix, value) in enumerate(
                (("N", N), ("Hx", Hx), ("Hy", Hy), ("Mx", Mx), ("My", My), ("Mz", Mz)), start=1
            ):
                ttk.Entry(f, textvariable=self._v(f"act.{key}.{suffix}", value), width=13).grid(
                    row=grid_row, column=column, padx=5, pady=4
                )
        ttk.Label(
            f,
            text="No modo manual: C1 = A1 + M1 + R1 e C2 = A2 + M2 + R1. A aplicação da DA1 em Portugal requer a verificação de ambas as combinações.",
            foreground="#005a8d",
        ).grid(row=28, column=0, columnspan=8, sticky="w", padx=5, pady=10)

    def read_reaction_paste_box(self) -> None:
        try:
            text = self.reaction_paste_text.get("1.0", "end").strip()
            if not text:
                raise CalculationError("Cole primeiro a tabela na caixa de texto apresentada na aba Reacções e combinações.")
            rows = reaction_rows_from_text(text)
            self.set_reaction_rows(rows, "Tabela colada")
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def paste_reaction_table(self) -> None:
        try:
            text = self.root.clipboard_get()
            if not str(text).strip():
                raise CalculationError("A área de transferência está vazia.")
            self.reaction_paste_text.delete("1.0", "end")
            self.reaction_paste_text.insert("1.0", text)
            rows = reaction_rows_from_text(text)
            self.set_reaction_rows(rows, "Tabela colada")
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def import_reaction_file(self) -> None:
        path = filedialog.askopenfilename(filetypes=[("Tabelas de reacções", "*.xlsx *.csv"), ("Excel", "*.xlsx"), ("CSV", "*.csv")])
        if not path:
            return
        try:
            rows = reaction_rows_from_file(path)
            self.set_reaction_rows(rows, os.path.basename(path))
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def import_node_coordinate_file(self) -> None:
        path = filedialog.askopenfilename(filetypes=[("Coordenadas dos nós (CSV)", "*.csv"), ("Todos os ficheiros", "*.*")])
        if not path:
            return
        try:
            parsed = node_coordinates_from_file(path)
            nodes_in_reactions = {r.node for r in self.reaction_rows}
            overlap = len(nodes_in_reactions.intersection(parsed))
            self.node_coordinates = parsed
            self.node_coordinates_source = Path(path).name
            self.node_coordinates_status.set(
                f"Coordenadas: {self.node_coordinates_source} · {len(parsed)} nós · "
                f"{overlap}/{len(nodes_in_reactions)} nós das reações encontrados")
            self.status_var.set("Coordenadas importadas; confirme a correspondência entre os modelos.")
            if hasattr(self,'plan_canvas'):self._schedule_site_plan()
            messagebox.showinfo(APP_NAME,
                f"Importados {len(parsed)} nós do ficheiro {Path(path).name}.\n"
                f"Correspondência com reações: {overlap}/{len(nodes_in_reactions)} nós.\n"
                "Os eixos globais XY serão preservados; nenhuma secção de pilar será presumida.")
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def position_combined_from_node_coordinates(self) -> None:
        """Define os pilares da dupla pelas posições globais e dimensões confirmadas."""
        if self.ext_kind_var.get() != 'combined':
            messagebox.showwarning(APP_NAME, 'Esta operação aplica-se a sapatas duplas.')
            return
        if not self.node_coordinates:
            messagebox.showwarning(APP_NAME, 'Importe primeiro o ficheiro CSV de coordenadas na aba Ações.')
            return
        try:
            existing={s.node:s for s in extended.parse_supports(self.ext_supports_text.get('1.0','end'))}
        except Exception as exc:
            messagebox.showerror(APP_NAME, f'Corrija primeiro a lista dos pilares: {exc}')
            return
        default_nodes = ', '.join(existing) if len(existing)==2 else ''
        raw=simpledialog.askstring('Posicionar sapata dupla',
              'Indique os dois nós separados por ponto e vírgula, vírgula ou espaço:',
              initialvalue=default_nodes, parent=self.root)
        if raw is None:return
        ids=[x for x in re.split(r'[;,\s]+',raw.strip()) if x]
        try:
            if len(ids)!=2 or ids[0]==ids[1]:
                raise CalculationError('Indique dois nós diferentes.')
            sizes={}
            for node in ids:
                if node not in self.node_coordinates:
                    raise CalculationError(f'Nó {node} não encontrado no CSV de coordenadas.')
                if node in existing:
                    e=existing[node]
                    sizes[node]=(e.bx,e.ly,e.shape)
                    continue
                response=simpledialog.askstring(
                    'Secção do pilar '+node,
                    f'Nó {node}: indique bx;ly (retangular) ou CIRC;diâmetro, em metros.\n'
                    'Exemplos: 0.30;0.40   ou   CIRC;0.30',
                    parent=self.root)
                if response is None:return
                parts=[x.strip() for x in response.split(';')]
                if len(parts)==2 and parts[0].upper()=='CIRC':
                    d=float(parts[1].replace(',','.')); sizes[node]=(d,d,'circular')
                elif len(parts)==2:
                    sizes[node]=(float(parts[0].replace(',','.')),float(parts[1].replace(',','.')),'rectangular')
                else:
                    raise CalculationError(f'Nó {node}: secção inválida; use bx;ly ou CIRC;diâmetro.')
            supports,origin=supports_from_global_nodes(ids,self.node_coordinates,sizes)
            # Não alterar a geometria da base nem a sua orientação silenciosamente.
            B=float(self.ext_vars['B'].get().replace(',','.'))
            L=float(self.ext_vars['L'].get().replace(',','.'))
            neededB=2*max(abs(z.x)+z.bx/2 for z in supports)
            neededL=2*max(abs(z.y)+z.ly/2 for z in supports)
            if B+1e-9<neededB or L+1e-9<neededL:
                raise CalculationError(
                    f'A sapata atual ({B:.2f} × {L:.2f} m) não contém os pilares. '
                    f'Dimensões geométricas mínimas: B ≥ {neededB:.2f} m, L ≥ {neededL:.2f} m. '
                    'Ajuste a planta antes de importar as posições.')
            self.ext_supports_text.delete('1.0','end')
            self.ext_supports_text.insert('1.0','\n'.join(format_support(z) for z in supports))
            self.extended_result=None
            self._extended_inputs_snapshot=None
            self._schedule_extended_preview()
            self.ext_status_var.set(
                f'Nós {ids[0]} e {ids[1]} · distância XY = '
                f'{math.hypot(supports[1].x-supports[0].x,supports[1].y-supports[0].y):.3f} m · '
                f'origem global XY = ({origin["x"]:.3f}, {origin["y"]:.3f}) m. '
                'Base orientada nos eixos globais; confirme a implantação.')
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc))

    def _batch_nodes(self) -> List[str]:
        return parse_node_selection(str(self.batch_spec_var.get()),available_reaction_nodes(self.reaction_rows))

    def edit_node_geometries(self) -> None:
        try:
            nodes=self._batch_nodes()
            base=self.project_from_gui().geometry
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        dialog=tk.Toplevel(self.root);dialog.title("Geometria e σadm por nó");dialog.geometry("1400x570");dialog.transient(self.root)
        ttk.Label(dialog,text="Defina a geometria e, no modo de tensão admissível, σadm individual para cada nó. Parâmetros não alterados usam os valores gerais do projeto.",wraplength=1180).pack(anchor="w",padx=12,pady=8)
        columns=("node","B","L","h","bx","ly","shape","ox","oy","refx","refy","D","height","sigma")
        heads=("Nó","B (m)","L (m)","h (m)","bx (m)","ly (m)","Pilar","eX-centro (m)","eY-centro (m)","Ref. X","Ref. Y","D (m)","Reações/base (m)","σadm (kPa)")
        tv=ttk.Treeview(dialog,columns=columns,show="headings",selectmode="extended",height=15)
        for key,title in zip(columns,heads):tv.heading(key,text=title);tv.column(key,width=125 if key in ("shape","height") else 82,anchor="center")
        tv.pack(fill="both",expand=True,padx=12,pady=4)
        fields=("B","L","h","bx","ly","column_shape","column_offset_x","column_offset_y","position_reference_x","position_reference_y","D","action_height_above_base","sigma_adm_kpa")
        def node_values(node):
            g=asdict(base)
            g["sigma_adm_kpa"]=self._float("soil.sigma_adm_kpa")
            g.update(self.node_geometry_overrides.get(node,{}))
            return g
        def redraw():
            for key in tv.get_children():tv.delete(key)
            for node in nodes:
                g=node_values(node)
                vals=[node]+[g[k] for k in fields]
                tv.insert("","end",iid=node,values=[v if not isinstance(v,float) else f"{v:.3f}" for v in vals],tags=("override",) if node in self.node_geometry_overrides else ())
        tv.tag_configure("override",background="#e9f2fa");redraw()
        def edit_one(_event=None):
            selected=tv.selection()
            if len(selected)!=1:
                messagebox.showinfo(APP_NAME,"Selecione apenas um nó para editar.",parent=dialog);return
            node=selected[0];g=node_values(node)
            sub=tk.Toplevel(dialog);sub.title(f"Geometria — nó {node}");sub.transient(dialog);sub.grab_set()
            entries={}
            for i,key in enumerate(fields):
                label=heads[i+1];ttk.Label(sub,text=label).grid(row=i,column=0,sticky="w",padx=10,pady=4)
                val=tk.StringVar(value=str(g[key]));entries[key]=val
                if key=="column_shape":
                    ttk.Combobox(sub,textvariable=val,values=["rectangular","circular"],state="readonly",width=19).grid(row=i,column=1,padx=10,pady=3)
                elif key in ("position_reference_x","position_reference_y"):
                    options=("auto","center","left","right") if key.endswith("_x") else ("auto","center","bottom","top")
                    ttk.Combobox(sub,textvariable=val,values=options,state="readonly",width=19).grid(row=i,column=1,padx=10,pady=3)
                else:ttk.Entry(sub,textvariable=val,width=23).grid(row=i,column=1,padx=10,pady=3)
            # O posicionamento por bordos está disponível também em geometria por nó.
            r0=len(fields)
            ttk.Label(sub,text="eX/eY: coordenadas do centro do pilar a partir do centro da sapata.",
                      foreground="#7a4b00").grid(row=r0,column=0,columnspan=3,sticky="w",padx=10,pady=(7,3))
            placement=ttk.Frame(sub)
            placement.grid(row=r0+1,column=0,columnspan=3,sticky="w",padx=10,pady=5)
            def place_node(edge):
                try:
                    gg=Geometry(B=float(entries['B'].get().replace(',','.')),
                                L=float(entries['L'].get().replace(',','.')),
                                bx=float(entries['bx'].get().replace(',','.')),
                                ly=float(entries['ly'].get().replace(',','.')),
                                column_shape=entries['column_shape'].get())
                    ex,ey=column_offset_at_edge(gg,edge)
                    entries['column_offset_x'].set(f"{ex:.4f}")
                    entries['column_offset_y'].set(f"{ey:.4f}")
                    entries['position_reference_x'].set('left' if 'left' in edge else 'right' if 'right' in edge else 'center')
                    entries['position_reference_y'].set('bottom' if 'bottom' in edge else 'top' if 'top' in edge else 'center')
                except Exception as exc:
                    messagebox.showerror(APP_NAME,str(exc),parent=sub)
            for title,edge in (("Centrar","center"),("Bordo esquerdo","left"),
                               ("Bordo direito","right"),("Bordo inferior","bottom"),
                               ("Bordo superior","top"),("Canto inf. esq.","bottom_left"),
                               ("Canto inf. dir.","bottom_right"),("Canto sup. esq.","top_left"),
                               ("Canto sup. dir.","top_right")):
                ttk.Button(placement,text=title,command=lambda e=edge:place_node(e)).pack(side="left",padx=3)
            def apply():
                try:
                    overrides={}
                    for key,val in entries.items():
                        if key in ("column_shape","position_reference_x","position_reference_y"):overrides[key]=val.get()
                        else:
                            num=float(val.get().strip().replace(",","."))
                            if not math.isfinite(num):raise CalculationError(f"Valor não finito em {key}.")
                            overrides[key]=num
                    check=ProjectData.from_dict(self.project_from_gui().to_dict())
                    for k,v in overrides.items():
                        if k=="sigma_adm_kpa":check.soil.sigma_adm_kpa=v
                        else:setattr(check.geometry,k,v)
                    validate_project(check)
                    self.node_geometry_overrides[node]=overrides
                    self.result=None;self.batch_result=None;self.batch_export_btn.configure(state="disabled")
                    redraw();sub.destroy()
                except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=sub)
            ttk.Button(sub,text="Guardar geometria do nó",command=apply).grid(row=r0+2,column=0,columnspan=2,pady=12)
        tv.bind("<Double-1>",edit_one)
        toolbar=ttk.Frame(dialog);toolbar.pack(fill="x",padx=12,pady=8)
        ttk.Button(toolbar,text="Editar nó",command=edit_one).pack(side="left")
        def apply_common():
            for node in tv.selection() or nodes:self.node_geometry_overrides[node]=asdict(base)
            redraw();self.batch_result=None;self.batch_export_btn.configure(state="disabled")
        ttk.Button(toolbar,text="Atribuir geometria geral aos selecionados",command=apply_common).pack(side="left",padx=6)
        def reset():
            for node in tv.selection() or nodes:self.node_geometry_overrides.pop(node,None)
            redraw();self.batch_result=None;self.batch_export_btn.configure(state="disabled")
        ttk.Button(toolbar,text="Remover personalização",command=reset).pack(side="left")
        ttk.Button(toolbar,text="Concluir",command=dialog.destroy).pack(side="right")

    def set_reaction_rows(self, rows: List[ReactionRow], source_name: str) -> None:
        self.reaction_rows = rows
        self.reaction_source_name = source_name
        nodes = sorted({row.node for row in rows}, key=lambda value: (not str(value).isdigit(), int(value) if str(value).isdigit() else str(value)))
        self.node_combo.configure(values=nodes)
        current = str(self.vars["reaction.selected_node"].get())
        if current not in nodes:
            self.vars["reaction.selected_node"].set(nodes[0] if nodes else "")
        self.reaction_source_var.set(f"{source_name} — {len(rows)} linhas, {len(nodes)} nós")
        self.refresh_reaction_tree()
        self.result = None
        self.batch_result = None
        self.batch_export_btn.configure(state="disabled")
        self.node_geometry_overrides={k:v for k,v in self.node_geometry_overrides.items() if k in nodes}
        self._schedule_site_plan()

    def clear_reaction_table(self) -> None:
        self.reaction_rows = []
        self.reaction_source_name = ""
        self.node_geometry_overrides.clear();self.batch_result=None;self.batch_export_btn.configure(state="disabled")
        self.node_combo.configure(values=[])
        self.vars["reaction.selected_node"].set("")
        self.reaction_source_var.set("Modo manual")
        if hasattr(self, "reaction_paste_text"):
            self.reaction_paste_text.delete("1.0", "end")
        self.refresh_reaction_tree()
        self.result = None
        self._schedule_site_plan()

    def _reaction_row_type(self, row: ReactionRow) -> str:
        try:
            if row.case in parse_case_spec(str(self.vars["reaction.sls_quasi_permanent_cases"].get())):
                return "ELS QP"
            if row.case in parse_case_spec(str(self.vars["reaction.sls_frequent_cases"].get())):
                return "ELS FREQ"
            if row.case in parse_case_spec(str(self.vars["reaction.sls_cases"].get())):
                return "ELS CAR"
            if GUI_EC7_MODES.get(str(self.vars["reaction.ec7_mode"].get()), str(self.vars["reaction.ec7_mode"].get())) in ("explicit_da1", "separate_c2"):
                in_c1 = row.case in parse_case_spec(str(self.vars["reaction.c1_cases"].get()))
                in_c2 = row.case in parse_case_spec(str(self.vars["reaction.c2_cases"].get()))
                if in_c1 and in_c2:
                    return "C1+C2 ?"
                return "C1" if in_c1 else "C2" if in_c2 else "ELU ?"
            return "ELU C1+C2*"
        except CalculationError:
            return "?"

    def refresh_reaction_tree(self) -> None:
        if not hasattr(self, "reaction_tree"):
            return
        for item in self.reaction_tree.get_children():
            self.reaction_tree.delete(item)
        selected = str(self.vars["reaction.selected_node"].get())
        for idx, row in enumerate(self.reaction_rows):
            if selected and row.node != selected:
                continue
            row_type = self._reaction_row_type(row)
            tag = "ELS" if row_type.startswith("ELS") else "C2" if row_type == "C2" else "C1"
            self.reaction_tree.insert(
                "", "end", iid=str(idx),
                values=("Sim" if row.active else "Não", row.node, row.case, row_type,
                        f"{row.FX:.3f}", f"{row.FY:.3f}", f"{row.FZ:.3f}",
                        f"{row.MX:.3f}", f"{row.MY:.3f}", f"{row.MZ:.3f}"),
                tags=(tag,),
            )

    def toggle_reaction_row(self, event: Any) -> None:
        item = self.reaction_tree.identify_row(event.y)
        if not item:
            return
        idx = int(item)
        if 0 <= idx < len(self.reaction_rows):
            self.reaction_rows[idx].active = not self.reaction_rows[idx].active
            self.refresh_reaction_tree()
            self.result = None

    def _build_layers_tab(self) -> None:
        f=self.tabs["layers"]
        ttk.Label(f,text="Introduza apenas camadas caracterizadas no estudo geotécnico. Deixe vazias as linhas para as quais não existem dados; o programa não deve assumir módulos de assentamento.",wraplength=670).grid(row=0,column=0,columnspan=5,sticky="w",padx=5,pady=8)
        for j,h in enumerate(("Descrição","Espessura [m]","M [MPa]")): ttk.Label(f,text=h,font=("Segoe UI",9,"bold")).grid(row=2,column=j,padx=5,pady=5)
        self.layers_frame=f
        for _ in range(2): self._add_layer_row()
        ttk.Button(f,text="Adicionar camada geotécnica",command=self._add_layer_row).grid(row=30,column=0,sticky="w",padx=5,pady=8)

    def _add_layer_row(self) -> None:
        idx=len(self.layer_rows)
        desc=tk.StringVar(value="")
        thick=tk.StringVar(value="")
        mod=tk.StringVar(value="")
        row=3+idx
        ttk.Entry(self.layers_frame,textvariable=desc,width=34).grid(row=row,column=0,padx=5,pady=3)
        ttk.Entry(self.layers_frame,textvariable=thick,width=15).grid(row=row,column=1,padx=5,pady=3)
        ttk.Entry(self.layers_frame,textvariable=mod,width=15).grid(row=row,column=2,padx=5,pady=3)
        self.layer_rows.append((desc,thick,mod))

    def _build_extended_tab(self) -> None:
        """Modelos complementares: cálculo geo global sem reutilizar STR isolado."""
        frm=self.tabs["extended"]
        frm.columnconfigure(1,weight=1)
        self._section(frm,"Modelos próprios — sapata dupla, corrida e sapata de núcleo",0,columns=4)
        self.ext_kind_var=tk.StringVar(value="combined")
        self.ext_kind_display=tk.StringVar(value="Sapata dupla")
        self.ext_kind_var.trace_add("write",lambda *_:self.ext_kind_display.set(
            {"combined":"Sapata dupla","strip":"Sapata corrida","core":"Sapata de núcleo"}.get(
                self.ext_kind_var.get(),"Tipo desconhecido")))
        ttk.Label(frm,textvariable=self.ext_kind_display,font=("Segoe UI",11,"bold")).grid(
                  row=1,column=0,sticky="w",padx=5)
        ttk.Button(frm,text="Carregar exemplo",command=self._extended_template).grid(
                  row=1,column=1,sticky="w",padx=5)
        ttk.Label(frm,text="A tipologia é selecionada no topo desta aba.",style="Sub.TLabel").grid(
                  row=2,column=0,columnspan=3,sticky="w",padx=5)
        self.ext_vars={}
        self.ext_frame={}
        fields=[('name','Designação','Fundação F1'),('B','B — dimensão X [m]','4.0'),('L','L — dimensão Y [m]','1.8'),('h','h — espessura [m]','0.6'),
                ('D','Profundidade D [m]','1.0'),('reference_height','Altura das reações [m] (automática = h)','0.6'),
                ('wall_x','Eixo X da parede (corrida) [m]','0'),('wall_y','Eixo Y da parede (corrida) [m]','0'),('wall_length','Comprimento físico da parede [m] (0 = L)','0'),('wall_thickness','Espessura da parede (corrida) [m]','0.25'),('global_node','Nó resultante do núcleo','1')]
        self.ext_field_widgets={}
        for ix,(key,label,default) in enumerate(fields,3):
            lab=ttk.Label(frm,text=label)
            lab.grid(row=ix,column=0,sticky="w",padx=5,pady=3)
            v=tk.StringVar(value=default);self.ext_vars[key]=v
            entry=ttk.Entry(frm,textvariable=v,width=22)
            entry.grid(row=ix,column=1,sticky="w",padx=5,pady=3)
            self.ext_field_widgets[key]=(lab,entry)
        self.ext_supports_label=ttk.Label(frm,text="Pilares: nó; x; y; bx; ly (retangular) OU nó; x; y; CIRC; diâmetro [m]. Núcleo: nós; x; y; bx; ly.",wraplength=470)
        self.ext_supports_label.grid(row=14,column=0,columnspan=2,sticky="w",padx=5,pady=(10,2))
        self.ext_editor_btn=ttk.Button(frm,text="Editar pilares…",command=self.edit_extended_supports)
        self.ext_editor_btn.grid(row=14,column=2,sticky="w",padx=5,pady=(10,2))
        self.ext_coord_btn=ttk.Button(frm,text="Posicionar pelo CSV de nós…",
                                     command=self.position_combined_from_node_coordinates)
        self.ext_coord_btn.grid(row=14,column=3,sticky="w",padx=5,pady=(10,2))
        self.ext_supports_text=tk.Text(frm,height=4,width=42,font=("Courier New",9),wrap="none")
        self.ext_supports_text.grid(row=15,column=0,columnspan=4,sticky="ew",padx=5)
        self.ext_walls_label=ttk.Label(frm,text="Paredes: x1; y1; x2; y2; espessura [m]; ID da reação por metro (opcional)")
        self.ext_walls_label.grid(row=16,column=0,columnspan=4,sticky="w",padx=5,pady=(10,2))
        self.ext_walls_text=tk.Text(frm,height=5,width=42,font=("Courier New",9),wrap="none")
        self.ext_walls_text.grid(row=17,column=0,columnspan=4,sticky="ew",padx=5)
        self.ext_line_label=ttk.Label(frm,text="Corrida — ações por metro: combinação; tipo; N; Hx; Hy; Mx; My; Mz   (ELU, ELS_C, ELS_F, ELS_QP)")
        self.ext_line_label.grid(row=18,column=0,columnspan=4,sticky="w",padx=5,pady=(10,2))
        self.ext_line_text=tk.Text(frm,height=5,width=42,font=("Courier New",9),wrap="none")
        self.ext_line_text.grid(row=19,column=0,columnspan=4,sticky="ew",padx=5)
        tools=ttk.Frame(frm)
        tools.grid(row=20,column=0,columnspan=4,sticky="w",padx=5,pady=(12,3))
        # O cálculo é executado exclusivamente pelo botão global Calcular.
        self.ext_linear_import_btn=ttk.Button(tools,text="Selecionar nós / traçar polilinha…",command=self.open_linear_plan_picker)
        self.ext_linear_import_btn.pack(side="left",padx=4)
        ttk.Button(tools,text="Implantação / excentricidade…",command=lambda:self._site_position_wall_base(self._active_registered_foundation())).pack(side="left",padx=4)
        self.ext_linear_summary_var=tk.StringVar(value="Importe as reações lineares na aba Ações; selecione os nós nesta aba.")
        ttk.Label(frm,textvariable=self.ext_linear_summary_var,style="Sub.TLabel",wraplength=890).grid(
            row=23,column=0,columnspan=4,sticky="w",padx=8,pady=(1,8))
        ttk.Button(tools,text="MEF da placa (experimental)…",
                   command=self.open_core_plate_fem).pack(side="left",padx=4)
        ttk.Button(tools,text="Ampliar planta",command=self._preview_extended_geometry).pack(side="left",padx=4)
        ttk.Button(tools,text="Atualizar cadastro",command=self._save_extended_registry_gui).pack(side="left",padx=4)
        self.ext_status_var=tk.StringVar(value="Introduza a geometria e use Calcular na barra inferior.")
        ttk.Label(frm,textvariable=self.ext_status_var,style="Sub.TLabel",wraplength=720).grid(
            row=21,column=0,columnspan=4,sticky="w",padx=5,pady=5)
        ttk.Label(frm,text="ÂMBITO: esta tipologia dispõe de avaliação global GEO/ELS e pré-análise. "
                          "O dimensionamento estrutural EC2 completo não está validado. As verificações e "
                          "advertências são apresentadas exclusivamente na aba Resultados.",
                  wraplength=940,foreground="#865300",justify="left").grid(
            row=22,column=0,columnspan=4,sticky="w",padx=5,pady=(5,12))
        # Planta dinâmica para todas as tipologias. Não é necessário abrir uma janela auxiliar.
        ttk.Label(frm,text="PLANTA DINÂMICA · Centro da fundação (0,0)",
                  font=("Segoe UI",11,"bold")).grid(row=2,column=2,columnspan=2,sticky="w",padx=5,pady=(0,4))
        self.ext_canvas=tk.Canvas(frm,width=360,height=270,bg="#f8fbfe",highlightthickness=1,
                                  highlightbackground="#c5d6e3")
        self.ext_canvas.grid(row=3,column=2,columnspan=2,rowspan=11,sticky="nsew",padx=5,pady=(0,6))
        self._ext_preview_zoom=1.0
        self._ext_preview_pan=(0.0,0.0)
        self._ext_preview_drag=None
        self.ext_canvas.bind('<MouseWheel>',lambda e:self._extended_preview_zoom(1.2 if e.delta>0 else 1/1.2))
        self.ext_canvas.bind('<Button-4>',lambda e:self._extended_preview_zoom(1.2))
        self.ext_canvas.bind('<Button-5>',lambda e:self._extended_preview_zoom(1/1.2))
        self.ext_canvas.bind('<ButtonPress-1>',self._extended_preview_pan_start)
        self.ext_canvas.bind('<B1-Motion>',self._extended_preview_pan_move)
        preview_tools=ttk.Frame(frm)
        preview_tools.grid(row=1,column=2,columnspan=2,sticky='e',padx=5)
        for title,command in (('−',lambda:self._extended_preview_zoom(1/1.4)),
                              ('+',lambda:self._extended_preview_zoom(1.4)),
                              ('Enquadrar',self._reset_extended_preview)):
            ttk.Button(preview_tools,text=title,command=command,width=10 if title=='Enquadrar' else 3).pack(side='left',padx=2)
        self.ext_preview_note=tk.StringVar(value="")
        ttk.Label(frm,textvariable=self.ext_preview_note,style="Sub.TLabel",wraplength=530).grid(
                  row=24,column=2,columnspan=2,sticky="w",padx=5,pady=(0,12))
        self._ext_preview_job=None
        for var in (self.ext_kind_var,*self.ext_vars.values()):
            var.trace_add("write",lambda *_:self._schedule_extended_preview())
        for area in (self.ext_supports_text,self.ext_walls_text,self.ext_line_text):
            area.bind("<KeyRelease>",lambda event:self._schedule_extended_preview())
            area.bind("<<Paste>>",lambda event:self.root.after(80,self._schedule_extended_preview))
        self.ext_canvas.bind("<Configure>",lambda event:self._schedule_extended_preview())
        self._schedule_extended_preview()
        self._apply_extended_typology_visibility()

    def _apply_extended_typology_visibility(self) -> None:
        """Mostra apenas entradas relevantes; dados ocultos são preservados no projeto."""
        if not hasattr(self,"ext_field_widgets"):return
        kind=self.ext_kind_var.get()
        mapped_strip=(kind=='strip' and bool(self.ext_core_line_cases))
        visible={
            'combined':{'wall_x':False,'wall_y':False,'wall_length':False,'wall_thickness':False,'global_node':False},
            'strip':{'wall_x':not mapped_strip,'wall_y':not mapped_strip,'wall_length':not mapped_strip,'wall_thickness':not mapped_strip,'global_node':False},
            'core':{'wall_x':False,'wall_y':False,'wall_length':False,'wall_thickness':False,'global_node':True},
        }.get(kind,{})
        for key,on in visible.items():
            for widget in self.ext_field_widgets[key]:
                widget.grid() if on else widget.grid_remove()
        groups=((self.ext_supports_label,self.ext_supports_text,self.ext_editor_btn,kind!='strip'),
                (self.ext_walls_label,self.ext_walls_text,None,kind=='core' or bool(self.ext_core_line_cases)),
                (self.ext_line_label,self.ext_line_text,None,kind=='strip'))
        for label,txt,button,on in groups:
            for widget in (label,txt,button):
                if widget is not None:widget.grid() if on else widget.grid_remove()
        self.ext_coord_btn.grid() if kind=='combined' else self.ext_coord_btn.grid_remove()
        if hasattr(self,"ext_linear_import_btn"):
            self.ext_linear_import_btn.pack(side="left",padx=4)
        if kind=='core':
            self.ext_supports_label.configure(text="Nós de reação do núcleo (opcional com resultante global): nó; x; y; bx; ly [m]")
            self.ext_editor_btn.configure(text="Editar nós…")
        else:
            self.ext_supports_label.configure(text="Pilares: nó; x; y; bx; ly (retangular), nó; x; y; CIRC; diâmetro (circular) [m]")
            self.ext_editor_btn.configure(text="Editar pilares…")

    def edit_extended_supports(self) -> None:
        """Editor guiado, preservando também o formato de texto compatível."""
        try:
            current=extended.parse_supports(self.ext_supports_text.get("1.0","end"))
        except Exception as exc:
            messagebox.showerror(APP_NAME,f"Corrija os dados antes de abrir o editor:\n{exc}")
            return
        dlg=tk.Toplevel(self.root)
        dlg.title("Editar pilares / nós — secções retangulares e circulares")
        dlg.geometry("830x510")
        dlg.minsize(680,440)
        dlg.transient(self.root);dlg.grab_set()
        shell=ttk.Frame(dlg,padding=14)
        shell.pack(fill="both",expand=True)
        ttk.Label(shell,text="PILARES E COORDENADAS",font=("Segoe UI",12,"bold")).pack(anchor="w")
        ttk.Label(shell,text="Coordenadas do centro medidas desde o centro geométrico da sapata; dimensões em metros.",style="Sub.TLabel").pack(anchor="w",pady=(0,10))
        columns=("node","shape","x","y","bx","ly")
        tree=ttk.Treeview(shell,columns=columns,show="headings",height=8,selectmode="browse")
        for key,title,width in zip(columns,("Nó","Secção","X (m)","Y (m)","bx / Ø (m)","ly (m)"),(105,145,110,110,120,110)):
            tree.heading(key,text=title);tree.column(key,width=width,anchor="center")
        tree.pack(fill="both",expand=True)
        rows=list(current)
        def draw():
            tree.delete(*tree.get_children())
            for i,z in enumerate(rows):
                tree.insert("","end",iid=str(i),values=(z.node,"Circular" if z.shape=='circular' else "Retangular",
                               f"{z.x:g}",f"{z.y:g}",f"{z.bx:g}","—" if z.shape=='circular' else f"{z.ly:g}"))
        draw()
        form=ttk.LabelFrame(shell,text="Adicionar ou editar secção",padding=9)
        form.pack(fill="x",pady=(10,7))
        fields={}
        defaults=(("node","Nó",""),("shape","Secção","Retangular"),("x","X","0"),
                  ("y","Y","0"),("bx","bx / Ø","0.30"),("ly","ly","0.30"))
        for idx,(key,title,value) in enumerate(defaults):
            ttk.Label(form,text=title).grid(row=0,column=idx,sticky="w",padx=4)
            var=tk.StringVar(value=value);fields[key]=var
            if key=='shape':
                widget=ttk.Combobox(form,textvariable=var,values=("Retangular","Circular"),state="readonly",width=13)
            else:widget=ttk.Entry(form,textvariable=var,width=11)
            widget.grid(row=1,column=idx,sticky="ew",padx=4,pady=(4,2))
            form.columnconfigure(idx,weight=1)
            if key=='ly':height_entry=widget
        def adjust_shape(*_):
            if fields['shape'].get()=='Circular':height_entry.configure(state="disabled")
            else:height_entry.configure(state="normal")
        fields['shape'].trace_add('write',adjust_shape)
        def choose(_=None):
            sel=tree.selection()
            if not sel:return
            z=rows[int(sel[0])]
            for key,val in (("node",z.node),("shape","Circular" if z.shape=='circular' else "Retangular"),
                            ("x",z.x),("y",z.y),("bx",z.bx),("ly",z.ly)):
                fields[key].set(str(val))
        tree.bind("<<TreeviewSelect>>",choose)
        def make():
            node=fields['node'].get().strip()
            if not node:raise ValueError("Indique o número ou nome do nó.")
            x=extended._finite(fields['x'].get(),'X') if hasattr(extended,'_finite') else float(fields['x'].get().replace(',','.'))
            y=float(fields['y'].get().replace(',','.'))
            bx=float(fields['bx'].get().replace(',','.'))
            circular=fields['shape'].get()=='Circular'
            ly=bx if circular else float(fields['ly'].get().replace(',','.'))
            if not all(math.isfinite(v) for v in (x,y,bx,ly)) or bx<=0 or ly<=0:
                raise ValueError("Dimensões e coordenadas devem ser finitas; bx, ly e Ø positivos.")
            return extended.ColumnSupport(node,x,y,bx,ly,'circular' if circular else 'rectangular')
        def apply():
            try:
                z=make();selected=tree.selection()
                idx=int(selected[0]) if selected else None
                if any(item.node==z.node and i!=idx for i,item in enumerate(rows)):
                    raise ValueError(f"O nó {z.node} já existe nesta fundação.")
                if idx is None:rows.append(z)
                else:rows[idx]=z
                draw()
            except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=dlg)
        def delete():
            selected=tree.selection()
            if selected:
                rows.pop(int(selected[0]));draw()
        actions=ttk.Frame(shell)
        actions.pack(fill="x",pady=(2,8))
        ttk.Button(actions,text="Adicionar / atualizar",style="Accent.TButton",command=apply).pack(side="left",padx=3)
        ttk.Button(actions,text="Eliminar selecionado",command=delete).pack(side="left",padx=3)
        def save():
            if self.ext_kind_var.get()=='combined' and len(rows)!=2:
                messagebox.showwarning(APP_NAME,"Uma sapata dupla deve ter exatamente dois pilares.",parent=dlg)
                return
            self.ext_supports_text.delete('1.0','end')
            self.ext_supports_text.insert('1.0','\n'.join(format_support(z) for z in rows))
            self._schedule_extended_preview()
            dlg.destroy()
        ttk.Button(actions,text="Aplicar ao projeto",command=save).pack(side="right",padx=3)
        ttk.Button(actions,text="Cancelar",command=dlg.destroy).pack(side="right",padx=3)
        dlg.protocol('WM_DELETE_WINDOW',dlg.destroy)

    def import_linear_actions_gui(self) -> None:
        """Ações: importa e guarda catálogo kN/m de forma INDEPENDENTE da tipologia."""
        path=filedialog.askopenfilename(parent=self.root,title='Importar reações lineares (kN/m)',
                       filetypes=[('CSV ou Excel','*.csv *.xlsx'),('CSV','*.csv'),('Excel','*.xlsx')])
        if not path:return
        try:
            catalog=load_linear_reactions(path)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root);return
        if self.ext_core_line_cases:
            if not messagebox.askyesno(APP_NAME,
                'Já há reações por metro associadas à geometria atual. Importar outro ficheiro'
                ' eliminará essa associação; será necessário selecionar os nós novamente. Continuar?',parent=self.root):return
            self.ext_core_line_cases={}
            self.ext_allow_split_segments=False
            self.linear_selected_paths=[]
            self.ext_walls_text.delete('1.0','end')
        self.linear_actions_catalog=catalog
        self.extended_result=None
        self._extended_inputs_snapshot=None
        self._refresh_linear_actions_status()
        messagebox.showinfo(APP_NAME,
            f'Reações por metro importadas na aba Ações.\n'
            f'{len(catalog.eligible)} IDs utilizáveis · {len(catalog.all_cases)} combinações · '
            f'{len(catalog.skipped)} IDs com dados incompletos.\n\n'
            'Agora classifique ELS característica/frequente/quase permanente e ELU, '
            'e na aba Fundações selecione os nós e trace as paredes.',parent=self.root)

    def _refresh_linear_actions_status(self) -> None:
        catalog=self.linear_actions_catalog
        label=(f'Linear: {catalog.source} · {len(catalog.eligible)} IDs válidos · '
               f'{len(catalog.all_cases)} combinações · {len(catalog.skipped)} excluídos'
               if catalog else 'Reações lineares: não importadas')
        if hasattr(self,'linear_actions_status'):self.linear_actions_status.set(label)

    def show_linear_actions_gui(self) -> None:
        """Consulta dos dados brutos, sem converter kN/m em forças nodais."""
        catalog=self.linear_actions_catalog
        if catalog is None:
            messagebox.showinfo(APP_NAME,'Importe primeiro as reações lineares na aba Ações.',parent=self.root);return
        dlg=tk.Toplevel(self.root);dlg.title('Reações lineares importadas — por metro')
        dlg.geometry('950x580');dlg.transient(self.root)
        box=ttk.Frame(dlg,padding=12);box.pack(fill='both',expand=True)
        hdr=ttk.Frame(box);hdr.pack(fill='x')
        ttk.Label(hdr,text='Nó / ID:').pack(side='left')
        chosen=tk.StringVar(value='TODOS')
        combo=ttk.Combobox(hdr,textvariable=chosen,state='readonly',width=15,
            values=['TODOS']+sorted(catalog.eligible,key=lambda n:(not n.isdigit(),int(n) if n.isdigit() else n)))
        combo.pack(side='left',padx=8)
        summary=tk.StringVar();ttk.Label(hdr,textvariable=summary,style='Sub.TLabel').pack(side='left',padx=8)
        cols=('node','case','fx','fy','fz','mx','my','mz')
        frame=ttk.Frame(box);frame.pack(fill='both',expand=True,pady=10)
        tree=ttk.Treeview(frame,columns=cols,show='headings')
        for col,label,width in zip(cols,('ID','Caso','FX kN/m','FY kN/m','FZ kN/m','MX kNm/m','MY kNm/m','MZ kNm/m'),(86,68,105,105,105,115,115,115)):
            tree.heading(col,text=label);tree.column(col,width=width,anchor='center')
        tree.pack(side='left',fill='both',expand=True)
        scroll=ttk.Scrollbar(frame,orient='vertical',command=tree.yview);scroll.pack(side='right',fill='y')
        tree.configure(yscrollcommand=scroll.set)
        def refresh(*_):
            tree.delete(*tree.get_children());node=chosen.get()
            rows=catalog.rows if node=='TODOS' else catalog.by_node.get(node,[])
            for r in rows[:1000]:
                tree.insert('','end',values=(r.node,r.case,*[f'{getattr(r,n):.3f}' for n in ('FX','FY','FZ','MX','MY','MZ')]))
            summary.set(f'{len(rows)} registos' + (' (primeiros 1000 apresentados)' if len(rows)>1000 else '') +
                        f' · {len(catalog.skipped)} IDs rejeitados')
        combo.bind('<<ComboboxSelected>>',refresh);refresh()
        ttk.Button(box,text='Fechar',command=dlg.destroy).pack(anchor='e')

    def open_linear_plan_picker(self) -> None:
        """Fundações: polilinhas desenhadas a partir de nós com ações importadas em Ações."""
        kind=self.ext_kind_var.get()
        if kind not in ('core','strip'):
            messagebox.showwarning(APP_NAME,'Esta ferramenta aplica-se a sapatas corridas ou de núcleo.',parent=self.root);return
        if not self.linear_actions_catalog:
            messagebox.showwarning(APP_NAME,'Importe primeiro as reações lineares na aba Ações.',parent=self.root);return
        if not self.node_coordinates:
            messagebox.showwarning(APP_NAME,'Importe primeiro as coordenadas dos nós na aba Ações.',parent=self.root);return
        def classifications():
            return (str(self.vars['reaction.sls_cases'].get()),
                    str(self.vars['reaction.sls_frequent_cases'].get()),
                    str(self.vars['reaction.sls_quasi_permanent_cases'].get()),
                    self.linear_elu_cases_var.get())
        def commit(walls, actions, paths, origin, dimensions, lengths, types):
            self.ext_frame={}
            self.ext_walls_text.delete('1.0','end')
            self.ext_walls_text.insert('1.0','\n'.join(
                f'{w.x1:.9f}; {w.y1:.9f}; {w.x2:.9f}; {w.y2:.9f}; {w.thickness:.6f}; {w.source_id}' for w in walls))
            self.ext_core_line_cases=actions
            self.ext_allow_split_segments=True
            self.ext_line_source_id=""
            self.linear_selected_paths=[dict(p) for p in paths]
            self.ext_line_text.delete('1.0','end')
            self.ext_supports_text.delete('1.0','end')
            self.ext_vars['global_node'].set('')
            self.ext_vars['B'].set(f'{dimensions[0]:.3f}')
            self.ext_vars['L'].set(f'{dimensions[1]:.3f}')
            self.extended_result=None;self._extended_inputs_snapshot=None
            self._apply_extended_typology_visibility()
            self._reset_extended_preview()
            self._save_extended_in_registry(nodes=sorted({n for path in paths for n in path['nodes']}),paths=paths)
            self.ext_linear_summary_var.set(
                f'{len(actions)} IDs associados · {len(walls)} parcelas geométricas · '
                f'{len(types)} combinações classificadas (ELU/ELS) · XY local referido ao centro '
                f'({origin[0]:.3f}, {origin[1]:.3f}) · Confirmar pilares e limites físicos.')
            self.ext_status_var.set('Ações e geometria confirmadas; verifique os dados e depois execute Calcular.')
        def single_commit(node,rows,types):
            self.ext_frame={}
            self.ext_core_line_cases={};self.ext_allow_split_segments=False
            self.ext_line_source_id=str(node)
            self.linear_selected_paths=[]
            self.ext_walls_text.delete('1.0','end');self.ext_supports_text.delete('1.0','end')
            self.ext_line_text.delete('1.0','end')
            self.ext_line_text.insert('1.0','\n'.join(
                f'{r.case}; {r.kind}; {r.N_per_m:.9f}; {r.Hx_per_m:.9f}; {r.Hy_per_m:.9f}; '
                f'{r.Mx_per_m:.9f}; {r.My_per_m:.9f}; {r.Mz_per_m:.9f}' for r in rows))
            self.ext_vars['wall_x'].set('0')
            self.ext_vars['global_node'].set('')
            self.extended_result=None;self._extended_inputs_snapshot=None
            self._apply_extended_typology_visibility();self._reset_extended_preview()
            self._save_extended_in_registry(nodes=[str(node)],paths=[])
            self.ext_linear_summary_var.set(
                f'Sapata corrida com ID {node}: {len(rows)} combinações; ações por metro '
                f'aplicadas uniformemente no comprimento L={self.ext_vars["L"].get()} m. '
                'Hipótese geométrica confirmada pelo utilizador; verificar planta e cargas pontuais.')
        try:
            LinearPlanPicker(self.root,self.linear_actions_catalog,self.node_coordinates,kind,
                  classifications=classifications,on_apply=commit,on_single=single_commit,
                  initial_paths=self.linear_selected_paths,
                  width_m=float(self.ext_vars['B'].get().replace(',','.')),
                  length_m=float(self.ext_vars['L'].get().replace(',','.')),
                  wall_thickness=float(self.ext_vars['wall_thickness'].get().replace(',','.')),
                  compression_positive=(self.vars['reaction.fz_compression_sign'].get()=='Compressão positiva'),
                  invert_transverse=bool(self.vars['reaction.invert_transverse_and_moments'].get()))
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def import_linear_reactions_gui(self) -> None:
        """Assistente único: selecionar IDs, confirmar casos e geometria, aplicar."""
        path=filedialog.askopenfilename(parent=self.root,title='Importar reações por metro',
                 filetypes=[('Reações por metro','*.csv *.xlsx'),('CSV','*.csv'),('Excel','*.xlsx')])
        if not path:
            return
        try:
            catalog=load_linear_reactions(path)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        if not catalog.eligible:
            messagebox.showerror(APP_NAME,'Não existem IDs com todas as combinações válidas.');return
        def commit(out: ImportResult) -> None:
            # Transação: o projeto só muda após validação completa no assistente.
            if out.foundation_name:
                self.ext_vars['name'].set(out.foundation_name)
            self.ext_kind_var.set(out.kind)
            self._apply_extended_typology_visibility()
            multi_segment=(out.kind=='core' or len(out.ids)>1)
            if multi_segment:
                self.ext_walls_text.delete('1.0','end')
                self.ext_walls_text.insert('1.0',out.wall_lines)
                self.ext_core_line_cases=out.converted
                self._apply_extended_typology_visibility()
                self.ext_vars['global_node'].set('')
                self.ext_supports_text.delete('1.0','end')
                self.ext_line_text.delete('1.0','end')
            else:
                self.ext_line_text.delete('1.0','end')
                self.ext_line_text.insert('1.0',out.line_text)
                self.ext_core_line_cases={}
                self.ext_walls_text.delete('1.0','end')
            self.extended_result=None
            self._extended_inputs_snapshot=None
            self._schedule_extended_preview()
            self.ext_status_var.set(
                f'Importação aplicada: {len(out.ids)} ID(s) · {len(catalog.all_cases)} combinações · '
                f'{len(catalog.skipped)} excluídos. Confirme a implantação B/L e execute Calcular.')
            self.ext_linear_summary_var.set(
                f'Fonte: {catalog.source}  |  IDs: {", ".join(out.ids[:8])}'
                f'{" …" if len(out.ids)>8 else ""}  |  {len(catalog.all_cases)} combinações  |  '
                f'{len(catalog.skipped)} excluídos')
        named_foundations=self.foundation_registry
        info_file=find_adjacent_foundation_info(path)
        if info_file:
            try:
                info_rows=load_foundation_info(info_file)
                if not any(e.get('kind') in ('strip','core') for e in named_foundations):
                    named_foundations=info_rows
                else:
                    hints={e['name']:e for e in info_rows}
                    named_foundations=[dict(e,**({'hint':hints[e['name']]['hint']} if e['name'] in hints else {}))
                                       for e in named_foundations]
            except (OSError,ValueError) as exc:
                messagebox.showwarning(APP_NAME,f'INFO_SAPATAS não lido: {exc}')
        self._linear_import_wizard=LinearImportWizard(self.root,catalog,self.node_coordinates,
                           self.ext_kind_var.get(),str(self.vars['reaction.sls_cases'].get()),
                           self.ext_walls_text.get('1.0','end'),commit,
                           project_foundations=named_foundations)

    def _extended_template(self)->None:
        self._load_extended_config(extended.reference_examples()[self.ext_kind_var.get()])

    def _load_extended_config(self,config:extended.ExtendedProject)->None:
        self.ext_kind_var.set(config.kind)
        self.ext_frame=dict(config.frame)
        self._apply_extended_typology_visibility()
        for key,v in self.ext_vars.items():
            v.set(str(getattr(config,key)))
        def fill(w,text):
            w.delete('1.0','end');w.insert('1.0',text)
        fill(self.ext_supports_text,'\n'.join(format_support(s) for s in config.supports))
        fill(self.ext_walls_text,'\n'.join(f'{w.x1}; {w.y1}; {w.x2}; {w.y2}; {w.thickness}' + (f'; {w.source_id}' if w.source_id else '') for w in config.walls))
        self.ext_core_line_cases={str(n):list(rows) for n,rows in config.core_line_cases.items()}
        self.ext_allow_split_segments=bool(config.allow_split_segments)
        self.ext_line_source_id=str(config.line_source_id)
        if hasattr(self,'ext_linear_summary_var'):
            if config.kind in ('core','strip') and config.core_line_cases:
                self.ext_linear_summary_var.set(
                    f'Reações por metro do projeto: {len(config.core_line_cases)} ID(s) de núcleo · '
                    f'{len({c.case for rr in config.core_line_cases.values() for c in rr})} combinações')
            elif config.kind=='strip' and config.line_cases:
                self.ext_linear_summary_var.set(
                    f'Reações por metro do projeto: {len(config.line_cases)} combinações · '
                    'ID da origem: consultar ficheiro de reações')
            else:
                self.ext_linear_summary_var.set('Sem reações aplicadas · Importe na aba Ações e trace a polilinha aqui')
        fill(self.ext_line_text,'\n'.join(f'{c.case}; {c.kind}; {c.N_per_m}; {c.Hx_per_m}; {c.Hy_per_m}; {c.Mx_per_m}; {c.My_per_m}; {c.Mz_per_m}' for c in config.line_cases))
        self._apply_extended_typology_visibility()
        self._reset_extended_preview()

    def _save_extended_registry_gui(self) -> None:
        try:
            self._save_extended_in_registry()
        except (ValueError,CalculationError,extended.ExtendedInputError) as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _save_extended_in_registry(self, *,nodes=None,paths=None) -> None:
        """Cadastro e editor utilizam uma única configuração de fundação.

        Uma nova seleção linear cria um registo; selecionar um registo já existente
        e alterar a geometria actualiza-o, mantendo os dados calculados apenas
        quando a configuração não mudou (caso contrário invalida-se o cálculo).
        """
        config=self._extended_config_from_gui()
        name=config.name.strip()
        if not name and nodes:
            first=str(next(iter(nodes)))
            name=f'{"SPC" if config.kind=="strip" else "SNC"}_{first}'
            config.name=name
            self.ext_vars['name'].set(name)
        if not name:
            raise ValueError('Indique o nome da fundação antes de associar as reações.')
        existing=next((e for e in self.foundation_registry if e['name'].casefold()==name.casefold()),None)
        if existing is not None and existing['kind']!=config.kind:
            raise ValueError(f'A designação {name} já pertence a uma fundação de outro tipo.')
        if nodes is None:
            nodes=[str(v) for v in existing['nodes']] if existing else []
            if not nodes and config.core_line_cases:
                nodes=list(config.core_line_cases)
            if not nodes and config.line_source_id:
                nodes=[config.line_source_id]
            if not nodes:
                raise ValueError('Selecione primeiro os nós na planta da aba Fundações.')
        nodes=list(dict.fromkeys(str(n).strip() for n in nodes if str(n).strip()))
        if not nodes:
            raise ValueError('São necessários IDs de nós válidos.')
        if paths is None and existing and not config.frame and existing.get('extended',{}).get('walls',[])!=config.to_dict()['walls']:
            # A edição manual dos troços substitui a polilinha importada.
            paths=[]
        paths=([{'nodes':list(v['nodes']),'closed':bool(v.get('closed',False))}
               for v in paths] if paths is not None else
               [dict(v) for v in (existing or {}).get('linear_paths',self.linear_selected_paths)])
        record={'name':name,'kind':config.kind,'nodes':nodes,
                'extended':config.to_dict(),'linear_paths':paths}
        if existing is not None and 'confirmed_point_supports' in existing:
            record['confirmed_point_supports']=copy.deepcopy(existing['confirmed_point_supports'])
        if existing is not None and existing.get('wall_axis_eccentricity'):
            # Preservar a confirmação durante a edição; se o eixo físico for
            # alterado, a auditoria detecta e mostra a confirmação desactualizada.
            record['wall_axis_eccentricity']=dict(existing['wall_axis_eccentricity'])
        if existing is not None:
            if existing.get('extended')==record['extended'] and existing.get('nodes')==nodes:
                if 'calculation' in existing:record['calculation']=existing['calculation']
            index=self.foundation_registry.index(existing)
            updated=self.foundation_registry[:]
            updated[index]=record
        else:
            updated=self.foundation_registry+[record]
        self.foundation_registry=validate_foundation_registry(updated)
        self.linear_selected_paths=[dict(v) for v in paths]
        self.extended_result=None;self._extended_inputs_snapshot=None
        self._refresh_foundation_registry();self._schedule_site_plan()
        self.status_var.set(f'{name}: geometria e ações associadas ao cadastro. Guarde o projeto (Ctrl+S).')

    def _extended_config_from_gui(self)->extended.ExtendedProject:
        automatic=getattr(self,'_action_reference_policy','registered')=='footing_top'
        kwargs={k:(v.get().strip() if k in ('name','global_node') else float(v.get().strip().replace(',','.'))) for k,v in self.ext_vars.items() if not (automatic and k=='reference_height')}
        if automatic:kwargs['reference_height']=kwargs['h']
        obj=extended.ExtendedProject(kind=self.ext_kind_var.get(),frame=dict(self.ext_frame) if self.ext_kind_var.get() in ("strip","core") else {},**kwargs)
        obj.supports=extended.parse_supports(self.ext_supports_text.get('1.0','end'))
        obj.walls=extended.parse_walls(self.ext_walls_text.get('1.0','end'))
        obj.line_cases=extended.parse_line_cases(self.ext_line_text.get('1.0','end'))
        obj.core_line_cases={str(n):list(rows) for n,rows in self.ext_core_line_cases.items()} if obj.kind in ('core','strip') else {}
        obj.allow_split_segments=bool(self.ext_allow_split_segments and obj.core_line_cases)
        obj.line_source_id=self.ext_line_source_id if obj.kind=='strip' and obj.line_cases else ''
        return obj

    def _reset_extended_preview(self) -> None:
        self._ext_preview_zoom=1.0
        self._ext_preview_pan=(0.0,0.0)
        self._schedule_extended_preview()

    def _extended_preview_zoom(self, factor:float) -> None:
        self._ext_preview_zoom=max(1.0,min(70.0,self._ext_preview_zoom*factor))
        if self._ext_preview_zoom<=1.0:
            self._ext_preview_pan=(0.0,0.0)
        self._schedule_extended_preview()

    def _extended_preview_pan_start(self,event) -> None:
        self._ext_preview_drag=(event.x,event.y,*self._ext_preview_pan)

    def _extended_preview_pan_move(self,event) -> None:
        if self._ext_preview_drag is not None:
            sx,sy,ox,oy=self._ext_preview_drag
            self._ext_preview_pan=(ox+event.x-sx,oy+event.y-sy)
            self._schedule_extended_preview()

    def _schedule_extended_preview(self) -> None:
        if not hasattr(self,"ext_canvas"):
            return
        old = getattr(self,"_ext_preview_job",None)
        if old is not None:
            self.root.after_cancel(old)
        self._ext_preview_job = self.root.after(160, self._draw_extended_preview)

    def _draw_extended_preview(self) -> None:
        self._ext_preview_job=None
        c=self.ext_canvas
        c.delete("all")
        W=max(340,c.winfo_width())
        H=max(260,c.winfo_height())
        try:
            kind=self.ext_kind_var.get()
            def numeric(key):
                return float(self.ext_vars[key].get().strip().replace(",","."))
            B=numeric("B");L=numeric("L")
            if not (math.isfinite(B) and math.isfinite(L) and 0<B<1e5 and 0<L<1e5):
                raise ValueError("Indique dimensões B e L positivas e finitas.")
            scale=min((W-55)/B,(H-90)/L)*self._ext_preview_zoom
            cx=W/2+self._ext_preview_pan[0];cy=H/2+10+self._ext_preview_pan[1]
            def X(x):return cx+x*scale
            def Y(y):return cy-y*scale
            c.create_rectangle(X(-B/2),Y(L/2),X(B/2),Y(-L/2),fill="#e2edf4",outline="#204760",width=3)
            c.create_line(X(-B/2)-15,cy,X(B/2)+15,cy,fill="#88a5bd",dash=(4,3),width=1)
            c.create_line(cx,Y(-L/2)+15,cx,Y(L/2)-15,fill="#88a5bd",dash=(4,3),width=1)
            c.create_oval(cx-4,cy-4,cx+4,cy+4,fill="#165d8e",outline="")
            c.create_text(W-22,cy-13,text="+X",fill="#165d8e",font=("Segoe UI",10,"bold"))
            c.create_text(cx+20,28,text="+Y",fill="#165d8e",font=("Segoe UI",10,"bold"))
            c.create_rectangle(0,0,W,29,fill="#f8fbfe",outline="")
            c.create_text(W/2,14,text=f"B (X): {B:.2f} m  |  L (Y): {L:.2f} m  |  Zoom: {self._ext_preview_zoom:.1f}×",fill="#23435a",font=("Segoe UI",10,"bold"))
            bounds=[]
            if kind=="combined":
                supports=extended.parse_supports(self.ext_supports_text.get("1.0","end"))
                for p in supports:
                    left,right=X(p.x-p.bx/2),X(p.x+p.bx/2)
                    top,bottom=Y(p.y+p.ly/2),Y(p.y-p.ly/2)
                    if p.shape=='circular':
                        c.create_oval(left,top,right,bottom,fill="#427b9e",outline="#073752",width=2)
                    else:
                        c.create_rectangle(left,top,right,bottom,fill="#427b9e",outline="#073752",width=2)
                    c.create_text(X(p.x),Y(p.y),text=str(p.node),font=("Segoe UI",10,"bold"),fill="white")
                    bounds.append(-B/2-1e-8<=p.x-p.bx/2 and p.x+p.bx/2<=B/2+1e-8 and -L/2-1e-8<=p.y-p.ly/2 and p.y+p.ly/2<=L/2+1e-8)
                if len(supports)!=2:
                    raise ValueError("Na sapata dupla, introduza dois pilares: nó; x; y; bx; ly.")
                detail="Dupla: 2 pilares independentes · eixos de reação posicionados em X/Y."
            elif kind in ("strip", "core"):
                walls=extended.parse_walls(self.ext_walls_text.get("1.0","end"))
                supports=extended.parse_supports(self.ext_supports_text.get("1.0","end")) if kind=="core" else []
                if walls:
                    # Uma corrida importada por polilinha NÃO é uma parede fictícia
                    # vertical de comprimento L. Representar sempre os troços reais.
                    # Mesma representação cadastral da aba Fundações quando
                    # uma polilinha antiga contém uma translação global face
                    # aos IDs importados. NÃO altera os dados de cálculo.
                    current_name=str(self.ext_vars['name'].get()).strip()
                    matching=next((entry for entry in self.foundation_registry
                                   if entry.get('name')==current_name and entry.get('kind')==kind),None)
                    context=None
                    if matching and matching.get('extended',{}).get('walls'):
                        context=matching
                    elif self.linear_selected_paths:
                        context={'kind':kind,
                                 'nodes':[n for path in self.linear_selected_paths for n in path['nodes']],
                                 'linear_paths':self.linear_selected_paths,
                                 'extended':{'walls':[w.__dict__ for w in walls]}}
                    # A parede física é SEMPRE a geometria guardada. Os pontos
                    # azuis representam os IDs fonte e NÃO são centro obrigatório
                    # da parede. Nunca recentrar uma parede excêntrica.
                    draw_wall_network(c,walls,lambda x,y:(X(x),Y(y)),
                                      fill="#316b87",outline="#17435a")
                    audit=(physical_wall_eccentricity(context,self.node_coordinates,walls)
                           if context and self.node_coordinates else None)
                    if audit and audit.get('connector'):
                        (nx,ny),(wx,wy),_ = audit['connector']
                        c.create_line(X(nx),Y(ny),X(wx),Y(wy),
                                      dash=(3,3),fill='#b57429',width=2,
                                      tags=('wall-eccentricity-preview',))
                        desc=('confirmada' if audit['confirmed'] else 'por validar')
                        c.create_text(cx,cy+25,
                            text=f"Parede excêntrica {audit['distance_m']:.3f} m ({desc}) — geometria física preservada",
                            fill='#80501a',font=('Segoe UI',9),
                            tags=('physical-wall-eccentricity-preview',))
                    elif audit and audit['status']=='stale':
                        c.create_text(cx,cy+25,text='Confirmação de excentricidade desactualizada',
                                      fill='#ae4937',tags=('stale-wall-eccentricity-preview',))
                    xmin,ymin,xmax,ymax=wall_network_bounds(walls)
                    bounds.append(xmin>=-B/2-1e-8 and xmax<=B/2+1e-8 and
                                  ymin>=-L/2-1e-8 and ymax<=L/2+1e-8)
                    detail=f"{'Corrida' if kind=='strip' else 'Núcleo'}: {len(walls)} segmentos reais (podem ser oblíquos) · espessura perpendicular ao eixo."
                elif kind=="strip":
                    axis=numeric("wall_x"); yc=numeric("wall_y");thick=numeric("wall_thickness")
                    length=numeric("wall_length") or L
                    if not (0<thick<=B and length>0):raise ValueError("Espessura/comprimento de parede inválidos.")
                    c.create_rectangle(X(axis-thick/2),Y(yc+length/2),X(axis+thick/2),Y(yc-length/2),fill="#5a8195",outline="#17435a",width=2)
                    bounds.append(-B/2-1e-8<=axis-thick/2 and axis+thick/2<=B/2+1e-8
                                  and -L/2-1e-8<=yc-length/2 and yc+length/2<=L/2+1e-8)
                    detail=f"Corrida: t={thick:.3f} m · comprimento={length:.3f} m · X={axis:+.3f}, Y={yc:+.3f} m."
                else:
                    raise ValueError("Defina os segmentos reais do núcleo.")
                for p in supports:
                    c.create_oval(X(p.x)-5,Y(p.y)-5,X(p.x)+5,Y(p.y)+5,
                                  fill='',outline="#43778c",width=1,
                                  tags=('support-axis-preview',))
                    c.create_text(X(p.x)+12,Y(p.y)-10,text=p.node,fill="#364452",font=("Segoe UI",9))
            else:
                raise ValueError("Tipologia inválida.")
            # Nós reais associados ao cadastro: os pontos importados são azuis
            # também na vista local da aba Geometria; a selecção é um contorno.
            current_name=str(self.ext_vars['name'].get()).strip()
            matching=next((record for record in self.foundation_registry
                           if record.get('name')==current_name and record.get('kind')==kind),None)
            if matching and self.node_coordinates:
                for node,lx,ly in preview_source_points(matching,self.node_coordinates):
                    sx,sy=X(lx),Y(ly)
                    c.create_oval(sx-4,sy-4,sx+4,sy+4,
                                  fill='#236e9e',outline='white',width=1,
                                  tags=('physical-node-preview',))
            c.create_rectangle(0,H-41,W,H,fill="#f8fbfe",outline="")
            c.create_text(W/2,H-20,text=detail,fill="#26465d",font=("Segoe UI",9),width=W-16)
            self.ext_preview_note.set("Roda do rato: zoom · Arrastar: deslocar · Enquadrar: vista completa. Desenho à escala.")
            if bounds and not all(bounds):
                self.ext_preview_note.set("ATENÇÃO: existem elementos fora dos limites da base; reveja B/L e as coordenadas.")
                c.create_text(110,25,text="REVER IMPLANTAÇÃO",fill="#bb321f",font=("Segoe UI",10,"bold"))
            else:
                self.ext_preview_note.set("Roda do rato: zoom · Arrastar: deslocar · Enquadrar: vista completa. Desenho à escala; não certifica EC2.")
        except (ValueError,OverflowError,ZeroDivisionError,extended.ExtendedInputError) as exc:
            c.create_text(W/2,H/2,text=str(exc)[:115],width=W-80,fill="#9f3e23",font=("Segoe UI",11))
            self.ext_preview_note.set("Introduza os dados geométricos da tipologia para visualizar a implantação.")

    def _preview_extended_geometry(self)->None:
        try:
            ext=self._extended_config_from_gui()
            extended.validate_extended(ext)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        dlg=tk.Toplevel(self.root);dlg.title(f"Implantação — {ext.name}")
        dlg.geometry("680x590")
        can=tk.Canvas(dlg,bg="white",width=650,height=550)
        can.pack(expand=True,fill="both")
        W,H=650,520
        scale=min((W-80)/ext.B,(H-80)/ext.L)
        def xcoord(x):return W/2+x*scale
        def ycoord(y):return H/2-y*scale
        bx0=xcoord(-ext.B/2);bx1=xcoord(ext.B/2);by0=ycoord(ext.L/2);by1=ycoord(-ext.L/2)
        can.create_rectangle(bx0,by0,bx1,by1,outline="#283849",width=3,fill="#eaf1f5")
        can.create_line(xcoord(-ext.B/2),H/2,xcoord(ext.B/2),H/2,fill="#b3c4cc",dash=(3,3))
        can.create_line(W/2,ycoord(-ext.L/2),W/2,ycoord(ext.L/2),fill="#b3c4cc",dash=(3,3))
        can.create_text(W/2,18,text=f"{ext.name} — base {ext.B:.2f} × {ext.L:.2f} m",font=("Courier New",11,"bold"))
        for p in ext.supports:
            x0,y0=xcoord(p.x-p.bx/2),ycoord(p.y+p.ly/2)
            x1,y1=xcoord(p.x+p.bx/2),ycoord(p.y-p.ly/2)
            if p.shape=='circular':
                can.create_oval(x0,y0,x1,y1,fill="#566d7f",outline="#17222c",width=2)
            else:
                can.create_rectangle(x0,y0,x1,y1,fill="#566d7f",outline="#17222c",width=2)
            can.create_text(xcoord(p.x),ycoord(p.y),text=p.node,fill="white",font=("Courier New",10,"bold"))
        if ext.kind=='strip' and not ext.walls:
            x0,x1=xcoord(ext.wall_x-ext.wall_thickness/2),xcoord(ext.wall_x+ext.wall_thickness/2)
            can.create_rectangle(x0,ycoord(ext.wall_y+ext.effective_wall_length/2),
                                 x1,ycoord(ext.wall_y-ext.effective_wall_length/2),
                                 fill="#8a8d91",outline="#424242",width=1)
        if ext.walls:
            draw_wall_network(can, ext.walls, lambda x,y:(xcoord(x),ycoord(y)),
                              fill="#61686d",outline="#343c42")
            # Etiquetas únicas nos IDs representativos, sem dezenas de números
            # repetidos para as duas metades tributárias de cada aresta.
            seen=set()
            for wall in ext.walls:
                if wall.source_id and wall.source_id not in seen:
                    seen.add(wall.source_id)
                    can.create_text(xcoord((wall.x1+wall.x2)/2)+9,
                        ycoord((wall.y1+wall.y2)/2)-12,text=wall.source_id,
                        font=('Courier New',8),fill='#8b3a11')
        can.create_text(W/2,H+15,text="X horizontal | Y vertical | Origens e posições em metros",font=("Courier New",9))

    def open_core_plate_fem(self) -> None:
        """Ensaiar um caso de placa de núcleo/corrida, SEM alterar o cálculo EC7/EC2.

        Exige ks documentado. Só usa ações verticais e binários Mx/My dos
        troços; é recusado se existir Hx/Hy/Mz. Usa uma thread de cálculo,
        sem deixar o utilizador inferir que σadm equivale a ks.
        """
        try:
            ext=self._extended_config_from_gui()
            base=self.project_from_gui()
            extended.validate_extended(ext)
            if ext.kind not in ('core','strip') or not ext.core_line_cases:
                raise ValueError('É necessário uma sapata corrida ou núcleo com ações por troço confirmadas.')
            all_cases={r.case:r.kind for cases in ext.core_line_cases.values() for r in cases}
            ordered=sorted(all_cases, key=lambda c:(all_cases[c]=='ELU', c))
            if not ordered:raise ValueError('Não há combinações associadas aos troços.')
        except Exception as exc:
            messagebox.showerror(APP_NAME,f'Não é possível preparar o modelo de placa:\n{exc}',parent=self.root)
            return
        win=tk.Toplevel(self.root)
        win.title('MEF de placa · Núcleo / corrida · EXPERIMENTAL')
        win.geometry('670x475');win.minsize(580,440);win.transient(self.root)
        frm=ttk.Frame(win,padding=14);frm.pack(fill='both',expand=True)
        ttk.Label(frm,text='OpenSeesPy — análise elástica da placa',
                  font=('Segoe UI',13,'bold')).grid(row=0,column=0,columnspan=2,sticky='w',pady=(0,5))
        ttk.Label(frm,text='Atenção: ks NÃO pode ser calculado a partir de σadm. '
                  'Este modelo não verifica atrito, torção, punçoamento, corte EC2 ou assentamentos EC7.',
                  wraplength=610,foreground='#865300').grid(row=1,column=0,columnspan=2,sticky='w',pady=(0,12))
        fck=float(base.materials.fck)
        estimated_E=22000.*((fck+8.)/10.)**.3
        values={
            'case':tk.StringVar(value=ordered[0]),
            'ks':tk.StringVar(value=''),
            'source':tk.StringVar(value=''),
            'ecm':tk.StringVar(value=f'{estimated_E:.1f}'),
            'nu':tk.StringVar(value='0.20'),
            'nx':tk.StringVar(value='12'),
            'ny':tk.StringVar(value='12'),
            'dead':tk.StringVar(value='0'),
        }
        fields=[('case','Combinação ELU/ELS'),('ks','ks do terreno [kN/m³]'),
                ('source','Origem de ks / hipótese'),('ecm','Ecm do betão [MPa]'),
                ('nu','Coeficiente ν'),('nx','Elementos na direção X'),
                ('ny','Elementos na direção Y'),('dead','Peso próprio + aterro adicional [kPa]')]
        for i,(key,label) in enumerate(fields,2):
            ttk.Label(frm,text=label).grid(row=i,column=0,sticky='w',padx=(0,15),pady=4)
            if key=='case':
                widget=ttk.Combobox(frm,textvariable=values[key],state='readonly',width=37,
                                    values=ordered)
            else:widget=ttk.Entry(frm,textvariable=values[key],width=40)
            widget.grid(row=i,column=1,sticky='ew',pady=4)
        ttk.Label(frm,text='A carga permanente adicional é zero por defeito. '
                  'Introduza a pressão correspondente ao peso da sapata/aterro, '
                  'com fatores adequados à combinação, se pretender incluí-la.',
                  wraplength=610,foreground='#475569').grid(row=10,column=0,columnspan=2,
                                                               sticky='w',pady=(12,8))
        status=tk.StringVar(value='Sem cálculo executado. Não há resultados de projeto.')
        ttk.Label(frm,textvariable=status,wraplength=610).grid(row=11,column=0,columnspan=2,sticky='w',pady=5)
        actions=ttk.Frame(frm);actions.grid(row=12,column=0,columnspan=2,sticky='e',pady=6)
        ttk.Button(actions,text='Fechar',command=win.destroy).pack(side='right',padx=5)
        def execute():
            try:
                kws=dict(case=values['case'].get(),ks_kN_m3=float(values['ks'].get().replace(',','.')),
                         source=values['source'].get().strip(),
                         Ecm_MPa=float(values['ecm'].get().replace(',','.')),
                         nu=float(values['nu'].get().replace(',','.')),
                         nx=int(values['nx'].get()),ny=int(values['ny'].get()),
                         dead_kPa=float(values['dead'].get().replace(',','.')))
                if not kws['source']:raise ValueError('Indique a origem do ks, mesmo que seja hipotética.')
            except Exception as exc:
                messagebox.showerror(APP_NAME,f'Entradas inválidas: {exc}',parent=win);return
            btn.configure(state='disabled');status.set('OpenSeesPy: análise em curso…')
            q=queue.Queue()
            def work():
                try:q.put(('ok',solve_core_plate(ext,**kws)))
                except Exception as exc:q.put(('err',str(exc)))
            threading.Thread(target=work,daemon=True).start()
            def poll():
                if not win.winfo_exists():return
                try:kind,payload=q.get_nowait()
                except queue.Empty:win.after(120,poll);return
                btn.configure(state='normal')
                if kind=='err':
                    status.set('MEF não executado — rever as hipóteses e ações.')
                    messagebox.showerror(APP_NAME,payload,parent=win)
                else:
                    status.set('Modelo executado — VERIFICAR. Não equivale a dimensionamento EC2/EC7.')
                    self._show_core_plate_result(ext,payload)
            win.after(120,poll)
        btn=ttk.Button(actions,text='Executar MEF experimental',command=execute)
        btn.pack(side='right',padx=5)
        frm.columnconfigure(1,weight=1)

    def _show_core_plate_result(self, ext, result) -> None:
        """Visualização de pressões/deslocamentos, com dados completos exportáveis."""
        win=tk.Toplevel(self.root);win.title('MEF de placa — EXPERIMENTAL · '+ext.name)
        win.geometry('1040x760');win.minsize(780,580)
        frm=ttk.Frame(win,padding=12);frm.pack(fill='both',expand=True)
        ttk.Label(frm,text=f'{ext.name} · combinação {result.case} ({result.kind}) · VERIFICAR',
                  font=('Segoe UI',13,'bold')).pack(anchor='w',pady=(0,8))
        summary=(f'Malha {result.nx}×{result.ny} · ShellMITC4: {result.n_shells} · '
                 f'ks={result.ks_kN_m3:g} kN/m³ ({result.source})\n'
                 f'N aplicada={result.applied_N_kN:.2f} kN · Reação={result.reaction_N_kN:.2f} kN · '
                 f'ΔN={result.residual_N_kN:+.4f} kN · '
                 f'ΔMx={result.residual_Mx_kNm:+.4f} kNm · ΔMy={result.residual_My_kNm:+.4f} kNm\n'
                 f'qmax={result.qmax_kPa:.2f} kPa · assentamento elástico máximo={result.max_settlement_mm:.2f} mm '
                 f'· contacto nodal={result.contact_area_percent:.1f}%\n'
                 f'Envolventes Gauss (NÃO são verificações EC2): '
                 f'|M11|={result.max_abs_M11_kNm_m:.2f}, '
                 f'|M22|={result.max_abs_M22_kNm_m:.2f}, '
                 f'|M12|={result.max_abs_M12_kNm_m:.2f} kNm/m; '
                 f'|Q13|={result.max_abs_Q13_kN_m:.2f}, '
                 f'|Q23|={result.max_abs_Q23_kN_m:.2f} kN/m.')
        ttk.Label(frm,text=summary,wraplength=975,justify='left').pack(anchor='w',pady=5)
        if result.kind=='ELU':
            try:
                pbase=self.project_from_gui()
                review=review_core_plate_ec2(result,h_m=ext.h,
                    c_nom_m=pbase.geometry.c_nom,materials=pbase.materials)
                if review.x and review.y:
                    def fmt_dir(v):
                        suggestion=(f'Ø{v.diameter_mm}/{v.spacing_mm:g} mm'
                                    if v.diameter_mm is not None else 'não proposta')
                        return f'{v.direction}: As,req={v.as_required_mm2_m:.0f} mm²/m · {suggestion}'
                    ttk.Label(frm,text=('EC2 DIAGNÓSTICO — '+review.status+'\n'+
                              fmt_dir(review.x)+'  |  '+fmt_dir(review.y)+'\n'+review.note),
                              wraplength=975,justify='left',foreground='#865300').pack(anchor='w',pady=5)
            except Exception:
                pass  # Nunca atribuir EC2 OK se uma proposta não puder ser gerada.
        top=ttk.Frame(frm);top.pack(fill='x',pady=5)
        mode=tk.StringVar(value='Pressão de contacto [kPa]')
        ttk.Combobox(top,textvariable=mode,state='readonly',width=32,
                     values=('Pressão de contacto [kPa]','Deslocamento descendente [mm]')).pack(side='left',padx=4)
        def save():
            filename=re.sub(r'[^A-Za-z0-9_-]+','_',ext.name).strip('_') or 'nucleo'
            path=filedialog.asksaveasfilename(parent=win,defaultextension='.json',
                initialfile=f'{filename}_MEF_{result.case}_EXPERIMENTAL.json',
                filetypes=[('JSON de auditoria MEF','*.json')])
            if path:
                Path(path).write_text(json.dumps(result.to_dict(),ensure_ascii=False,indent=2),encoding='utf-8')
        ttk.Button(top,text='Exportar resultados completos (JSON)',command=save).pack(side='right',padx=3)
        ttk.Button(top,text='Secções físicas (diagnóstico EC2)…',
                   command=lambda:self._show_core_sections_review(ext,result,win)).pack(side='right',padx=3)
        auditbar=ttk.Frame(frm);auditbar.pack(fill='x',pady=2)
        ttk.Button(auditbar,text='Equilíbrio de contorno físico…',
                   command=lambda:self._show_core_physical_contour(ext,result,win)).pack(side='left',padx=3)
        ttk.Button(auditbar,text='Equilíbrio de sub-regiões (diagnóstico)…',
                   command=lambda:self._show_core_equilibrium(ext,result,win)).pack(side='right',padx=3)
        canvas=tk.Canvas(frm,bg='#f8fafc',highlightbackground='#aec2d3',highlightthickness=1)
        canvas.pack(fill='both',expand=True,pady=7)
        ttk.Label(frm,text=('Distribuição ELÁSTICA. Molas Winkler unilaterais; '
                      'sem validação dos esforços EC2 junto às paredes/contornos. '
                      'As escalas são locais à análise e não constituem limites admissíveis.'),
                  wraplength=975,foreground='#865300').pack(anchor='w',pady=4)
        def draw(*_):
            canvas.delete('all')
            W=max(450,canvas.winfo_width());H=max(300,canvas.winfo_height())
            scale=min((W-130)/ext.B,(H-65)/ext.L)
            def point(x,y):return (W/2+x*scale,H/2-y*scale)
            vindex=2 if mode.get().startswith('Pressão') else 3
            vals=[v[vindex] for v in result.mesh_data];vmax=max(vals) or 1.
            # Malha regular; quadrículas dos nós pintadas conforme a sua grandeza.
            cw=ext.B/result.nx;ch=ext.L/result.ny
            for x,y,q,uz in result.mesh_data:
                value=q if vindex==2 else uz
                t=max(0.,min(1.,value/vmax))
                # Escala claro -> azul escuro, pressão nula distinguível.
                color=f'#{int(228-177*t):02x}{int(241-155*t):02x}{int(249-76*t):02x}'
                # Recortar as células tributárias aos limites físicos B×L.
                xlo=max(-ext.B/2,x-cw/2);xhi=min(ext.B/2,x+cw/2)
                ylo=max(-ext.L/2,y-ch/2);yhi=min(ext.L/2,y+ch/2)
                x1,y1=point(xlo,ylo);x2,y2=point(xhi,yhi)
                canvas.create_rectangle(x1,y2,x2,y1,fill=color,outline='')
            canvas.create_rectangle(*point(-ext.B/2,ext.L/2),*point(ext.B/2,-ext.L/2),
                                    outline='#233d52',width=2)
            if ext.walls:
                # Contornos das paredes em sobreposição VISUAL ao mapa;
                # nunca acrescentam espessura à malha resistente.
                shown=set()
                for w in ext.walls:
                    canvas.create_line(*point(w.x1,w.y1),*point(w.x2,w.y2),
                        fill='#a44922',width=max(2.,min(7.,w.thickness*scale*.13)))
                    if w.source_id and w.source_id not in shown:
                        shown.add(w.source_id)
                        canvas.create_text(*point((w.x1+w.x2)/2,(w.y1+w.y2)/2),
                            text=str(w.source_id),fill='#672411',font=('Courier New',9,'bold'),anchor='sw')
            canvas.create_text(15,15,anchor='nw',text=f'Máximo: {vmax:.3f} '+('kPa' if vindex==2 else 'mm'),
                               font=('Courier New',10,'bold'),fill='#142c40')
        mode.trace_add('write',draw)
        canvas.bind('<Configure>',draw)
        win.after(100,draw)

    def _show_core_physical_contour(self, ext, result, parent) -> None:
        from .core_plate_contour import audit_physical_contour,rectangle_contour
        if result.surface_dead_kPa is None:
            messagebox.showerror(APP_NAME,'Resultado antigo: repita o MEF para registar a carga uniforme.',parent=parent)
            return
        win=tk.Toplevel(parent);win.title('Contorno físico · balanço Fz/Mx/My · '+ext.name)
        win.geometry('1100x640');win.minsize(900,520)
        frame=ttk.Frame(win,padding=12);frame.pack(fill='both',expand=True)
        ttk.Label(frame,text='Contorno retangular, incluindo rotação · diagnóstico Fz/Mx/My — VERIFICAR',
                  font=('Segoe UI',12,'bold')).pack(anchor='w',pady=6)
        controls=ttk.Frame(frame);controls.pack(fill='x',pady=6)
        fields=[]
        for label,value in [('Centro X [m]',0),('Centro Y [m]',0),('Dimensão X [m]',.7*ext.B),
                            ('Dimensão Y [m]',.7*ext.L),('Ângulo [°]',0),('Origem M: X [m]',0),('Origem M: Y [m]',0)]:
            item=ttk.Frame(controls);item.pack(side='left',padx=5)
            ttk.Label(item,text=label).pack(anchor='w')
            variable=tk.StringVar(value=f'{value:g}');fields.append(variable)
            ttk.Entry(item,textvariable=variable,width=12).pack()
        text=tk.StringVar(value='Indique o contorno dentro da placa. Não representa automaticamente um perímetro EC2.')
        ttk.Label(frame,textvariable=text,wraplength=950,justify='left').pack(anchor='w',pady=8)
        columns=('edge','start','end','length','flux','mx','my','method')
        tree=ttk.Treeview(frame,columns=columns,show='headings',height=6)
        for key,label,width in zip(columns,('Aresta','Início [m]','Fim [m]','L [m]','Fluxo Fz [kN]','Mx [kNm]','My [kNm]','Recuperação'),(55,145,145,80,110,110,110,280)):
            tree.heading(key,text=label);tree.column(key,width=width,minwidth=45)
        tree.pack(fill='both',expand=True)
        scroll=ttk.Scrollbar(frame,orient='horizontal',command=tree.xview)
        tree.configure(xscrollcommand=scroll.set);scroll.pack(fill='x')
        ttk.Label(frame,text='Normal exterior; Fz positivo para cima. Qn médio por célula e pressão constante por área tributária. '
                  'Binários e braços das forças incluídos. Não certifica convergência nem resistência EC2/EC7.',
                  wraplength=950,foreground='#865300').pack(anchor='w',pady=8)
        state={'report':None}
        def update():
            state['report']=None
            for item in tree.get_children():tree.delete(item)
            try:
                values=[float(v.get().replace(',','.')) for v in fields]
                report=audit_physical_contour(ext,result,rectangle_contour(*values[:5]),moment_origin=tuple(values[5:]))
            except Exception as exc:
                text.set('NÃO AVALIÁVEL — '+str(exc));return
            state['report']=report
            text.set(f"Área={report['area_m2']:.3f} m² · solo ↑={report['soil_upward_kN']:.3f} kN · "
                     f"paredes ↓={report['wall_downward_kN']:.3f} kN · uniforme ↓={report['uniform_downward_kN']:.3f} kN\n"
                     f"Fronteira ↑={report['boundary_upward_kN']:.3f} kN · resíduo={report['residual_Fz_kN']:+.4f} kN · "
                     f"resíduo relativo={100*report['relative_residual_Fz']:.3f}% · VERIFICAR")
            for axis in ('Mx','My'):
                m=report['moments'][axis]
                text.set(text.get()+f"\n{axis}: solo={m['soil_kNm']:.3f} · paredes={m['walls_kNm']:.3f} · "
                         f"uniforme={m['uniform_kNm']:.3f} · fronteira={m['boundary_kNm']:.3f} · "
                         f"resíduo={m['residual_kNm']:+.4f} kNm ({100*m['relative_residual']:.3f}%)")
            for edge in report['edges']:
                point=lambda xy:f'({xy[0]:.3f}; {xy[1]:.3f})'
                tree.insert('','end',values=(edge['edge'],point(edge['start_m']),point(edge['end_m']),
                      f"{edge['length_m']:.3f}",f"{edge['upward_flux_kN']:.3f}",f"{edge['Mx_kNm']:.3f}",f"{edge['My_kNm']:.3f}",edge['method']))
        def save():
            if state['report'] is None:
                messagebox.showerror(APP_NAME,'Calcule um contorno válido antes de exportar.',parent=win);return
            path=filedialog.asksaveasfilename(parent=win,defaultextension='.json',
                initialfile=f'Contorno_fisico_{result.case}.json',filetypes=[('Auditoria JSON','*.json')])
            if path:Path(path).write_text(json.dumps(state['report'],ensure_ascii=False,indent=2),encoding='utf-8')
        buttons=ttk.Frame(frame);buttons.pack(fill='x')
        ttk.Button(buttons,text='Calcular contorno',command=update).pack(side='left',padx=5)
        ttk.Button(buttons,text='Exportar contorno (JSON)',command=save).pack(side='right',padx=5)
        update()

    def _show_core_equilibrium(self, ext, result, parent) -> None:
        """Auditoria discreta: não é VEd de uma secção física."""
        from .core_plate_equilibrium import audit_core_regions
        try:
            report=audit_core_regions(ext,result)
        except Exception as exc:
            messagebox.showerror(APP_NAME,f'Não foi possível auditar o equilíbrio:\n{exc}',parent=parent)
            return
        win=tk.Toplevel(parent);win.title('Equilíbrio de sub-regiões · '+ext.name)
        win.geometry('1180x620');win.minsize(860,460)
        frame=ttk.Frame(win,padding=12);frame.pack(fill='both',expand=True)
        ttk.Label(frame,text=f'{ext.name} · combinação {result.case} · '+report['status'],
                  font=('Segoe UI',12,'bold')).pack(anchor='w',pady=6)
        ttk.Label(frame,text='Fz positivo para cima; momentos globais pela regra da mão direita. '
                  'Todas as interfaces são contabilizadas. As regiões são conjuntos de nós, não secções físicas EC2.',
                  wraplength=1100,foreground='#865300').pack(anchor='w',pady=6)
        block=ttk.Frame(frame);block.pack(fill='both',expand=True)
        columns=('region','nodes','loads','soil','boundary','fz','mx','my','state')
        labels=('Região','Nós','Cargas Fz [kN]','Solo Fz [kN]','Fronteira Fz [kN]',
                'ΔFz [kN]','ΔMx [kNm]','ΔMy [kNm]','Estado')
        tree=ttk.Treeview(block,columns=columns,show='headings')
        for key,label in zip(columns,labels):
            tree.heading(key,text=label)
            tree.column(key,width=220 if key in ('region','state') else 105,minwidth=65)
        vscroll=ttk.Scrollbar(block,orient='vertical',command=tree.yview)
        hscroll=ttk.Scrollbar(block,orient='horizontal',command=tree.xview)
        tree.configure(yscrollcommand=vscroll.set,xscrollcommand=hscroll.set)
        tree.grid(row=0,column=0,sticky='nsew');vscroll.grid(row=0,column=1,sticky='ns')
        hscroll.grid(row=1,column=0,sticky='ew');block.rowconfigure(0,weight=1);block.columnconfigure(0,weight=1)
        for i,r in enumerate(report['regions']):
            values=[r['name'],len(r['node_ids'])]
            values += ([f"{r[k][0]:.3f}" for k in ('applied','soil','boundary')]+[f"{v:.3e}" for v in r['residual']]
                       if 'residual' in r else ['—']*6)
            tree.insert('','end',iid=str(i),values=(*values,r['status']))
        detail=tk.StringVar(value='Selecionar uma região para consultar os momentos e o controlo nodal.')
        ttk.Label(frame,textvariable=detail,wraplength=1100).pack(anchor='w',pady=6)
        def select(_event=None):
            if not tree.selection():return
            r=report['regions'][int(tree.selection()[0])]
            if 'residual' not in r:detail.set(r['status']);return
            detail.set(f"{r['name']}: {len(r['crossing_element_ids'])} elementos de interface; "
                       f"{len(r['unbalanced_nodes'])} nós com resíduo excessivo. "
                       f"Fronteira Mx={r['boundary'][1]:.3f} kNm; My={r['boundary'][2]:.3f} kNm. "
                       'O JSON inclui contribuições por elemento e tolerâncias numéricas.')
        tree.bind('<<TreeviewSelect>>',select)
        ttk.Label(frame,text='Fecho algébrico do modelo: não demonstra convergência, resistência ou equilíbrio de um corte físico. '
                  'A geometria da partição nodal varia com a malha.',wraplength=1100,foreground='#865300').pack(anchor='w',pady=6)
        def save():
            path=filedialog.asksaveasfilename(parent=win,defaultextension='.json',
                initialfile=f'Equilibrio_regional_{result.case}.json',filetypes=[('Auditoria JSON','*.json')])
            if path:Path(path).write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
        ttk.Button(frame,text='Exportar equilíbrio (JSON)',command=save).pack(anchor='e',pady=6)

    def _show_core_sections_review(self, ext, result, parent) -> None:
        """Mostra cortes junto às paredes sem os aprovar nem alterar o projeto."""
        win=tk.Toplevel(parent)
        win.title('Auditoria de secções físicas · EXPERIMENTAL · '+ext.name)
        win.geometry('1190x685');win.minsize(920,480)
        frm=ttk.Frame(win,padding=12);frm.pack(fill='both',expand=True)
        ttk.Label(frm,text=f'{ext.name} · combinação {result.case} · diagnóstico, NÃO é aprovação EC2',
                  font=('Segoe UI',12,'bold')).pack(anchor='w',pady=(0,10))
        controls=ttk.Frame(frm);controls.pack(fill='x',pady=4)
        try:default_cover=float(self.project_from_gui().geometry.c_nom)*1000.
        except Exception:default_cover=75.
        c_var=tk.StringVar(value=f'{default_cover:g}')
        phi_var=tk.StringVar(value='10')
        ttk.Label(controls,text='Recobrimento [mm]').pack(side='left')
        ttk.Entry(controls,textvariable=c_var,width=9).pack(side='left',padx=(6,16))
        ttk.Label(controls,text='Ø armadura [mm]').pack(side='left')
        ttk.Entry(controls,textvariable=phi_var,width=9).pack(side='left',padx=(6,14))
        as_var=tk.StringVar(value='')
        ttk.Label(controls,text='As prevista [mm²/m] (opcional)').pack(side='left')
        ttk.Entry(controls,textvariable=as_var,width=11).pack(side='left',padx=(6,12))
        info=tk.StringVar(value='Indique cnom e Ø para calcular a altura útil conservadora d.')
        ttk.Label(frm,textvariable=info,wraplength=1120,foreground='#865300').pack(anchor='w',pady=6)
        columns=('parede','lado','corte','afastamento','comprimento','estado','mnn','mnt','qn','m_integral','v_integral')
        labels=('Troço / ID','Lado','Posição','Dist. eixo [m]','L útil [m]','Elegibilidade',
                '|Mnn| [kNm/m]','|Mnt| [kNm/m]','|Qn| [kN/m]','∫Mnn [kNm]','∫Qn [kN]')
        block=ttk.Frame(frm);block.pack(fill='both',expand=True,pady=6)
        tree=ttk.Treeview(block,columns=columns,show='headings',height=15)
        widths=(100,55,100,105,85,185,112,110,105,110,95)
        for key,label,width in zip(columns,labels,widths):
            tree.heading(key,text=label);tree.column(key,width=width,anchor='center',minwidth=50)
        bar=ttk.Scrollbar(block,orient='vertical',command=tree.yview);tree.configure(yscrollcommand=bar.set)
        bar.pack(side='right',fill='y');tree.pack(side='left',fill='both',expand=True)
        details=tk.StringVar(value='Selecionar linha para ver os motivos de exclusão ou as limitações.')
        ttk.Label(frm,textvariable=details,wraplength=1120,justify='left').pack(anchor='w',pady=6)
        ttk.Label(frm,text=('Os esforços são médias de Gauss nas células intersectadas pela secção. '
                  'NÃO dimensiona punçoamento, ancoragens, zonas D nem verifica GEO EC7. '
                  'Refinar a malha e validar com cálculo independente.'),
                  wraplength=1120,foreground='#865300').pack(anchor='w',pady=3)
        state={'review':None,'screen':None,'physical_ec2':None}
        def fmt(value):return '—' if value is None else f'{value:.3f}'
        def update():
            try:
                cover=float(c_var.get().replace(',','.'))/1000.
                phi=float(phi_var.get().replace(',','.'))
                review=review_core_plate_sections(ext,result,c_nom_m=cover,phi_mm=phi)
            except Exception as exc:
                messagebox.showerror(APP_NAME,f'Não foi possível avaliar as secções:\n{exc}',parent=win)
                return
            state['review']=review
            state['screen']=None
            try:
                mat=self.project_from_gui().materials
                state['physical_ec2']=review_core_physical_ec2(review,materials=mat,
                                                               h_m=ext.h,c_nom_m=cover)
            except (ValueError,ArithmeticError) as exc:
                state['physical_ec2']=None
                info.set(f'Secções físicas obtidas; proposta EC2 indisponível: {exc}')
            if as_var.get().strip():
                try:
                    As=float(as_var.get().replace(',','.'))
                    mat=self.project_from_gui().materials
                    state['screen']=screen_core_one_way_shear(review,
                        longitudinal_As_mm2_m=As,materials=mat)
                except Exception as exc:
                    messagebox.showerror(APP_NAME,f'Triagem de corte EC2 não executada:\n{exc}',parent=win)
                    return
            for item in tree.get_children():tree.delete(item)
            for i,v in enumerate(review.sections):
                values=(f'{v.wall_index} / {v.source_id}',v.side,
                        'Face' if v.position=='face' else 'a d',fmt(v.offset_from_axis_m),
                        fmt(v.evaluated_length_m),v.status,fmt(v.max_abs_Mnn_kNm_m),
                        fmt(v.max_abs_Mnt_kNm_m),fmt(v.max_abs_Qn_kN_m),
                        fmt(v.integral_Mnn_kNm),fmt(v.integral_Qn_kN))
                tree.insert('', 'end', iid=str(i),values=values)
            eligible=sum(v.status.startswith('TRIAGEM') for v in review.sections)
            summary=f'd = {review.d_m:.3f} m · {eligible}/{len(review.sections)} secções elegíveis · diagnóstico MEF'
            if state['screen']:
                screen=state['screen']
                values=[q.ratio for q in screen.screens if q.ratio is not None]
                summary+=f' · corte EC2: {screen.status} · rácio numérico máximo {max(values):.3f}' if values else ' · corte não avaliável'
            if state['physical_ec2']:
                physical=state['physical_ec2']
                summary+=(f' · Flexão/corte físico EC2: {physical.status}'
                          f' ({physical.checks_eligible} avaliados; {physical.checks_excluded} excluídos)')
            info.set(summary)
        def selected(_event=None):
            if state['review'] and tree.selection():
                v=state['review'].sections[int(tree.selection()[0])]
                detail=f'Troço {v.wall_index}, ID {v.source_id}, lado {v.side}, {v.position}: {v.reason} · {v.sample_count} células.'
                screen=state.get('screen')
                if screen and v.position=='corte_a_d':
                    q=next((a for a in screen.screens if a.wall_index==v.wall_index and
                            a.source_id==v.source_id and a.side==v.side),None)
                    if q:detail+=f' Corte EC2: {q.status}'+(f' · η numérica={q.ratio:.3f}' if q.ratio is not None else '')
                physical=state.get('physical_ec2')
                if physical:
                    pr=next((r for r in physical.rows if r.wall_index==v.wall_index and
                             r.source_id==v.source_id and r.side==v.side),None)
                    if pr:
                        detail+=f' · Flexão/corte físico: {pr.status}'
                        if pr.reinforcement and pr.reinforcement.diameter_mm:
                            detail+=(f' · Ø{pr.reinforcement.diameter_mm}/'
                                     f'{pr.reinforcement.spacing_mm:g} mm (proposta)')
                        if pr.shear_ratio is not None:detail+=f' · η={pr.shear_ratio:.3f}'
                details.set(detail)
        tree.bind('<<TreeviewSelect>>',selected)
        actions=ttk.Frame(frm);actions.pack(fill='x',pady=6)
        ttk.Button(actions,text='Recalcular secções',command=update).pack(side='left')
        def export():
            review=state['review']
            if review is None:return
            path=filedialog.asksaveasfilename(parent=win,defaultextension='.json',
                initialfile=f'{ext.name}_seccoes_{result.case}_VERIFICAR.json',
                filetypes=[('Auditoria de secções JSON','*.json')])
            if path:
                record=review.to_dict()
                if state['screen']:record['one_way_shear_screen']=state['screen'].to_dict()
                if state['physical_ec2']:record['physical_ec2_review']=state['physical_ec2'].to_dict()
                Path(path).write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
        ttk.Button(actions,text='Exportar auditoria (JSON)',command=export).pack(side='right',padx=4)
        ttk.Button(actions,text='Fechar',command=win.destroy).pack(side='right',padx=4)
        update()

    def calculate_extended_gui(self)->None:
        if self._extended_busy:return
        if self.vars['imef.enabled'].get():
            entry=self._active_registered_foundation()
            if entry is None:messagebox.showwarning(APP_NAME,'Registe a fundação na planta antes do cálculo MEF independente.');return
            
            if not self._site_update_active_registry():return
            entry=next(e for e in self.foundation_registry if e['name']==entry['name'])
            self._site_calculate_registered(entry=entry);return
        try:
            base=self.project_from_gui()
            obj=self._extended_config_from_gui()
            extended.validate_extended(obj)
            snapshot=json.dumps({"base":base.to_dict(),"tipologia":obj.to_dict()},
                                sort_keys=True,ensure_ascii=False,default=str)
        except Exception as exc:
            messagebox.showerror(APP_NAME,f"Dados da tipologia incompletos ou inválidos:\n{exc}")
            return
        self._extended_busy=True;self._set_calculation_buttons_state("disabled")
        self.ext_status_var.set(f"A calcular {obj.name}; pode manter a interface aberta...")
        self.extended_result=None
        def worker():
            try:self._extended_queue.put(('ok',extended.calculate_extended(obj,base,engine),snapshot))
            except Exception as exc:self._extended_queue.put(('err',str(exc),None))
        threading.Thread(target=worker,daemon=True).start()
        self.root.after(100,self._poll_extended)

    def _poll_extended(self):
        try:kind,payload,snapshot=self._extended_queue.get_nowait()
        except queue.Empty:
            if self._extended_busy:self.root.after(120,self._poll_extended)
            return
        self._extended_busy=False;self._set_calculation_buttons_state("normal")
        if kind=='err':
            self.ext_status_var.set('Erro — rever os dados da fundação')
            messagebox.showerror(APP_NAME,payload);return
        self.extended_result=payload
        r=payload
        for entry in self.foundation_registry:
            if entry['kind']==r.project.kind and entry['name']==r.project.name:
                entry['extended']=r.project.to_dict()
                record_calculation(self.project_from_gui(),entry,r.status,'cálculo tipologia')
                self._remember_individual_result(entry,r)
                self._refresh_foundation_registry();self._schedule_site_plan()
                break
        snapshot=json.dumps({"base":self.project_from_gui().to_dict(),"tipologia":r.project.to_dict()},
                            sort_keys=True,ensure_ascii=False,default=str)
        self._extended_inputs_snapshot=snapshot
        self._display_extended_result(r)
        self.ext_status_var.set(f"Cálculo concluído ({r.status}). Resultados disponíveis na aba Resultados.")
        self._show_extended_results_screen()

    def export_extended_gui(self,format:str)->None:
        try:
            if self.extended_result is None:raise CalculationError('Calcule primeiro a fundação da tipologia selecionada.')
            current=json.dumps({"base":self.project_from_gui().to_dict(),
                                "tipologia":self._extended_config_from_gui().to_dict()},
                               sort_keys=True,ensure_ascii=False,default=str)
            if current!=self._extended_inputs_snapshot:
                raise CalculationError('Dados alterados após o cálculo. Recalcule antes de exportar os resultados.')
            ext=self.extended_result.project
            extname=re.sub(r'[^A-Za-z0-9_-]+','_',ext.name).strip('_') or 'Fundacao'
            path=filedialog.asksaveasfilename(title='Exportar '+format.upper(),defaultextension='.'+format,
                    initialfile=f'{extname}_{ext.kind}_v{VERSION.replace(".","_")}.{format}',filetypes=[(format.upper(),'*.'+format)])
            if not path:return
            self._start_single_report_export(getattr(extended,'export_'+format),self.extended_result,path)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc))

    def _on_selected_reaction_node(self, _event=None) -> None:
        node=str(self.vars['reaction.selected_node'].get()).strip()
        existing=next((i for i in self.foundation_registry
                       if i['kind']=='isolated' and i['nodes']==[node]),None)
        self.vars['foundation_name'].set(existing['name'] if existing else self.node_foundation_names.get(node, f'Sapata Nó {node}' if node else ''))
        if existing and isinstance(existing.get('geometry'),dict):
            self.node_geometry_overrides[node]=dict(existing['geometry'])
            # A ficha acompanha o nó escolhido; nunca reaproveitar por engano
            # a geometria que estava visível para outro pilar.
            for k,value in existing['geometry'].items():
                field=f'geo.{k}'
                if field in self.vars:
                    if k=='column_shape':value=_gui_label(GUI_COLUMN_SHAPES,value,'Retangular')
                    elif k=='position_reference_x':value=_gui_label(GUI_POSITION_X,value,list(GUI_POSITION_X)[0])
                    elif k=='position_reference_y':value=_gui_label(GUI_POSITION_Y,value,list(GUI_POSITION_Y)[0])
                    self.vars[field].set(value)
        self.refresh_reaction_tree()
        if hasattr(self,'plan_canvas'):self._schedule_site_plan()

    def _build_site_plan_tab(self) -> None:
        page=self.tabs['plan']
        ttk.Label(page,text='PLANTA DE NÓS E CADASTRO DE FUNDAÇÕES',style='Title.TLabel').pack(anchor='w',padx=6,pady=(4,5))
        ttk.Label(page,text='Posições XY globais importadas. Selecione nós com um clique (Ctrl para acrescentar); '
                  'o desenho não substitui a definição de secções nem a verificação das fundações.',
                  wraplength=900).pack(anchor='w',padx=6,pady=(0,7))
        controls=ttk.Frame(page);controls.pack(fill='x',padx=6,pady=(0,6))
        self.plan_filter=tk.StringVar(value='Com reações')
        ttk.Label(controls,text='Mostrar:').pack(side='left')
        cb=ttk.Combobox(controls,textvariable=self.plan_filter,values=['Com reações','Todos os nós'],
                        state='readonly',width=17)
        cb.pack(side='left',padx=(4,9));cb.bind('<<ComboboxSelected>>',lambda e:self._plan_reset_view())
        ttk.Label(controls,text='Localizar nó(s):').pack(side='left')
        self.plan_search=tk.StringVar()
        q=ttk.Entry(controls,textvariable=self.plan_search,width=22)
        q.pack(side='left',padx=(4,5))
        q.bind('<Return>',lambda e:self._plan_locate_nodes())
        ttk.Button(controls,text='Selecionar',command=self._plan_locate_nodes).pack(side='left',padx=2)
        ttk.Button(controls,text='Enquadrar',command=self._plan_reset_view).pack(side='left',padx=2)
        ttk.Button(controls,text='+',width=3,command=lambda:self._site_zoom(1.3)).pack(side='left',padx=2)
        ttk.Button(controls,text='−',width=3,command=lambda:self._site_zoom(1/1.3)).pack(side='left',padx=2)
        main=ttk.Panedwindow(page,orient='horizontal');main.pack(fill='both',expand=True,padx=6,pady=3)
        canvas_wrap=ttk.Frame(main);aside=ttk.Frame(main)
        main.add(canvas_wrap,weight=4);main.add(aside,weight=2)
        self.plan_canvas=tk.Canvas(canvas_wrap,bg='#f8fbff',highlightbackground='#c1d2e2',highlightthickness=1,
                                    width=550,height=340)
        self.plan_canvas.pack(fill='both',expand=True)
        self.plan_canvas.bind('<Configure>',lambda e:self._schedule_site_plan())
        self.plan_canvas.bind('<Button-1>',self._site_click)
        self.plan_canvas.bind('<Motion>',self._site_hover)
        self.plan_canvas.bind('<Leave>',lambda e:self._site_clear_hover())
        self.plan_canvas.bind('<ButtonPress-2>',self._site_pan_start)
        self.plan_canvas.bind('<B2-Motion>',self._site_pan_move)
        self.plan_canvas.bind('<MouseWheel>',self._site_scroll_zoom)
        self.plan_canvas.bind('<Button-4>',lambda e:self._site_zoom(1.15))
        self.plan_canvas.bind('<Button-5>',lambda e:self._site_zoom(1/1.15))
        self.plan_selection=tk.StringVar(value='Seleção: nenhum nó')
        ttk.Label(aside,textvariable=self.plan_selection,wraplength=285).pack(fill='x',pady=(0,7))
        ttk.Label(aside,text='NOME DA FUNDAÇÃO').pack(anchor='w')
        self.plan_name=tk.StringVar(value='')
        ttk.Entry(aside,textvariable=self.plan_name).pack(fill='x',pady=(2,7))
        ttk.Label(aside,text='CRIAR A PARTIR DOS NÓS SELECIONADOS').pack(anchor='w')
        for label,kind in [('Sapata isolada','isolated'),('Sapata dupla','combined'),
                           ('Sapata de núcleo','core'),('Sapata corrida','strip')]:
            ttk.Button(aside,text=label,command=lambda k=kind:self._site_register(k)).pack(fill='x',pady=2)
        ttk.Button(aside,text='Viga de equilíbrio · OpenSeesPy 3D',
                   command=self._site_create_equilibrium_beam).pack(fill='x',pady=(5,2))
        ttk.Separator(aside).pack(fill='x',pady=8)
        ttk.Label(aside,text='SAPATAS E VIGAS',style='Section.TLabel').pack(anchor='w')
        search_line=ttk.Frame(aside);search_line.pack(fill='x',pady=(2,2))
        ttk.Label(search_line,text='Filtrar:').pack(side='left',padx=(0,4))
        self.registry_filter=tk.StringVar(value='')
        registry_search=ttk.Entry(search_line,textvariable=self.registry_filter)
        registry_search.pack(side='left',fill='x',expand=True)
        self.registry_filter.trace_add('write',lambda *_:self._refresh_foundation_registry())
        self.show_analysis_models=tk.BooleanVar(value=False)
        ttk.Checkbutton(aside,text='Mostrar modelos de análise e alternativas',variable=self.show_analysis_models,
                       command=self._refresh_foundation_registry).pack(anchor='w',pady=(2,0))
        self.plan_tree=ttk.Treeview(aside,columns=('name','kind','nodes','state'),show='headings',height=10,selectmode='browse')
        for k,title,w in [('name','Nome',120),('kind','Tipo',86),('nodes','Nós / ligações',100),('state','Estado',112)]:
            self.plan_tree.heading(k,text=title);self.plan_tree.column(k,width=w,anchor='w')
        self.plan_tree.pack(fill='both',expand=True,pady=(4,3))
        self.plan_tree.tag_configure('pending',foreground='#677c90')
        self.plan_tree.tag_configure('failed',foreground='#a23b2d')
        self.plan_tree.bind('<<TreeviewSelect>>',self._site_select_registered)
        self.plan_tree.bind('<Double-1>',lambda event:self._site_load_registered())
        registry_tools=ttk.Frame(aside);registry_tools.pack(fill='x')
        for ix,(label,command,style_name) in enumerate((
            ('Carregar / editar',self._site_load_registered,''),
            ('Ver resultado',self._site_view_cached_result,''),
            ('Renomear',self._site_rename_registered,''),
            ('Eliminar',self._site_delete_registered,''))):
            opts={'style':style_name} if style_name else {}
            ttk.Button(registry_tools,text=label,command=command,**opts).grid(
                row=ix//2,column=ix%2,sticky='ew',padx=2,pady=2)
        registry_tools.columnconfigure(0,weight=1)
        registry_tools.columnconfigure(1,weight=1)
        ttk.Button(aside,text='Implantação da sapata / excentricidade…',command=self._site_position_wall_base).pack(fill='x',pady=(4,2))
        ttk.Button(aside,text='Confirmar desfasamento nó–parede',
                   command=self._site_confirm_wall_eccentricity).pack(fill='x',pady=(4,2))
        advanced=ttk.Menubutton(aside,text='Opções avançadas')
        menu=tk.Menu(advanced,tearoff=False)
        self.explicit_model_button=ttk.Button(aside,text='Calcular apenas o modelo selecionado',command=self.calculate_explicit_model_gui,state='disabled')
        self.explicit_model_button.pack(fill='x',pady=(4,2))
        menu.add_command(label='Estimar contacto do conjunto…',command=self._site_estimate_component_contact)
        menu.add_command(label='Sincronizar implantação das ligações…',command=self._site_sync_connection_geometry)
        ttk.Button(aside,text='Ligar sapatas fisicamente…',command=self._site_create_continuity).pack(fill='x',pady=(4,2))
        ttk.Button(aside,text='Confirmar pilares…',command=self._site_confirm_point_supports).pack(fill='x',pady=(4,2))
        ttk.Button(aside,text='Estimar ks do terreno…',command=self._site_estimate_vertical).pack(fill='x',pady=(4,2))
        menu.add_command(label='Consolidar alternativas manualmente…',command=self._site_compose_networks)
        menu.add_command(label='Exportar projeto completo (ZIP)',command=self.export_project_gui)
        advanced.configure(menu=menu);advanced.pack(fill='x',pady=(5,3))
        ttk.Label(aside,text='Calcular seleção inclui as ligações físicas. O cálculo apenas do modelo é uma alternativa de análise, não uma verificação do conjunto.',
                  wraplength=320,style='Sub.TLabel').pack(anchor='w',pady=(6,0))
        self._plan_draw_job=None
        self._refresh_foundation_registry()

    def _plan_filtered_nodes(self) -> List[str]:
        if self.plan_filter.get()=='Com reações':
            eligible={r.node for r in self.reaction_rows}
            # Os IDs com reações por metro também pertencem à planta de
            # fundações, mesmo quando não existem cargas nodais totais.
            if self.linear_actions_catalog:
                eligible.update(str(n) for n in self.linear_actions_catalog.eligible)
            # Os nós físicos cadastrados continuam visíveis quando uma rede é
            # adicionada; nós computacionais do OpenSeesPy não entram aqui.
            for foundation in self.foundation_registry:
                if foundation.get('kind') == 'network':
                    continue
                eligible.update(str(n) for n in foundation.get('nodes', ()))
                eligible.update(mapped_path_nodes(foundation))
            return [n for n in self.node_coordinates if n in eligible]
        return list(self.node_coordinates)

    def _plan_reset_view(self):
        self._plan_zoom=1.0;self._plan_pan=(0.0,0.0)
        self._schedule_site_plan()

    def _schedule_site_plan(self):
        if not hasattr(self,'plan_canvas'):return
        if self._plan_draw_job is not None:
            try:self.root.after_cancel(self._plan_draw_job)
            except (tk.TclError,ValueError):pass
        self._plan_draw_job=self.root.after(65,self._draw_site_plan)

    def _draw_site_plan(self):
        self._plan_draw_job=None
        c=self.plan_canvas;c.delete('all');self._plan_points_screen={}
        W=max(c.winfo_width(),240);H=max(c.winfo_height(),200)
        ids=self._plan_filtered_nodes()
        if not self.node_coordinates:
            c.create_text(W/2,H/2,text='Importe primeiro um CSV de coordenadas na aba Ações.',
                          fill='#46617b',font=('Segoe UI',11));return
        if not ids:
            c.create_text(W/2,H/2,text='Sem coordenadas correspondentes às reações. Selecione «Todos os nós».',
                          width=W-40,fill='#46617b');return
        positions=[(self.node_coordinates[n]['x'],self.node_coordinates[n]['y']) for n in ids]
        xmin=min(p[0] for p in positions);xmax=max(p[0] for p in positions)
        ymin=min(p[1] for p in positions);ymax=max(p[1] for p in positions)
        spanx=max(xmax-xmin,.5);spany=max(ymax-ymin,.5)
        scale=min((W-62)/spanx,(H-62)/spany)*self._plan_zoom
        # Esta origem tem de permanecer imutável durante o desenho da rede.
        # O código antigo reutilizava mx/my para o rótulo da viga, deslocando
        # TODAS as fundações e os nós desenhados posteriormente.
        view_cx=(xmin+xmax)/2;view_cy=(ymin+ymax)/2
        dx,dy=self._plan_pan
        def P(x,y):return (W/2+(x-view_cx)*scale+dx,H/2-(y-view_cy)*scale+dy)
        c.create_line(10,H-18,W-15,H-18,fill='#d9e3ec')
        # As poligonais são aproximações de implantação; não pressupor limites de propriedades.
        drawn_beams=set()
        for entry in self.foundation_registry:
            if entry['kind']=='network':
                if is_model(entry):continue
                try:
                    conf=entry.get('network',{})
                    ps={v['name']:(float(v['x']),float(v['y'])) for v in conf.get('members',[])}
                    # Evidenciar a geometria física indicada no editor: não
                    # representar como rectângulo uma zona recortada sem solo.
                    for member in conf.get('members',[]):
                        outline=member.get('footprint_local')
                        if outline:
                            from math import radians,cos,sin
                            theta=radians(float(member.get('angle_deg',0.)))
                            ct,st=cos(theta),sin(theta)
                            xc,yc=ps[member['name']]
                            xy=[P(xc+ct*float(v[0])-st*float(v[1]),
                                  yc+st*float(v[0])+ct*float(v[1])) for v in outline]
                            if len(xy)>=4:
                                c.create_polygon(*[z for pt in xy for z in pt],
                                    fill='#f1f5f7',outline='#b97530',width=3,dash=(4,2),tags=('foundation-outline',))
                    # O mesmo validador de extremos da análise resolve ID,
                    # CENTRO e XY. Não desenhar uma ligação fictícia se falhar.
                    from .network_plan import resolved_beam_glyphs
                    try:
                        glyphs=resolved_beam_glyphs(conf,self.foundation_registry,self.node_coordinates)
                    except (NetworkError,KeyError,ValueError,TypeError) as geom_exc:
                        glyphs=[]
                        c.create_text(12,40,anchor='w',fill='#ae372e',
                            text=f'{entry["name"]}: desenho da ligação indisponível ({str(geom_exc)[:85]})',
                            font=('Segoe UI',9))
                    for glyph in glyphs:
                        key=(glyph.name,tuple(sorted((glyph.anchor_A,glyph.anchor_B))),glyph.width_m)
                        if key in drawn_beams:continue
                        drawn_beams.add(key)
                        poly=[P(*xy) for xy in glyph.corners]
                        c.create_polygon(*[v for xy in poly for v in xy],
                            fill='#c9e5e1',outline='#147971',width=2,
                            tags=('network-beam-footprint',))
                        a,b=P(*glyph.anchor_A),P(*glyph.anchor_B)
                        c.create_line(*a,*b,fill='#238a80',width=1,dash=(3,3),
                                      tags=('network-beam-axis',))
                        for xy in (a,b):
                            c.create_oval(xy[0]-3,xy[1]-3,xy[0]+3,xy[1]+3,
                                          outline='#0c635c',fill='#fffef2',width=2,tags=('network-beam-anchor',))
                        beam_label_px,beam_label_py=(a[0]+b[0])/2,(a[1]+b[1])/2
                        c.create_text(beam_label_px,beam_label_py-13,text=glyph.name,fill='#07524b',
                                      font=('Segoe UI',8,'bold'),tags=('beam-label',))
                    # Do not overlay a second model name on each physical beam.
                except (KeyError,ValueError,TypeError):pass
                continue
            located=[self.node_coordinates.get(n) for n in entry['nodes']]
            if not all(located):continue
            if entry['kind']=='strap' and 'strap' in entry:
                try:
                    model=StrapModel.from_dict(entry['strap'])
                    gg=_strap_reactions_geometry(model,self.node_coordinates)
                    p1=strap_footprint_polygon(model,gg,'edge')
                    p2=strap_footprint_polygon(model,gg,'inner')
                    for polygon in (p1,p2):
                        screen=[P(x,y) for x,y in polygon]
                        c.create_polygon(*[v for xy in screen for v in xy],
                                         outline='#208174',fill='#f1f5f7',width=2,tags=('foundation-outline',))
                    beam_corners=[_strap_xy(gg,gg['pad1_right'],-model.beam_b/2),
                                  _strap_xy(gg,gg['pad2_left'],-model.beam_b/2),
                                  _strap_xy(gg,gg['pad2_left'],model.beam_b/2),
                                  _strap_xy(gg,gg['pad1_right'],model.beam_b/2)]
                    beam_screen=[P(x,y) for x,y in beam_corners]
                    c.create_polygon(*[v for xy in beam_screen for v in xy],
                                     outline='#0e716b',fill='#cce5dc',width=2,tags=('network-beam-footprint',))
                    label_x,label_y=P(*_strap_xy(gg,(gg['pad1_right']+gg['pad2_left'])/2,0))
                    c.create_text(label_x,label_y-18,text=entry['name'],fill='#0e716b',font=('Segoe UI',9,'bold'),tags=('beam-label',))
                except (ExtendedInputError,KeyError,ValueError):pass
                continue
            x,y=plan_origin(entry,self.node_coordinates)
            g=entry.get('geometry') or {}
            if entry['kind']=='isolated':
                x-=float(g.get('column_offset_x',0));y-=float(g.get('column_offset_y',0))
            if entry['kind']=='isolated':
                B,L=float(g.get('B',0)),float(g.get('L',0))
            else:
                ext=entry.get('extended',{})
                B,L=float(ext.get('B',0)),float(ext.get('L',0))
            px,py=P(x,y)
            if B>0 and L>0:
                previous=entry.get('calculation',{})
                dash=() if previous else (4,3)
                line='#a23b2d' if previous.get('status')=='NÃO OK' else '#208174' if previous else '#357b98'
                if entry['kind']=='isolated':
                    c.create_rectangle(px-B*scale/2,py-L*scale/2,px+B*scale/2,py+L*scale/2,
                                       outline=line,fill='#f1f5f7',dash=dash,width=2,tags=('foundation-outline',))
                else:
                    corners=[plan_point(entry,self.node_coordinates,lx,ly) for lx,ly in
                             ((-B/2,-L/2),(B/2,-L/2),(B/2,L/2),(-B/2,L/2))]
                    screen=[P(*v) for v in corners]
                    c.create_polygon(*[v for point in screen for v in point],
                                     fill='#f1f5f7',outline=line,dash=dash,width=2,
                                     tags=('foundation-outline',))
            # Pilares são desenhados NA SUA implantação importada; o rectângulo
            # da fundação mantém a sua excentricidade real. Não inventar uma
            # secção quando esta não foi fornecida pelo projectista.
            if entry['kind']=='isolated' and located and g:
                source=located[0]
                from .network_plan import draw_column_section
                draw_column_section(c,P,float(source['x']),float(source['y']),
                    float(g.get('bx') or 0),float(g.get('ly') or 0),
                    str(g.get('column_shape','rectangular')))
            elif entry['kind'] in ('strip','core','combined') and entry.get('extended'):
                ex=entry['extended']
                from .network_plan import draw_column_section
                supports=ex.get('supports',[])
                for support in supports:
                    sx,sy=plan_point(entry,self.node_coordinates,float(support.get('x',0.)),float(support.get('y',0.)))
                    physical=self.node_coordinates.get(str(support.get('node','')))
                    if physical:
                        # A secção deve ficar CENTRADA no nó físico azul.
                        # Divergências entre o modelo local e o nó são auditadas
                        # na vista, sem modificar a posição de cálculo.
                        px_real,py_real=float(physical['x']),float(physical['y'])
                        if math.hypot(px_real-sx,py_real-sy)>.02:
                            c.create_line(*P(sx,sy),*P(px_real,py_real),
                                          fill='#ba4533',dash=(3,3),width=2,
                                          tags=('support-origin-mismatch',))
                        sx,sy=px_real,py_real
                    draw_column_section(c,P,sx,sy,float(support.get('bx') or 0),
                        float(support.get('ly') or 0),str(support.get('shape','rectangular')))
                for sp in entry.get('confirmed_point_supports',[]):
                    co=self.node_coordinates.get(sp['node'])
                    if co:draw_column_section(c,P,float(co['x']),float(co['y']),sp['bx'],sp['ly'],sp['shape'])
                # Um nó Pinned com reacção também pode ser um nó de parede.
                # Os nós definidos em fundações corridas/núcleos e os pontos
                # sobre os seus eixos originais NÃO são pilares desconhecidos.
                # Apenas sinalizar apoios pontuais independentes, sem secção.
                if B>0 and L>0 and not supports:
                    from .site_plan_annotations import unknown_point_support_nodes
                    imported={str(r.node) for r in self.reaction_rows}
                    linear_ids=(set(str(n) for n in self.linear_actions_catalog.eligible)
                                if self.linear_actions_catalog else set())
                    if entry['kind'] in ('strip','core') and all('z' in (self.node_coordinates.get(n) or {}) for n in entry['nodes']):
                        from .point_supports import candidates
                        try:point_ids=candidates(entry,self.foundation_registry,self.node_coordinates,imported,linear_ids)
                        except (ValueError,TypeError,KeyError):point_ids=()
                        point_ids=[n for n in point_ids if n not in {r['node'] for r in entry.get('confirmed_point_supports',[])}]
                    else:
                        point_ids=unknown_point_support_nodes(entry,self.foundation_registry,self.node_coordinates,imported,linear_ids=linear_ids)
                    for node in point_ids:
                        row=self.node_coordinates[node]
                        xx,yy=P(float(row['x']),float(row['y']))
                        c.create_rectangle(xx-6,yy-6,xx+6,yy+6,
                            outline='#b47521',dash=(2,2),width=2,
                            tags=('column-undefined',))
                        c.create_text(xx+7,yy-9,anchor='w',text='pilar? '+node,
                                      fill='#946522',font=('Segoe UI',8),
                                      tags=('column-undefined-label',))
            if entry['kind'] in ('strip','core') and entry.get('extended',{}).get('walls'):
                try:
                    walls=extended.ExtendedProject.from_dict(entry['extended']).walls
                    def wall_P(lx,ly):
                        return P(*plan_point(entry,self.node_coordinates,lx,ly))
                    # Visualização física, sem a translação artificial da v1.87.1.
                    # Uma excentricidade CONFIRMADA é uma geometria intencional,
                    # não um erro a reparar: eixo guardado = eixo resistente.
                    draw_wall_network(c,walls,wall_P,fill='#b5d9d7',outline='#16736f')
                    audit=physical_wall_eccentricity(entry,self.node_coordinates,walls)
                    if audit and audit.get('connector'):
                        (nx,ny),(wx,wy),_ = audit['connector']
                        c.create_line(*wall_P(nx,ny),*wall_P(wx,wy),
                            fill='#b57429',dash=(3,3),width=2,
                            tags=('physical-wall-eccentricity',))
                        label=('confirmada' if audit['confirmed'] else 'por validar')
                        c.create_text(px,py+17,anchor='n',
                            text=f"Parede excêntrica {audit['distance_m']:.3f} m ({label})",
                            fill='#83501c',font=('Segoe UI',8),
                            tags=('physical-wall-eccentricity-label',))
                    elif audit and audit['status']=='stale':
                        c.create_text(px,py+17,anchor='n',
                            text='Confirmação de excentricidade desactualizada',
                            fill='#b44534',font=('Segoe UI',8),
                            tags=('stale-wall-eccentricity-label',))
                    elif audit is None:
                        # Desfasamentos NÃO uniformes são investigados, nunca
                        # corrigidos à força no desenho.
                        mismatches=[n for n,lx,ly in preview_source_points(entry,self.node_coordinates)
                                    if distance_to_wall_axis(lx,ly,walls)>.025]
                        if mismatches:
                            c.create_text(px,py+18,anchor='n',
                                text='Rever origem da parede/nó: '+', '.join(mismatches[:4]),
                                fill='#b44534',font=('Segoe UI',8),
                                tags=('wall-origin-mismatch',))
                except (ValueError,TypeError,KeyError):pass
            elif len(located)>1:
                pts=[P(t['x'],t['y']) for t in located]
                c.create_line(*[v for pt in pts for v in pt],fill='#299a87',width=2)
            if 0<px<W and 0<py<H:c.create_text(px,py-19,text=entry['name'],fill='#114b68',font=('Segoe UI',9,'bold'),tags=('foundation-label',))
        from .site_plan_geometry import order_plan_layers
        order_plan_layers(c)
        for n in ids:
            row=self.node_coordinates[n];px,py=P(row['x'],row['y'])
            if not -8<=px<=W+8 or not -8<=py<=H+8:continue
            is_sel=n in self._plan_selected_nodes
            hovered=n==self._plan_hover_id
            rad=6 if is_sel else 5 if hovered else 3
            c.create_oval(px-rad,py-rad,px+rad,py+rad,
                          fill='#236e9e',outline='#e38a34' if is_sel else '',
                          width=2 if is_sel else 1,
                          tags=('physical-node','selected-physical-node') if is_sel else ('physical-node',))
            self._plan_points_screen[n]=(px,py)
            if (is_sel and len(self._plan_selected_nodes)<=12) or hovered or len(ids)<=25:
                c.create_text(px+7,py-8,text=n,anchor='sw',fill='#23445b',font=('Segoe UI',9))
        c.create_rectangle(0,0,W,26,fill='#e8f2fa',outline='')
        c.create_text(10,13,text=f'{len(ids)} nós  ·  {len(self.foundation_registry)} fundações  ·  zoom {self._plan_zoom:.2f}×',
                      fill='#254861',anchor='w',font=('Segoe UI',9,'bold'))
        if self._plan_hover_id and self._plan_hover_id in self.node_coordinates:
            p=self.node_coordinates[self._plan_hover_id]
            tool=f'Nó {self._plan_hover_id}   X {p["x"]:.2f} m   Y {p["y"]:.2f} m'
            c.create_rectangle(max(0,W-265),32,W-8,55,fill='#ffffff',outline='#b8d4e4')
            c.create_text(W-14,43,text=tool,anchor='e',fill='#143a56',font=('Segoe UI',9))
        c.create_rectangle(5,H-25,275,H-3,fill='#ffffff',outline='#d5e1ea')
        c.create_oval(12,H-19,20,H-11,fill='#236e9e',outline='')
        c.create_text(26,H-15,text='Nó',anchor='w',fill='#49647c',font=('Segoe UI',8))
        c.create_oval(76,H-19,84,H-11,fill='#236e9e',outline='#e38a34',width=2)
        c.create_text(90,H-15,text='Selecionado (anel)',anchor='w',fill='#49647c',font=('Segoe UI',8))
        c.create_rectangle(172,H-19,186,H-11,outline='#208174')
        c.create_text(192,H-15,text='Fundação',anchor='w',fill='#49647c',font=('Segoe UI',8))
        c.create_text(292,H-15,text='Pilar: secção do cadastro | eixo parede: verde | nó importado: azul',
                      anchor='w',fill='#49647c',font=('Segoe UI',8))
        self.plan_selection.set('Seleção: '+(', '.join(self._plan_selected_nodes) if self._plan_selected_nodes else 'nenhum nó'))

    def _site_hover(self,event):
        if not self._plan_points_screen:return
        target=None;distance=11**2
        for node,(x,y) in self._plan_points_screen.items():
            d=(event.x-x)**2+(event.y-y)**2
            if d<distance:distance=d;target=node
        if self._plan_hover_id!=target:
            self._plan_hover_id=target
            self._schedule_site_plan()

    def _site_clear_hover(self):
        if self._plan_hover_id is not None:
            self._plan_hover_id=None;self._schedule_site_plan()

    def _site_click(self,event):
        nearest=None;dmin=14.0**2
        for n,(x,y) in self._plan_points_screen.items():
            dd=(event.x-x)**2+(event.y-y)**2
            if dd<dmin:nearest=n;dmin=dd
        if nearest is None:return
        multi=bool(event.state & 0x0004)
        if not multi:self._plan_selected_nodes=[nearest]
        elif nearest in self._plan_selected_nodes:self._plan_selected_nodes.remove(nearest)
        else:self._plan_selected_nodes.append(nearest)
        self._schedule_site_plan()

    def _site_pan_start(self,event):self._plan_drag=(event.x,event.y,self._plan_pan)

    def _site_pan_move(self,event):
        if not hasattr(self,'_plan_drag'):return
        x,y,old=self._plan_drag
        self._plan_pan=(old[0]+event.x-x,old[1]+event.y-y)
        self._schedule_site_plan()

    def _site_zoom(self,factor):
        self._plan_zoom=max(.15,min(50.,self._plan_zoom*factor))
        self._schedule_site_plan()
        return 'break'

    def _site_scroll_zoom(self,event):return self._site_zoom(1.15 if event.delta>0 else 1/1.15)

    def _plan_locate_nodes(self):
        raw=self.plan_search.get().strip()
        ids=[v for v in re.split(r'[;\s,]+',raw) if v]
        if not ids:return
        missing=[v for v in ids if v not in self.node_coordinates]
        if missing:
            messagebox.showerror(APP_NAME,'Nós sem coordenadas: '+', '.join(missing[:20]));return
        self._plan_selected_nodes=list(dict.fromkeys(ids))
        # Mostrar todos para não esconder nós que ainda não têm reações.
        if any(v not in self._plan_filtered_nodes() for v in ids):self.plan_filter.set('Todos os nós')
        self._plan_reset_view()
        self._plan_focus_nodes(ids)

    def _plan_focus_nodes(self,ids):
        coords=[self.node_coordinates[n] for n in ids]
        allrows=[self.node_coordinates[n] for n in self._plan_filtered_nodes()]
        if not allrows:return
        W=max(self.plan_canvas.winfo_width(),240);H=max(self.plan_canvas.winfo_height(),200)
        xmin=min(t['x'] for t in allrows);xmax=max(t['x'] for t in allrows)
        ymin=min(t['y'] for t in allrows);ymax=max(t['y'] for t in allrows)
        xx=[t['x'] for t in coords];yy=[t['y'] for t in coords]
        sx=max(xmax-xmin,.5);sy=max(ymax-ymin,.5)
        desired=max(max(xx)-min(xx),max(yy)-min(yy),3.)
        self._plan_zoom=max(.15,min(50.,min(sx,sy)/desired))
        scale=min((W-62)/sx,(H-62)/sy)*self._plan_zoom
        self._plan_pan=((xmin+xmax)/2-(min(xx)+max(xx))/2,
                        (min(yy)+max(yy))/2-(ymin+ymax)/2)
        self._plan_pan=(self._plan_pan[0]*scale,self._plan_pan[1]*scale)
        self._schedule_site_plan()

    def _refresh_foundation_registry(self):
        if not hasattr(self,'plan_tree'):return
        old_selection=[self.plan_tree.item(i,'values')[0] for i in self.plan_tree.selection() if self.plan_tree.exists(i)]
        for child in self.plan_tree.get_children():self.plan_tree.delete(child)
        filter_text=self.registry_filter.get().strip().casefold() if hasattr(self,'registry_filter') else ''
        advanced=self.show_analysis_models.get() if hasattr(self,'show_analysis_models') else False
        registry=self.foundation_registry
        # Only a current automatic result is allowed to represent a linked pad.
        summaries={}
        project=None
        for e in registry:
            if e['kind']=='network' and role(e)!='alternative' and e.get('calculation'):
                try:
                    candidate=current_component(registry,self.node_coordinates,e)
                    if candidate is None or candidate['network']!=e['network']:continue
                    if project is None:project=self.project_from_gui()
                    if e['calculation'].get('fingerprint')!=foundation_input_fingerprint(project,e):continue
                    for n in member_names(e):summaries[n]=e['calculation']['status']
                except (ValueError,KeyError,AttributeError,tk.TclError):continue
        for i,entry in enumerate(registry):
            if (is_model(entry) or entry['kind']=='strap' or (entry['kind']=='network' and entry['name'].startswith('CONT_AUTO_'))) and not advanced:continue
            if filter_text and filter_text not in (entry['name']+' '+entry['kind']+' '+' '.join(entry['nodes'])).casefold():continue
            title={'isolated':'Isolada','combined':'Dupla','strip':'Corrida','core':'Núcleo','strap':'Importação por rever','network':'Viga 3D'}[entry['kind']]
            last=entry.get('calculation',{}).get('status','Definida')
            nodes=', '.join(entry['nodes'])
            if entry['kind'] in ('isolated','combined','strip','core'):
                linked=connected_sources(registry,entry)
                if linked:last=summaries.get(entry['name'],'Em conjunto')
                elif associated_assemblies(registry,entry['name']):last='Em conjunto'
            elif entry['kind']=='network':
                conf=entry.get('network',{})
                if role(entry)=='automatic':title='Conjunto automático'
                elif role(entry)=='alternative':title='Alternativa'
                elif not conf.get('beams'):title='Continuidade física'
                elif len(conf.get('beams',[]))!=1:title='Conjunto de vigas'
                if len(conf.get('beams',[]))==1:
                    b=conf['beams'][0];nodes=f"{b.get('start','')} — {b.get('end','')}"
                else:nodes=f"{len(conf.get('members',[]))} sap. / {len(conf.get('beams',[]))} VE"
                issues=network_source_issues(conf,registry,self.node_coordinates)
                if issues:last='Rever geometria'
                elif not is_model(entry) and len(connected_sources(registry,entry))>1:
                    states={summaries.get(m['name']) for m in conf.get('members',[])}
                    last=next(iter(states)) if len(states)==1 and None not in states else 'Em conjunto'
            self.plan_tree.insert('', 'end',iid=str(i),values=(entry['name'],title,nodes,last),
                 tags=('failed' if last=='NÃO OK' else 'pending' if last in ('Definida','Em conjunto','Rever geometria','VERIFICAR','BLOQUEADO') else 'calculated',))
            if entry['name'] in old_selection:self.plan_tree.selection_add(str(i))

    def _site_position_wall_base(self,entry=None):
        from .wall_placement import fit_wall_frame,wall_frame_dimensions
        if entry is None:
            selection=self.plan_tree.selection()
            if not selection:
                messagebox.showinfo(APP_NAME,'Selecione primeiro uma sapata corrida ou de núcleo guardada.');return
            entry=self.foundation_registry[int(selection[0])]
        if entry['kind'] not in ('strip','core') or not entry.get('extended',{}).get('walls'):
            messagebox.showwarning(APP_NAME,'Selecione uma fundação com paredes físicas por troço.');return
        try:
            cfg=extended.ExtendedProject.from_dict(entry['extended'])
            align=(entry['kind']=='strip' and messagebox.askyesno('Orientação da sapata',
                'Orientar o comprimento L da base segundo a parede reta?\nNão = manter orientação atual.',parent=self.root))
            minB,minL=wall_frame_dimensions(entry,self.node_coordinates,align)
            if align:
                # Preserve existing width when reasonable; do not silently adopt new dimensions.
                B=max(minB+.20,min(cfg.B,cfg.L));L=max(minL+.20,max(cfg.B,cfg.L))
            else:B,L=cfg.B,cfg.L
            pts=[(x,y) for w in cfg.walls for x,y in ((w.x1,w.y1),(w.x2,w.y2))]
            ex0=(min(x for x,y in pts)+max(x for x,y in pts))/2 if not align else 0.0
            ey0=(min(y for x,y in pts)+max(y for x,y in pts))/2 if not align else 0.0
            raw=simpledialog.askstring('Implantação da sapata',
                'Introduza B; L; eX; eY (m), separados por ponto e vírgula.\n'
                f'Contorno mínimo centrado: B={minB:.3f}; L={minL:.3f} m.\n'
                'eX/eY = centro dos eixos da parede relativamente ao centro da base.\n'
                'Na corrida alinhada, eX é transversal; eY é longitudinal.\n'
                'Os nós e as paredes permanecem nas posições globais originais.\n'
                'Exemplo: 1.50; 5.20; 0.30; 0.00',
                initialvalue=f'{B:.3f}; {L:.3f}; {ex0:.3f}; {ey0:.3f}',parent=self.root)
            if raw is None:return
            vals=[float(v.strip().replace(',','.')) for v in raw.split(';')]
            if len(vals)!=4:raise ValueError('Introduza quatro valores: B; L; eX; eY.')
            out=fit_wall_frame(entry,self.node_coordinates,align=align,B=vals[0],L=vals[1],ex=vals[2],ey=vals[3])
            if not messagebox.askyesno('Confirmar implantação',
                f'Base {out.B:.3f} × {out.L:.3f} m; rotação X local {out.frame["angle_deg"]:.2f}°.\n'
                'O eixo físico da parede é preservado. Os cálculos existentes serão invalidados. Confirmar?',parent=self.root):return
            entry['extended']=out.to_dict();entry.pop('calculation',None)
            # A confirmação nó–parede antiga estava expressa no referencial anterior.
            entry.pop('wall_axis_eccentricity',None)
            invalidate_dependent_assemblies(self.foundation_registry,entry['name'])
            self.extended_result=None;self.network_result=None;self._extended_inputs_snapshot=None
            self._site_load_registered(entry=entry)
            self._refresh_foundation_registry();self._schedule_site_plan()
            self.status_var.set(f'{entry["name"]}: implantação atualizada; recalcular e guardar projeto.')
        except (ValueError,TypeError,KeyError,CalculationError,extended.ExtendedInputError) as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _site_confirm_wall_eccentricity(self):
        """Regista confirmação EXPLÍCITA da implantação, nunca dos momentos.

        A parede mantém os segmentos físicos guardados; o utilizador valida
        exclusivamente o desfasamento de implantação em relação aos IDs fonte.
        """
        selection=self.plan_tree.selection()
        if not selection:
            messagebox.showinfo(APP_NAME,'Seleccione uma sapata corrida ou de núcleo no cadastro.',parent=self.root)
            return
        entry=self.foundation_registry[int(selection[0])]
        if entry['kind'] not in ('strip','core') or not entry.get('extended',{}).get('walls'):
            messagebox.showinfo(APP_NAME,'Esta operação exige uma sapata com troços de parede definidos.',parent=self.root)
            return
        try:
            walls=extended.ExtendedProject.from_dict(entry['extended']).walls
            audit=physical_wall_eccentricity(entry,self.node_coordinates,walls)
        except (ValueError,KeyError,TypeError,extended.ExtendedInputError) as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root);return
        if not audit or audit.get('dx_m') is None:
            messagebox.showinfo(APP_NAME,'Não foi identificada uma excentricidade uniforme verificável '
                                'entre os troços guardados e os respectivos IDs de origem.',parent=self.root)
            return
        dx,dy=audit['dx_m'],audit['dy_m']
        if not messagebox.askyesno(APP_NAME,
                f"{entry['name']}: confirmar parede excêntrica?\n\n"
                f"Nó → parede: ΔX={dx:+.3f} m; ΔY={dy:+.3f} m\n"
                f"Distância={audit['distance_m']:.3f} m.\n\n"
                'Esta confirmação é apenas GEOMÉTRICA. Não confirma se os '
                'momentos importados se referem ao nó ou ao eixo da parede. '
                'Não será acrescentado qualquer momento automaticamente.',
                parent=self.root):
            return
        entry['wall_axis_eccentricity']={
            'confirmed':True,'dx_m':dx,'dy_m':dy,
            'actions_reference':'unverified',
            'source':'Implantação física confirmada pelo projectista na interface'}
        self._refresh_foundation_registry();self._schedule_site_plan()
        self.status_var.set(f"{entry['name']}: excentricidade física confirmada; "
                            'referencial das reacções permanece por verificar. Guarde o projecto.')

    def _site_rename_registered(self):
        selection=self.plan_tree.selection()
        if not selection:
            messagebox.showwarning(APP_NAME,'Selecione uma fundação da lista para alterar a designação.')
            return
        index=int(selection[0]);entry=self.foundation_registry[index]
        proposed=simpledialog.askstring('Renomear fundação',
            f'Designação da fundação {entry["name"]}:',
            initialvalue=entry['name'],parent=self.root)
        if proposed is None:return
        if role(entry)=='automatic':
            messagebox.showinfo(APP_NAME,'O conjunto automático não necessita de designação. Renomeie as sapatas ou vigas.');return
        old_name=entry['name']
        try:
            new_entries,new_mapping=rename_registered_foundation(
                self.foundation_registry,index,proposed,self.node_foundation_names)
        except (ValueError,CalculationError) as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        self.foundation_registry=new_entries
        self.node_foundation_names=new_mapping
        # Manter referências legíveis nos conjuntos existentes depois da renomeação.
        touched=rename_network_member_references(self.foundation_registry,old_name,proposed.strip())
        for network in self.foundation_registry:
            if network['name'] in touched:
                network['network']=sign_network_sources(network['network'],
                    self.foundation_registry,self.node_coordinates)
        name=self.foundation_registry[index]['name']
        renamed=self.foundation_registry[index]
        if renamed['kind']=='network' and role(renamed)=='source' and len(renamed['network'].get('beams',[]))==1:
            renamed['network']['beams'][0]['name']=name
            renamed.pop('calculation',None)
        if str(self.plan_name.get()).strip()==old_name:self.plan_name.set(name)
        if str(self.vars['foundation_name'].get()).strip()==old_name:
            self.vars['foundation_name'].set(name)
        if str(self.ext_vars['name'].get()).strip()==old_name:
            self.ext_vars['name'].set(name)
        # Eventuais relatórios em memória ainda têm o nome antigo.
        self.result=None;self.extended_result=None;self.strap_result=None
        self._refresh_foundation_registry()
        if str(index) in self.plan_tree.get_children():
            self.plan_tree.selection_set(str(index));self.plan_tree.see(str(index))
        self._schedule_site_plan()
        self.status_var.set(f'Fundação {old_name} renomeada para {name}. Guarde o projeto (Ctrl+S).')

    def _site_register(self,kind):
        ids=list(self._plan_selected_nodes)
        if len(ids)>=2 and any(abs(self.node_coordinates[n]['z']-self.node_coordinates[ids[0]]['z'])>0.02 for n in ids):
            messagebox.showerror(APP_NAME,'Os nós estão em cotas Z diferentes (mais de 0,02 m). Confirme o plano da fundação.');return
        if (not ids or (kind=='isolated' and len(ids)!=1) or
            (kind in ('combined','strap') and len(ids)!=2) or
            (kind=='strip' and len(ids)<1)):
            messagebox.showwarning(APP_NAME,'Selecione '+('um nó.' if kind=='isolated' else 'dois nós diferentes.' if kind in ('combined','strap') else 'pelo menos um nó.'))
            return
        name=self.plan_name.get().strip()
        if not name:
            messagebox.showwarning(APP_NAME,'Indique uma designação única para a fundação (ex.: S21, SD03, VE01).');return
        if any(e['name'].casefold()==name.casefold() for e in self.foundation_registry):
            messagebox.showerror(APP_NAME,'Já existe uma fundação com esse nome. Carregue-a ou escolha outro nome.');return
        overlapping=[e['name'] for e in self.foundation_registry if set(ids).intersection(e['nodes'])]
        if overlapping and not messagebox.askyesno(APP_NAME,
                f'Os nós selecionados já estão associados a: {", ".join(overlapping[:6])}.\n'
                'Deseja criar uma solução alternativa? Evite contabilizar as mesmas reações em fundações simultâneas.'):
            return
        entry={'name':name,'kind':kind,'nodes':ids}
        if kind=='isolated':
            g=self.project_from_gui().geometry
            entry['geometry']=asdict(g)
            self.node_foundation_names[ids[0]]=name
            self.vars['reaction.selected_node'].set(ids[0])
            self.vars['foundation_name'].set(name)
            self.foundation_type_var.set('Sapata isolada')
            self._show_foundation_form()
        elif kind=='strip':
            # Criar a geometria base; as cargas por metro têm de ser fornecidas
            # explicitamente e não inferidas automaticamente dos nós da parede.
            ext=self._extended_config_from_gui()
            ext.kind='strip';ext.name=name
            if len(ids)>1:
                try:
                    placement=strip_axis_from_nodes(ids,self.node_coordinates)
                except (CalculationError,ValueError) as exc:
                    messagebox.showerror(APP_NAME,str(exc));return
                ext.L=max(ext.L,placement['length_m']+.60)
                entry['placement']=placement
            # Uma nova fundação no cadastro não herda ações/parede da última
            # ficha aberta (prevenção de dupla contagem entre fundações).
            ext.line_cases=[]
            ext.core_line_cases={}
            ext.allow_split_segments=False
            ext.walls=[]
            ext.line_source_id=''
            ext.wall_y=0.0
            ext.wall_length=0.0
            self.linear_selected_paths=[]
            self._load_extended_config(ext)
            self.ext_vars['name'].set(name)
            self.foundation_type_var.set('Sapata corrida');self._show_foundation_form()
            entry['extended']=ext.to_dict()
        elif kind in ('combined','core'):
            # Secções de pilares e contornos de paredes são SEMPRE definidos pelo utilizador.
            if kind=='combined':
                sizes={}
                for node in ids:
                    answer=simpledialog.askstring('Secção de pilar '+node,
                             f'Pilar {node}: bx;ly ou CIRC;diâmetro [m]',parent=self.root)
                    if answer is None:return
                    parts=[z.strip() for z in answer.split(';')]
                    try:
                        if len(parts)==2 and parts[0].upper()=='CIRC':
                            size=float(parts[1].replace(',','.'));sizes[node]=(size,size,'circular')
                        elif len(parts)==2:
                            sizes[node]=(float(parts[0].replace(',','.')),float(parts[1].replace(',','.')),'rectangular')
                        else:raise ValueError
                        if min(sizes[node][:2])<=0:raise ValueError
                    except ValueError:
                        messagebox.showerror(APP_NAME,f'Nó {node}: secção inválida.');return
                supports,origin=supports_from_global_nodes(ids,self.node_coordinates,sizes)
                # Dimensionamento inicial geométrico: é proposta, não dimensionamento.
                minB=2*max(abs(t.x)+t.bx/2 for t in supports)
                minL=2*max(abs(t.y)+t.ly/2 for t in supports)
                B=max(minB+.5,float(self.ext_vars['B'].get().replace(',','.')))
                L=max(minL+.5,float(self.ext_vars['L'].get().replace(',','.')))
                self.ext_vars['B'].set(f'{B:.3f}');self.ext_vars['L'].set(f'{L:.3f}')
                self.ext_supports_text.delete('1.0','end')
                self.ext_supports_text.insert('1.0','\n'.join(format_support(t) for t in supports))
            else:
                # Nós do núcleo podem não coincidir com o contorno das paredes.
                coords=[self.node_coordinates[n] for n in ids]
                ox=sum(t['x'] for t in coords)/len(coords);oy=sum(t['y'] for t in coords)/len(coords)
                existing={p.node:p for p in extended.parse_supports(self.ext_supports_text.get('1.0','end'))}
                sizes={}
                for node in ids:
                    if node in existing:
                        o=existing[node];sizes[node]=(o.bx,o.ly,o.shape);continue
                    answer=simpledialog.askstring('Secção no núcleo — nó '+node,
                            f'Nó {node}: indique bx;ly ou CIRC;diâmetro [m].\n'
                            'A posição do nó não permite inferir o contorno da parede.',parent=self.root)
                    if answer is None:return
                    fields=[v.strip() for v in answer.split(';')]
                    try:
                        if len(fields)==2 and fields[0].upper()=='CIRC':
                            dia=float(fields[1].replace(',','.'));sizes[node]=(dia,dia,'circular')
                        elif len(fields)==2:
                            sizes[node]=(float(fields[0].replace(',','.')),float(fields[1].replace(',','.')),'rectangular')
                        else:raise ValueError
                        if not all(math.isfinite(v) and v>0 for v in sizes[node][:2]):raise ValueError
                    except ValueError:
                        messagebox.showerror(APP_NAME,f'Nó {node}: secção inválida.');return
                supports=[extended.ColumnSupport(node,self.node_coordinates[node]['x']-ox,
                          self.node_coordinates[node]['y']-oy,*sizes[node]) for node in ids]
                self.ext_supports_text.delete('1.0','end')
                self.ext_supports_text.insert('1.0','\n'.join(format_support(t) for t in supports))
                messagebox.showinfo(APP_NAME,'Os nós do núcleo foram posicionados. Confirme as secções e defina MANUALMENTE os troços de parede; não são inferidos dos nós.')
            self.ext_vars['name'].set(name)
            self.ext_kind_var.set(kind)
            self.foundation_type_var.set('Sapata dupla' if kind=='combined' else 'Sapata de núcleo')
            self._show_foundation_form()
            try:entry['extended']=self._extended_config_from_gui().to_dict()
            except Exception:pass
        elif kind=='strap':
            ordered=list(ids)
            default=StrapModel(name,ordered[0],ordered[1])
            try:
                default, reuse_notes=strap_from_existing_pads(default,self.foundation_registry,self.node_coordinates)
            except ValueError as exc:
                messagebox.showerror(APP_NAME,str(exc));return
            if reuse_notes:
                messagebox.showinfo(APP_NAME,'Dimensões existentes reutilizadas como proposta inicial.\n\n'+'\n'.join(reuse_notes))
            model=self._edit_strap_model(default)
            if model is None:return
            try:_strap_reactions_geometry(model,self.node_coordinates)
            except ExtendedInputError as exc:messagebox.showerror(APP_NAME,str(exc));return
            entry['strap']=model.to_dict()
        else:raise CalculationError('Tipo de fundação não suportado.')
        self.foundation_registry=validate_foundation_registry(self.foundation_registry+[entry])
        self.extended_result=None;self._extended_inputs_snapshot=None;self.result=None;self.batch_result=None
        self._refresh_foundation_registry();self._schedule_site_plan()
        self.status_var.set(f'{name}: associada aos nós '+', '.join(ids)+' — guarde o projeto para conservar a fundação.')
        messagebox.showinfo(APP_NAME,f'Fundação {name} criada no cadastro.\nGuarde o projeto (Ctrl+S).\nO registo não comprova resistência estrutural nem geotécnica.')

    def _site_select_registered(self,_event=None):
        selection=self.plan_tree.selection()
        if hasattr(self,'explicit_model_button'):
            self.explicit_model_button.configure(state='normal' if selection and self.foundation_registry[int(selection[0])]['kind']=='network' else 'disabled')
        if not selection:return
        entry=self.foundation_registry[int(selection[0])]
        self._plan_selected_nodes=list(entry['nodes'])
        self.plan_name.set(entry['name'])
        if entry['kind'] in ('isolated','combined','strip','core'):
            linked=connected_sources(self.foundation_registry,entry)
            if linked:
                members={n for e in linked for n in member_names(e)}
                beams={str(b.get('name')) for e in linked for b in e['network'].get('beams',[])}
                self.status_var.set(f'{entry["name"]}: conjunto ligado — {len(members)} sapatas, {len(beams)} vigas. Clique Calcular.')
        if all(n in self.node_coordinates for n in entry['nodes']):self._plan_focus_nodes(entry['nodes'])
        else:self._schedule_site_plan()

    def _site_load_registered(self, entry=None):
        if entry is None:
            selection=self.plan_tree.selection()
            if not selection:return
            entry=self.foundation_registry[int(selection[0])]
        if entry['kind']=='network':
            if role(entry)=='automatic':
                messagebox.showinfo(APP_NAME,'Este conjunto é gerado automaticamente. Edite as sapatas e as vigas de origem.');return
            updated=self._edit_network(entry.get('network'))
            if updated is not None:
                if updated['name']!=entry['name']:
                    messagebox.showerror(APP_NAME,
                        'Para alterar a designação da rede utilize Renomear no cadastro.')
                    return
                try:
                    updated=sign_network_sources(updated,self.foundation_registry,self.node_coordinates)
                except ValueError as exc:
                    messagebox.showerror(APP_NAME,str(exc));return
                if role(entry)=='alternative':updated['workflow_role']='alternative'
                # Preserve atomicity if any connected source must also receive a new ks.
                from .vertical_estimate import apply_component_estimates
                prior=entry['network'].get('ks_estimates',{})
                changed={n:v for n,v in updated.get('ks_estimates',{}).items() if prior.get(n)!=v}
                candidate=copy.deepcopy(self.foundation_registry)
                item=next(e for e in candidate if e['name']==entry['name'])
                item['network']=updated;item.pop('calculation',None)
                byname={e['name']:e for e in candidate}
                item['nodes']=list(dict.fromkeys(n for member in updated['members'] for n in byname[member['name']]['nodes']))
                try:
                    if changed and role(item)!='alternative':
                        apply_component_estimates(candidate,self.node_coordinates,item,changed)
                    self.foundation_registry=validate_foundation_registry(candidate)
                except ValueError as exc:messagebox.showerror(APP_NAME,str(exc));return
                self.network_result=None
                self._refresh_foundation_registry();self._schedule_site_plan()
                self.status_var.set('Rede actualizada; clique Calcular seleccionado. Guarde o projecto.')
            return
        if entry['kind']=='isolated':
            self.foundation_type_var.set('Sapata isolada');self._show_foundation_form()
            for k,v in entry.get('geometry',{}).items():
                if f'geo.{k}' in self.vars:
                    self.vars[f'geo.{k}'].set(v)
            node=entry['nodes'][0]
            self.vars['reaction.selected_node'].set(node)
            self.vars['foundation_name'].set(entry['name'])
            self.result=None
        elif entry['kind'] in ('combined','core','strip'):
            if 'extended' in entry:
                self._load_extended_config(extended.ExtendedProject.from_dict(entry['extended']))
            self.linear_selected_paths=[dict(v) for v in entry.get('linear_paths',[])]
            self.ext_vars['name'].set(entry['name'])
            self.foundation_type_var.set({'combined':'Sapata dupla','core':'Sapata de núcleo','strip':'Sapata corrida'}[entry['kind']])
            self._show_foundation_form()
            self.extended_result=None;self._extended_inputs_snapshot=None
        else:
            messagebox.showinfo(APP_NAME,'Ligação de formato anterior: recrie a viga no editor espacial OpenSeesPy 3D. A definição original foi preservada.');return
        self._navigate('geometry')
        self.status_var.set(f'Fundação carregada: {entry["name"]}. Recalcule antes de exportar.')

    def _site_update_active_registry(self) -> bool:
        """One commit path for the form, calculation and saving."""
        try:return self._commit_geometry_materials(allow_create=False)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc),parent=self.root);return False

    def _site_view_cached_result(self):
        selection=self.plan_tree.selection()
        if not selection:return
        entry=self.foundation_registry[int(selection[0])]
        from .session_results import prune_results
        try:
            project=self.project_from_gui()
            self._whole_results=prune_results(project,self._whole_results)
            self.foundation_registry=project.foundation_registry
            self._refresh_project_result_rows()
            self._reset_project_filters()
            for iid,key in self._whole_row_jobs.items():
                job=self._whole_results[key]
                if (entry['name']==key and entry['kind']=='network') or str(self.project_results_tree.item(iid,'values')[0])==entry['name']:
                    self.project_results_tree.selection_set(iid);self.project_results_tree.see(iid)
                    self._navigate('results');self.results_mode_tabs.select(self.project_results_frame)
                    self._show_whole_selection();return
            messagebox.showinfo(APP_NAME,'Não existe um resultado atual deste modelo nesta sessão. Calcule a seleção.',parent=self.root)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _site_update_selected(self):
        selection=self.plan_tree.selection()
        if not selection:return
        item=self.foundation_registry[int(selection[0])]
        typ=FOUNDATION_TYPES.get(self.foundation_type_var.get(),'isolated')
        name=(str(self.vars['foundation_name'].get()).strip() if typ=='isolated'
              else str(self.ext_vars['name'].get()).strip())
        if typ!=item['kind'] or name!=item['name']:
            messagebox.showwarning(APP_NAME,'Carregue primeiro a fundação selecionada e mantenha o seu nome antes de atualizar.')
            return
        if not self._site_update_active_registry():return
        self._schedule_site_plan()
        self.status_var.set(f"Fundação {name}: geometria atualizada no cadastro. Guarde o projeto (Ctrl+S).")

    def _site_sync_connection_geometry(self):
        from .connected_workflow import synchronize_component_geometry
        selection=self.plan_tree.selection()
        if not selection:return
        entry=self.foundation_registry[int(selection[0])]
        if not messagebox.askyesno(APP_NAME,'Atualizar a geometria das sapatas corridas rodadas nas ligações físicas, segundo o cadastro atual? Os extremos das vigas serão verificados; não se altera a geometria da sapata nem as ações.',parent=self.root):return
        try:
            changed=synchronize_component_geometry(self.foundation_registry,self.node_coordinates,entry)
            self.network_result=None;self._network_calculation_snapshot=None;self._network_display_result=None
            self._refresh_foundation_registry();self._schedule_site_plan();self.status_var.set(f'{len(changed)} ligações sincronizadas. Recalcule o conjunto.')
        except (ValueError,TypeError,KeyError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _site_estimate_vertical(self):
        from .vertical_dialog import estimate_ks_dialog
        from .vertical_estimate import apply_component_estimates
        from .network_catalog import proposed_pad_geometry
        if self._network_calculation_busy or self._network_mesh_busy or (self._project_export_worker is not None and self._project_export_worker.is_alive()):
            messagebox.showwarning(APP_NAME,'Conclua primeiro o cálculo ou exportação em curso.');return
        try:
            selection=self.plan_tree.selection() if hasattr(self,'plan_tree') else ()
            entry=self.foundation_registry[int(selection[0])] if selection else None
            sources=connected_sources(self.foundation_registry,entry) if entry else []
            members={}
            if sources:
                for e in sources:
                    for m in e['network']['members']:
                        if m['name'] in members and any(members[m['name']].get(k)!=m.get(k) for k in ('B','L','ks_kN_m3')):
                            raise ValueError(f'{m["name"]}: propriedades divergentes; confirme as ligações.')
                        members[m['name']]=m
            else:
                # In the terrain tab or an unconnected footing, the calculator
                # is useful as a study. It must not pretend ks is a global soil input.
                for e in self.foundation_registry:
                    if e['kind'] not in ('isolated','combined','strip','core'):continue
                    try:m=asdict(proposed_pad_geometry(e,self.node_coordinates));members[e['name']]=m
                    except (ValueError,KeyError):continue
                if not members:
                    members={'Geometria atual':dict(name='Geometria atual',B=self._float('geo.B'),L=self._float('geo.L'))}
            vals=estimate_ks_dialog(self.root,list(members.values()),q_hint=self._soil_reference_hints()[0],w_hint=self._soil_reference_hints()[1],selected=entry['name'] if entry else None)
            if vals is None:return
            if not sources:
                messagebox.showinfo(APP_NAME,'Estimativa de estudo (sem alteração ao projeto):\n'+'\n'.join(f'{n}: {v["ks_kN_m3"]:.2f} kN/m³' for n,v in vals.items())+'\nSelecione uma sapata ligada a vigas para aplicar ao modelo.',parent=self.root);return
            if not messagebox.askyesno(APP_NAME,'Aplicar ks a todas as ocorrências das fundações selecionadas nas ligações físicas?\nOs resultados anteriores serão invalidados. Reveja também μ e kt: uma estimativa tangencial anterior pode deixar de ser válida.',parent=self.root):return
            count=apply_component_estimates(self.foundation_registry,self.node_coordinates,entry,vals)
            self.network_result=None;self._network_calculation_snapshot=None;self._network_display_result=None
            self._refresh_foundation_registry();self.status_var.set(f'ks atualizado em {count} ligações. Reveja μ e kt e recalcule.')
        except (ValueError,KeyError,TypeError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _site_estimate_component_contact(self):
        selection=self.plan_tree.selection()
        if not selection:return
        entry=self.foundation_registry[int(selection[0])]
        sources=connected_sources(self.foundation_registry,entry)
        if not sources:
            messagebox.showinfo(APP_NAME,'Selecione uma sapata ligada ou uma viga física.');return
        from .interface_dialog import estimate_dialog
        from .interface_estimate import contact_settings
        try:
            ks={}
            for e in sources:
                for m in e['network']['members']:
                    n=m['name'];v=float(m['ks_kN_m3'])
                    if n in ks and abs(ks[n]-v)>1e-8:raise ValueError(f'{n}: ks divergente; harmonize primeiro.')
                    ks[n]=v
            out=estimate_dialog(self.root,ks,self.vars['soil.phi_k_deg'].get())
            if out is None:return
            fr=contact_settings(out)
            if not messagebox.askyesno(APP_NAME,f'Aplicar os parâmetros às {len(sources)} ligações físicas deste conjunto?'):return
            for e in sources:
                e['network']['friction_contact']=dict(fr)
                e.pop('calculation',None)
            self.network_result=None;self._network_calculation_snapshot=None
            self._refresh_foundation_registry();self.status_var.set('Contacto do conjunto atualizado. Recalcule.')
        except ValueError as exc:messagebox.showerror(APP_NAME,str(exc))

    def _site_compose_networks(self):
        """Consolidação por consentimento, sem unir soluções alternativas silenciosamente."""
        registry={e['name']:e for e in self.foundation_registry}
        existing=[e['name'] for e in self.foundation_registry if e['kind']=='network']
        if len(existing)<2:
            messagebox.showinfo(APP_NAME,'Necessárias pelo menos duas redes 3D guardadas.')
            return
        raw=simpledialog.askstring('Consolidar redes de vigas',
             'Introduza os nomes de duas ou mais redes, separados por ;.\n'
             'As redes de origem serão PRESERVADAS.\n\n'
             'Disponíveis: '+', '.join(existing),parent=self.root)
        if raw is None:return
        names=[v.strip() for v in raw.split(';') if v.strip()]
        if len(set(names))!=len(names) or len(names)<2 or any(
                n not in registry or registry[n]['kind']!='network' for n in names):
            messagebox.showerror(APP_NAME,'Indique pelo menos duas redes existentes e distintas.');return
        name=simpledialog.askstring('Novo conjunto',
            'Designação da rede consolidada:',initialvalue='REDE_CONSOLIDADA',parent=self.root)
        if name is None:return
        name=name.strip()
        if not name or any(e['name'].casefold()==name.casefold() for e in self.foundation_registry):
            messagebox.showerror(APP_NAME,'Nome vazio ou já utilizado.');return
        try:
            merged=compose_networks([registry[n]['network'] for n in names],name)
            # Revisão humana obrigatória no editor, incluindo posições de ligação.
            merged=self._edit_network(merged)
            if merged is None:return
            if merged['name']!=name:
                raise ValueError('Para alterar o nome da rede use Renomear depois de guardar.')
            merged=sign_network_sources(merged,self.foundation_registry,self.node_coordinates)
            merged['workflow_role']='alternative'
            nodes=list(dict.fromkeys(node for member in merged['members']
                       for node in registry[member['name']]['nodes']))
            record=dict(name=name,kind='network',nodes=nodes,network=merged)
            self.foundation_registry=validate_foundation_registry(self.foundation_registry+[record])
        except (ValueError,CalculationError,NetworkError,KeyError) as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        self.network_result=None
        self._refresh_foundation_registry();self._schedule_site_plan()
        self.status_var.set(f'{name}: rede consolidada para análise 3D; '
           'redes de origem mantidas como alternativas. Guarde o projecto.')

    def _site_create_equilibrium_beam(self):
        """Single creation workflow for one or many physical beams.

        Two selected nodes prefill a network; otherwise the same editor opens
        empty and supports any number of beam-to-foundation attachments.
        """
        if len(self._plan_selected_nodes)==2:
            return self._site_create_nodal_strap()
        return self._site_create_network()

    def _site_confirm_point_supports(self, foundation_name=None):
        """Store confirmed independent point reactions on the physical foundation."""
        if self._network_calculation_busy or self._network_mesh_busy or self._extended_busy or any(t is not None and t.is_alive() for t in (self._project_export_worker,self._auto_worker,getattr(self,'_batch_worker',None))):
            messagebox.showwarning(APP_NAME,'Conclua primeiro o cálculo ou exportação em curso.');return
        from .point_supports import candidates,clean_points,combined_config
        from .network_catalog import proposed_pad_geometry,_supplemental_points
        selection=self.plan_tree.selection()
        entry=next((e for e in self.foundation_registry if e['name']==foundation_name),None) if foundation_name is not None else (self.foundation_registry[int(selection[0])] if selection else None)
        try:
            project=self.project_from_gui()
            nodal={str(r.node) for r in project.reaction_table.rows if r.active}
            linear={str(r['node']) for r in project.linear_actions.get('rows',[])}
            def ids_for(e):
                return list(dict.fromkeys([*candidates(e,self.foundation_registry,self.node_coordinates,nodal,linear),*(r['node'] for r in e.get('confirmed_point_supports',[]))]))
            selected_nodes=set(map(str,self._plan_selected_nodes))
            valid=entry is not None and entry['kind'] in ('strip','core')
            # A canvas selection may differ from the last highlighted registry row.
            # Never silently bind an extra point to that stale row.
            if foundation_name is None and (not valid or (selected_nodes and not selected_nodes.issubset(set(map(str,entry['nodes']))|set(ids_for(entry))))):
                choices=[]; problems=[]
                for e in self.foundation_registry:
                    if e['kind'] not in ('strip','core'):continue
                    try:
                        ns=ids_for(e)
                        if ns:choices.append((e,ns))
                    except (ValueError,TypeError,KeyError) as exc:problems.append(f"{e['name']}: {exc}")
                if not choices:
                    messagebox.showinfo(APP_NAME,'Não foram encontrados candidatos pontuais independentes nas sapatas corridas ou de núcleo.'+('\n\n'+'\n'.join(problems) if problems else ''),parent=self.root);return
                win=tk.Toplevel(self.root);win.title('Confirmar pilares — selecionar fundação');win.transient(self.root)
                panel=ttk.Frame(win,padding=14);panel.pack(fill='both',expand=True)
                ttk.Label(panel,text='Selecione a fundação cujos pilares pretende confirmar.',wraplength=550).pack(anchor='w',pady=(0,8))
                labels=[f"{e['name']} — {len(ns)} candidato(s) / registado(s)" for e,ns in choices]
                matches=[i for i,(e,ns) in enumerate(choices) if selected_nodes and selected_nodes.issubset(set(map(str,e['nodes']))|set(ns))]
                preferred=matches[0] if len(matches)==1 else None
                picked=tk.StringVar(value=labels[preferred] if preferred is not None else '')
                combo=ttk.Combobox(panel,textvariable=picked,values=labels,state='readonly',width=52);combo.pack(fill='x',pady=4)
                detail=tk.StringVar();ttk.Label(panel,textvariable=detail,wraplength=550).pack(anchor='w',pady=8)
                if problems:ttk.Label(panel,text='Fundações não avaliadas: '+'; '.join(problems),wraplength=550).pack(anchor='w',pady=4)
                buttons=ttk.Frame(panel);buttons.pack(fill='x')
                def proceed():
                    if picked.get() not in labels:return
                    chosen=choices[labels.index(picked.get())][0]['name'];win.destroy();self._site_confirm_point_supports(chosen)
                ttk.Button(buttons,text='Cancelar',command=win.destroy).pack(side='right',padx=5)
                advance=ttk.Button(buttons,text='Continuar',command=proceed);advance.pack(side='right',padx=5)
                def update_choice(_event=None):
                    if picked.get() in labels:
                        detail.set('Nós: '+', '.join(choices[labels.index(picked.get())][1]));advance.state(['!disabled'])
                    else:detail.set('Escolha uma fundação. Nos bordos comuns, confirme cada pilar apenas uma vez.');advance.state(['disabled'])
                combo.bind('<<ComboboxSelected>>',update_choice);update_choice();win.grab_set();win.lift();combo.focus_set();return
            if not valid:
                messagebox.showwarning(APP_NAME,'Selecione uma sapata corrida ou de núcleo no cadastro.',parent=self.root);return
            previous={r['node']:r for r in entry.get('confirmed_point_supports',[])}
            ids=ids_for(entry)
        except (ValueError,KeyError,TypeError,ImportError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root);return
        if not ids:
            messagebox.showinfo(APP_NAME,'Não foram encontrados candidatos pontuais independentes nesta fundação e cota. Reveja as origens das ações.');return
        win=tk.Toplevel(self.root);win.title('Confirmar pilares — '+entry['name']);win.transient(self.root);win.geometry('860x520')
        outer=ttk.Frame(win,padding=12);outer.pack(fill='both',expand=True)
        ttk.Label(outer,text='Pilares adicionais · '+entry['name'],style='Section.TLabel').pack(anchor='w')
        ttk.Label(outer,text='Confirme apenas pilares reais cujas reações nodais NÃO estejam incluídas nas reações lineares. Indique a origem (modelo, ficheiro ou referência; sem mínimo de caracteres). A declaração abaixo confirma a independência; a referência por si só não a demonstra. Secções em metros. A secção é cadastral; punçoamento e regiões D continuam por verificar. Cálculo misto disponível nos conjuntos 3D.',wraplength=790).pack(anchor='w',pady=6)
        table=ScrollableFrame(outer,fit_width=True);table.pack(fill='both',expand=True)
        fields=[]
        for col,label in enumerate(('Incluir nó','Secção','bx / Ø (m)','ly (m)','Origem das ações nodais')):ttk.Label(table.inner,text=label).grid(row=0,column=col,sticky='w',padx=4)
        for i,n in enumerate(ids,1):
            old=previous.get(n,{});checked=tk.BooleanVar(value=bool(old));shape=tk.StringVar(value=old.get('shape','rectangular'));bx=tk.StringVar(value=str(old.get('bx','')));ly=tk.StringVar(value=str(old.get('ly','')));ref=tk.StringVar(value=old.get('independence_reference',''))
            ttk.Checkbutton(table.inner,text=n,variable=checked).grid(row=i,column=0,sticky='w',padx=4,pady=4)
            ttk.Combobox(table.inner,textvariable=shape,values=('rectangular','circular'),state='readonly',width=13).grid(row=i,column=1,padx=4)
            for col,var in ((2,bx),(3,ly),(4,ref)):ttk.Entry(table.inner,textvariable=var,width=12 if col<4 else 42).grid(row=i,column=col,sticky='ew',padx=4)
            fields.append((n,checked,shape,bx,ly,ref))
        table.inner.columnconfigure(4,weight=1)
        confirm=tk.BooleanVar(value=False)
        ttk.Checkbutton(outer,text='Confirmo a identificação dos pilares e a independência das ações nodais.',variable=confirm).pack(anchor='w',pady=5)
        def apply():
            try:
                rows=[]
                if not confirm.get():raise ValueError('Confirme a identificação e independência das ações.')
                for n,use,shape,bx,ly,ref in fields:
                    if not use.get():continue
                    c=self.node_coordinates[n]
                    rows.append(dict(node=n,shape=shape.get(),bx=bx.get().replace(',','.'),ly=ly.get().replace(',','.'),xyz=[c[k] for k in ('x','y','z')],confirmed_independent=True,independence_reference=ref.get()))
                candidate=copy.deepcopy(self.foundation_registry);item=next(e for e in candidate if e['name']==entry['name']);item['confirmed_point_supports']=clean_points(rows)
                project.foundation_registry=candidate
                pad=proposed_pad_geometry(item,self.node_coordinates)
                cfg=combined_config(dict(members=[asdict(pad)],analysis_engine='opensees3d',spatial_load_mode='physical'),candidate,project)
                _supplemental_points(cfg,candidate,project,[pad])
                if any(str(r['node']) in {str(q['node']) for e in candidate if e['kind']=='network' for q in e['network'].get('supplemental_nodal_loads',[])} for r in rows):raise ValueError('Remova a associação pontual antiga da rede antes de confirmar no cadastro.')
                for e in candidate:e.pop('calculation',None)
                self.foundation_registry=validate_foundation_registry(candidate)
                self._whole_results={};self.result=None;self.extended_result=None;self.network_result=None;self.batch_result=None
                self._network_calculation_snapshot=None;self._extended_inputs_snapshot=None;self._network_display_result=None;self.network_mesh_audit=None;self.network_ec2_report=None
                self._refresh_project_result_rows();self.project_results_status.set('Pilares confirmados; recálculo necessário.')
                self._refresh_foundation_registry();self._schedule_site_plan();self.status_var.set(f'{entry["name"]}: {len(rows)} pilares confirmados. Guarde o projeto (Ctrl+S).');win.destroy()
            except (ValueError,TypeError,KeyError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=win)
        buttons=ttk.Frame(outer);buttons.pack(fill='x');ttk.Button(buttons,text='Cancelar',command=win.destroy).pack(side='right',padx=5);ttk.Button(buttons,text='Confirmar pilares',command=apply).pack(side='right',padx=5)
        win.grab_set();win.lift()

    def _site_create_continuity(self):
        """Explicitly declare physical monolithic connections; never infer from touching geometry."""
        candidates=[e for e in self.foundation_registry if e['kind'] in ('isolated','combined','strip','core')]
        if len(candidates)<2:return
        from .network_catalog import proposed_pad_geometry
        from .network_interfaces import common_edge_segments,actual_overlap_area
        from .connected_workflow import inherit_connection_properties
        win=tk.Toplevel(self.root);win.title('Continuidade física de sapatas');win.transient(self.root)
        panel=ttk.Frame(win,padding=14);panel.pack(fill='both',expand=True)
        names=[e['name'] for e in candidates];a=tk.StringVar(value=names[0]);b=tk.StringVar(value=names[1]);
        for label,var in (('Fundação A',a),('Fundação B',b)):
            ttk.Label(panel,text=label).pack(anchor='w');ttk.Combobox(panel,textvariable=var,values=names,state='readonly',width=35).pack(fill='x',pady=3)
        confirm=tk.BooleanVar(value=False)
        ttk.Label(panel,text='Apenas continuidade real de betão/armaduras e cotas compatíveis. Uma interseção não confirma monolitismo. União de áreas coplanares com propriedades compatíveis; contorno oblíquo experimental sujeito a controlo da malha.',wraplength=440).pack(pady=8)
        ttk.Checkbutton(panel,text='Confirmo a continuidade construtiva para análise.',variable=confirm).pack(anchor='w')
        def apply():
            try:
                if a.get()==b.get() or not confirm.get():raise ValueError('Selecione duas sapatas distintas e confirme a continuidade.')
                chosen=[next(e for e in candidates if e['name']==n) for n in (a.get(),b.get())]
                pp=[proposed_pad_geometry(e,self.node_coordinates) for e in chosen]
                name='CONT_'+a.get()+'_'+b.get()
                if any(e['name'].casefold()==name.casefold() for e in self.foundation_registry):raise ValueError('Ligação já registada.')
                cfg=dict(name=name,members=[asdict(p) for p in pp],beams=[],analysis_engine='opensees3d',spatial_load_mode='physical',mesh_nx=8,mesh_ny=4,self_weight_factor=1.,recover_plate_sections=True)
                for m in cfg['members']:m['Ecm_source']='auto'
                cfg=inherit_connection_properties(cfg,self.foundation_registry,self.node_coordinates)
                if actual_overlap_area(*pp)>1e-8:cfg['merged_plate_groups']=[[a.get(),b.get()]]
                elif common_edge_segments(*pp):cfg['continuity_pairs']=[[a.get(),b.get()]]
                else:raise ValueError('Não existe bordo comum ou área sobreposta. Para o vão, defina uma viga de equilíbrio.')
                # Review ks/kt and connection in the advanced editor before saving.
                win.destroy();self._site_create_network(cfg)
            except (ValueError,KeyError,TypeError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=win)
        ttk.Button(panel,text='Configurar ligação…',command=apply).pack(anchor='e',pady=8)
        win.grab_set()

    def _site_create_network(self, config=None):
        new=self._edit_network(config)
        if new is None:return
        try:
            new=sign_network_sources(new,self.foundation_registry,self.node_coordinates)
        except ValueError as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        name=new['name']
        if any(e['name'].casefold()==name.casefold() for e in self.foundation_registry):
            messagebox.showerror(APP_NAME,'Já existe uma entidade com este nome.');return
        # Os nós são referências; as reações são usadas apenas UMA vez por membro.
        byname={e['name']:e for e in self.foundation_registry}
        nodes=list(dict.fromkeys(n for member in new['members'] for n in byname[member['name']]['nodes']))
        record={'name':name,'kind':'network','nodes':nodes,'network':new}
        try:
            candidate=copy.deepcopy(self.foundation_registry)+[record]
            from .vertical_estimate import apply_component_estimates
            if new.get('ks_estimates'):apply_component_estimates(candidate,self.node_coordinates,record,new['ks_estimates'])
            self.foundation_registry=validate_foundation_registry(candidate)
        except (CalculationError,ValueError) as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        self.network_result=None
        self._refresh_foundation_registry();self._schedule_site_plan()
        self.status_var.set(f'{name}: ligação criada. Selecione qualquer sapata ligada e clique Calcular.')

    def _site_create_nodal_strap(self):
        """Uma viga individual = rede física com exactamente duas fundações.

        Utiliza exclusivamente o motor espacial de redes.
        """
        selected=list(self._plan_selected_nodes)
        if len(selected)!=2:
            messagebox.showwarning(APP_NAME,'Seleccione primeiro exactamente dois nós extremos na planta.')
            return
        eligible=[e for e in self.foundation_registry if e['kind'] in ('isolated','combined','strip','core')]
        from .network_catalog import foundation_node_matches,concrete_ecm_mpa
        matches=[];inferred=[]
        for node in selected:
            try:found=foundation_node_matches(node,eligible,self.node_coordinates)
            except NetworkError as exc:messagebox.showerror(APP_NAME,str(exc));return
            if len(found)!=1:
                messagebox.showerror(APP_NAME,f'Nó {node}: associação ambígua ou inexistente; '
                    f'encontradas {[e["name"] for e,_ in found]}. Verifique a implantação e os contornos.')
                return
            matches.append(found[0][0])
            if found[0][1]!='cadastral':inferred.append((node,found[0][0]['name'],found[0][1]))
        if inferred:
            text='\n'.join(f'{n} → {f} ({how})' for n,f,how in inferred)
            if not messagebox.askyesno(APP_NAME,'Associação geométrica proposta, não cadastral:\n'+text+
                '\nConfirma que estes nós estão fisicamente no betão das fundações indicadas? '
                'O rectângulo envolvente não prova o contorno de sapatas curvas.'):
                return
        if matches[0]['name']==matches[1]['name']:
            messagebox.showerror(APP_NAME,'Os extremos da viga devem estar em duas fundações distintas.')
            return
        try:
            pads=[proposed_pad_geometry(e,self.node_coordinates,ks=15000.) for e in matches]
            if abs(float(self.node_coordinates[selected[0]]['z'])-
                   float(self.node_coordinates[selected[1]]['z']))>.02:
                raise NetworkError('Os nós escolhidos apresentam um desnível vertical incompatível.')
        except (NetworkError,KeyError,ValueError) as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        a,b=(e['name'] for e in matches)
        Ecm=concrete_ecm_mpa(self._float('mat.fck'))
        name=f'VE_{a}_{b}'[:88]
        if any(e['name'].casefold()==name.casefold() for e in self.foundation_registry):name=f'{name}_{selected[0]}_{selected[1]}'[:88]
        config=dict(name=name,
                    members=[dict(name=q.name,x=q.x,y=q.y,B=q.B,L=q.L,h=q.h,
                                  ks_kN_m3=q.ks_kN_m3,angle_deg=q.angle_deg,
                                  Ecm_MPa=Ecm,Ecm_source='auto',nu=q.nu) for q in pads],
                    beams=[dict(name=name,start=a,start_node=selected[0],
                                end=b,end_node=selected[1],b=.35,h=.50,Ecm_MPa=Ecm,Ecm_source='auto')],
                    analysis_engine='opensees3d',spatial_load_mode='physical',
                    mesh_nx=8,mesh_ny=4,self_weight_factor=1.)
        # Reuse confirmed common inputs for a newly attached beam when compatible.
        from .connected_workflow import inherit_connection_properties
        config=inherit_connection_properties(config,self.foundation_registry,self.node_coordinates)
        self._site_create_network(config)

    def _edit_network(self,config=None):
        if config and len(config.get('beams',[]))==1 and len(config.get('members',[]))==2 and config.get('analysis_engine')=='opensees3d' and not any(config.get(k) for k in ('merged_plate_groups','embedded_beam_names','continuity_pairs','supplemental_nodal_loads')) and not (config.get('friction_contact') or {}).get('by_pad'):
            from .beam_dialog import edit_beam,ADVANCED
            from .network_dependencies import network_source_issues
            # A stale geometry must be reviewed in the full editor, not blindly re-signed.
            if not config.get('member_source_signatures') or not network_source_issues(config,self.foundation_registry,self.node_coordinates):
                result=edit_beam(self.root,config,self.foundation_registry,self.node_coordinates,self.vars['soil.phi_k_deg'].get(),q_hint=self._soil_reference_hints()[0],w_hint=self._soil_reference_hints()[1])
                if result is not ADVANCED:return result
        return self._edit_network_advanced(config)

    def _edit_network_advanced(self, config=None):
        """Editor de implantação explícita; não inventa vigas nem ks."""
        candidates=[i for i in self.foundation_registry if i['kind'] in ('isolated','combined','strip','core')]
        if len(candidates)<2:
            messagebox.showwarning(APP_NAME,'Crie pelo menos duas fundações no cadastro antes de definir a rede.')
            return None
        win=tk.Toplevel(self.root);win.title('Viga de equilíbrio · OpenSeesPy 3D (1 ou várias vigas)')
        sw,sh=win.winfo_screenwidth(),win.winfo_screenheight()
        win.geometry(f'{min(980,max(660,sw-90))}x{min(820,max(400,sh-110))}')
        win.minsize(530,350);win.transient(self.root)
        # Fixed action footer: saving remains accessible on small displays.
        footer=ttk.Frame(win,padding=(10,4));footer.pack(side='bottom',fill='x')
        scroller=ScrollableFrame(win,fit_width=True)
        scroller.pack(side='top',fill='both',expand=True)
        outer=ttk.Frame(scroller.inner,padding=10)
        outer.pack(fill='both',expand=True)

        ttk.Label(outer,text='VIGA DE EQUILÍBRIO · MODELO ESPACIAL (1 OU VÁRIAS)',style='Title.TLabel').pack(anchor='w')
        ttk.Label(outer,text='Seleccionar as fundações e os pontos de ligação; cada viga pode ligar centros, nós ou coordenadas XY. '
                  'Ks [kN/m³] deve resultar do estudo geotécnico. Esta análise não aprova EC2/EC7.',
                  wraplength=820).pack(anchor='w',pady=(3,6))
        name=tk.StringVar(value=config.get('name','REDE01') if config else 'REDE01')
        weight=tk.StringVar(value=str(config.get('self_weight_factor',1.0)) if config else '1.0')
        fields=ttk.Frame(outer);fields.pack(fill='x')
        ttk.Label(fields,text='Designação:').pack(side='left')
        ttk.Entry(fields,textvariable=name,width=20).pack(side='left',padx=(4,18))
        ttk.Label(fields,text='Coef. peso próprio:').pack(side='left')
        ttk.Entry(fields,textvariable=weight,width=8).pack(side='left',padx=4)
        engine=tk.StringVar(value=config.get('analysis_engine','reduced') if config else 'opensees3d')
        mnx=tk.StringVar(value=str(config.get('mesh_nx',8)) if config else '8')
        mny=tk.StringVar(value=str(config.get('mesh_ny',4)) if config else '4')
        modelrow=ttk.Frame(outer);modelrow.pack(fill='x',pady=(7,0))
        ttk.Label(modelrow,text='Modelo:').pack(side='left')
        ttk.Combobox(modelrow,textvariable=engine,values=('opensees3d',),state='readonly',width=15).pack(side='left',padx=(6,20))
        ttk.Label(modelrow,text='Malha 3D nx × ny:').pack(side='left')
        ttk.Entry(modelrow,textvariable=mnx,width=5).pack(side='left',padx=3)
        ttk.Label(modelrow,text='×').pack(side='left')
        ttk.Entry(modelrow,textvariable=mny,width=5).pack(side='left',padx=3)
        load_mode=tk.StringVar(value=config.get('spatial_load_mode','concentrated') if config else 'physical')
        if config is None:
            def _sync_new_mode(*_args):
                load_mode.set('physical' if engine.get()=='opensees3d' else 'concentrated')
            engine.trace_add('write',_sync_new_mode)
        ttk.Label(modelrow,text='Aplicação das acções:').pack(side='left',padx=(12,4))
        ttk.Combobox(modelrow,textvariable=load_mode,
            values=('physical','concentrated'),state='readonly',width=15).pack(side='left')
        ttk.Label(outer,text='Physical = reacções por nó/segmento, com auditoria do equilíbrio; exige dados completos. '
                  'Concentrated = resultantes nos centros (apenas diagnóstico).',
                  wraplength=820).pack(anchor='w',pady=(2,0))
        plate_recovery=tk.BooleanVar(value=bool((config or {}).get('recover_plate_sections',False)))
        ttk.Checkbutton(outer,text='Recuperar esforços ShellMITC4 e cortes físicos (mais memória/tempo; sem dimensionamento EC2)',
                        variable=plate_recovery).pack(anchor='w',pady=(3,0))
        cfg_friction=(config or {}).get('friction_contact') or {}
        contact_per=copy.deepcopy(cfg_friction.get('by_pad',{}))
        friction_on=tk.BooleanVar(value=bool(cfg_friction))
        friction_mu=tk.StringVar(value=str(cfg_friction.get('mu','')))
        friction_kt=tk.StringVar(value=str(cfg_friction.get('kt_kN_m3','')))
        friction_ref=tk.StringVar(value=str(cfg_friction.get('reference','')))
        frow=ttk.Frame(outer);frow.pack(fill='x',pady=(3,2))
        ttk.Checkbutton(frow,text='Contacto tangencial (experimental)',variable=friction_on).pack(side='left')
        ttk.Label(frow,text='μ:').pack(side='left',padx=(12,3))
        ttk.Entry(frow,textvariable=friction_mu,width=7).pack(side='left')
        ttk.Label(frow,text='kt [kN/m³]:').pack(side='left',padx=(9,3))
        ttk.Entry(frow,textvariable=friction_kt,width=10).pack(side='left')
        def estimate_network_contact():
            from .interface_estimate import number,contact_settings
            from .interface_dialog import estimate_dialog
            try:
                rows=[line.split(';') for line in members_text.get('1.0','end').splitlines() if line.strip()]
                ks={r[0].strip():number(r[6],'ks') for r in rows}
                if len(ks)<2:raise ValueError('Defina as sapatas e ks primeiro.')
                values=estimate_dialog(win,ks,self.vars['soil.phi_k_deg'].get())
                if values is not None:
                    cfg=contact_settings(values);contact_per.clear();contact_per.update(cfg.get('by_pad',{}))
                    friction_mu.set(f'{cfg["mu"]:.12g}');friction_kt.set(f'{cfg["kt_kN_m3"]:.12g}')
                    friction_ref.set(cfg['reference']);friction_on.set(True)
            except (ValueError,IndexError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=win)
        ttk.Button(frow,text='Estimar μ e kt…',command=estimate_network_contact).pack(side='left',padx=(10,0))
        refrow=ttk.Frame(outer);refrow.pack(fill='x',pady=(0,2))
        ttk.Label(refrow,text='Origem / hipóteses:').pack(side='left',padx=(0,6))
        ttk.Entry(refrow,textvariable=friction_ref,width=35).pack(side='left',fill='x',expand=True)
        def view_contact_reference():
            messagebox.showinfo('Contacto solo–estrutura', ('\n\n'.join(f"{n}: μ={r['mu']:.6g}; kt={r['kt_kN_m3']:.6g} kN/m³\n{r['reference']}" for n,r in contact_per.items()) if contact_per else friction_ref.get()) or 'Sem referência definida.',parent=win)
        ttk.Button(refrow,text='Ver referência',command=view_contact_reference).pack(side='left',padx=(6,0))
        ttk.Button(refrow,text='Usar valor comum',command=lambda: (contact_per.clear(),friction_ref.set(''))).pack(side='left',padx=4)
        ttk.Label(outer,text='Sem contacto tangencial, Hx/Hy/Mz ficam bloqueados. ASDimplex não comprova GEO/STR/ELS.',wraplength=820).pack(anchor='w')

        estimates=copy.deepcopy((config or {}).get('ks_estimates',{}))
        def estimate_vertical_advanced():
            from .vertical_dialog import estimate_ks_dialog
            try:
                rows=[line.split(';') for line in members_text.get('1.0','end').splitlines() if line.strip()]
                mm=[dict(name=r[0].strip(),B=float(r[3].replace(',','.')),L=float(r[4].replace(',','.'))) for r in rows]
                if not mm:raise ValueError('Preencha primeiro a geometria das fundações.')
                out=estimate_ks_dialog(win,mm,q_hint=self._soil_reference_hints()[0],w_hint=self._soil_reference_hints()[1])
                if out is None:return
                for r in rows:
                    if r[0].strip() in out:r[6]=' '+format(out[r[0].strip()]['ks_kN_m3'],'.12g')
                estimates.update(out);members_text.delete('1.0','end');members_text.insert('1.0','\n'.join(';'.join(r) for r in rows)+'\n')
            except (ValueError,KeyError,IndexError) as exc:messagebox.showerror(APP_NAME,str(exc),parent=win)
        ttk.Button(outer,text='Estimar ks…',command=estimate_vertical_advanced).pack(anchor='w',pady=(5,0))
        ttk.Label(outer,text='Fundação; X; Y; B; L; h; ks; Ângulo; Ecm [MPa ou auto]; ν; Contorno local opcional (x,y|x,y|...)').pack(anchor='w',pady=(8,2))
        members_wrap=ttk.Frame(outer);members_wrap.pack(fill='x')
        members_text=tk.Text(members_wrap,height=7,wrap='none',font=('Courier New',10))
        members_text.pack(side='left',fill='both',expand=True)
        members_ys=ttk.Scrollbar(members_wrap,orient='vertical',command=members_text.yview)
        members_ys.pack(side='right',fill='y');members_text.configure(yscrollcommand=members_ys.set)
        members_xs=ttk.Scrollbar(outer,orient='horizontal',command=members_text.xview)
        members_xs.pack(fill='x');members_text.configure(xscrollcommand=members_xs.set)

        ttk.Label(outer,text='Vigas: Nome; fundação A; extremo A; fundação B; extremo B; b; h; Ecm — extremo = ID / CENTRO / XY(x,y)').pack(anchor='w',pady=(9,2))
        beams_wrap=ttk.Frame(outer);beams_wrap.pack(fill='x')
        beams_text=tk.Text(beams_wrap,height=5,wrap='none',font=('Courier New',10))
        beams_text.pack(side='left',fill='both',expand=True)
        beams_ys=ttk.Scrollbar(beams_wrap,orient='vertical',command=beams_text.yview)
        beams_ys.pack(side='right',fill='y');beams_text.configure(yscrollcommand=beams_ys.set)
        beams_xs=ttk.Scrollbar(outer,orient='horizontal',command=beams_text.xview)
        beams_xs.pack(fill='x');beams_text.configure(xscrollcommand=beams_xs.set)
        ttk.Label(outer,text='Ex.: VE_30_3; S30; 38342; SPa3; CENTRO; 0.35; 0.50; auto  '
                  'ou  VE_A; S5; CENTRO; SPC1; XY(14.25,11.00); 0.35; 0.50; auto. '
                  'CENTRO/XY definem só a posição em planta: a cota física da ligação '
                  'e eventuais offsets verticais exigem confirmação; o modelo 3D '
                  'assume uma placa/viga num plano comum.',
                  wraplength=820).pack(anchor='w',pady=(3,1))

        ttk.Label(outer,text='Continuidade física entre placas adjacentes (opcional): Fundação A; Fundação B. '
                  'Apenas bordos coincidentes e malhas conformes, após confirmação do monolitismo. '
                  'NÃO usar para áreas sobrepostas.').pack(anchor='w',pady=(8,2))
        continuity_frame=ttk.Frame(outer);continuity_frame.pack(fill='x')
        continuity_text=tk.Text(continuity_frame,height=2,wrap='none',font=('Courier New',10))
        continuity_text.pack(side='left',fill='both',expand=True)
        continuity_y=ttk.Scrollbar(continuity_frame,orient='vertical',command=continuity_text.yview)
        continuity_y.pack(side='right',fill='y');continuity_text.configure(yscrollcommand=continuity_y.set)
        if config:
            for pair in config.get('continuity_pairs',[]):
                if len(pair)==2:continuity_text.insert('end',f'{pair[0]}; {pair[1]}\n')
        ttk.Label(outer,text='A união das placas ao longo do bordo representa continuidade '
                  'elástica perfeita; exige validar continuidade construtiva, cota, '
                  'armaduras e regiões D. A mera tangência não é prova de continuidade.',
                  wraplength=820).pack(anchor='w',pady=(2,0))

        ttk.Label(outer,text='UNIÃO MONOLÍTICA DE PLACAS SOBREPOSTAS (experimental): nomes separados por ;, '
                  'um grupo por linha. Contornos coplanares (oblíquos experimentais), mesmo h/Ecm/nu/ks/γ, '
                  'com cargas físicas auditadas. Não utilizar com vigas internas à união, '
                  'juntas ou mudanças de espessura. Exige confirmação estrutural.',
                  wraplength=820).pack(anchor='w',pady=(9,2))
        union_wrap=ttk.Frame(outer);union_wrap.pack(fill='x')
        union_text=tk.Text(union_wrap,height=2,wrap='none',font=('Courier New',10))
        union_text.pack(side='left',fill='both',expand=True)
        union_scroll=ttk.Scrollbar(union_wrap,orient='vertical',command=union_text.yview)
        union_scroll.pack(side='right',fill='y');union_text.configure(yscrollcommand=union_scroll.set)
        for group in (config or {}).get('merged_plate_groups',[]):
            union_text.insert('end','; '.join(group)+'\n')
        ttk.Label(outer,text='Faixas/nervuras INTERIORES à união (experimental): nomes exactos das vigas, um por linha. '
                  'h = espessura da placa: faixa sem rigidez extra; h superior: apenas nervura inferior incremental. '
                  'Exige eixo recto X/Y inteiramente contido na placa. Não é dimensionamento EC2.',
                  wraplength=820).pack(anchor='w',pady=(7,2))
        rib_text=tk.Text(outer,height=2,wrap='none',font=('Courier New',10))
        rib_text.pack(fill='x')
        for rib_name in (config or {}).get('embedded_beam_names',[]):
            rib_text.insert('end',str(rib_name)+'\n')

        ttk.Label(outer,text='Pilares adicionais sobre sapatas com reacções lineares (opcional): '
                  'Fundação; nó; CONFIRMADO; justificação documental de não duplicação. '
                  'Só são usados no modo physical.').pack(anchor='w',pady=(8,2))
        extras_frame=ttk.Frame(outer);extras_frame.pack(fill='x')
        extras_text=tk.Text(extras_frame,height=3,wrap='none',font=('Courier New',10))
        extras_text.pack(side='left',fill='both',expand=True)
        extras_y=ttk.Scrollbar(extras_frame,orient='vertical',command=extras_text.yview)
        extras_y.pack(side='right',fill='y');extras_text.configure(yscrollcommand=extras_y.set)
        ttk.Label(outer,text='ATENÇÃO: CONFIRMADO pressupõe prova de que a reacção do pilar '
                  'não integra as reacções lineares importadas. A simples coincidência em planta '
                  'não autoriza a adição. EC2 das ligações fica por verificar.',
                  wraplength=820).pack(anchor='w',pady=(2,0))

        from .network_catalog import concrete_ecm_mpa,foundation_node_matches
        current_ecm=concrete_ecm_mpa(self._float('mat.fck'))
        if config:
            for row in config.get('members',[]):
                from .network_footprint import format_footprint
                cont=format_footprint(row.get('footprint_local'))
                members_text.insert('end','; '.join(str(row[k]) for k in ('name','x','y','B','L','h','ks_kN_m3'))+'; '+str(row.get('angle_deg',0.))+'; '+('auto' if row.get('Ecm_source')=='auto' else str(row.get('Ecm_MPa',31000.)))+'; '+str(row.get('nu',.2))+(('; '+cont) if cont else '')+'\n')
            for row in config.get('beams',[]):
                if row.get('start_node') and row.get('end_node'):
                    cols=('name','start','start_node','end','end_node','b','h','Ecm_MPa')
                else:
                    cols=('start','end','b','h','Ecm_MPa')
                beams_text.insert('end','; '.join(('auto' if k=='Ecm_MPa' and row.get('Ecm_source')=='auto' else str(row.get(k,''))) for k in cols)+'\n')
        if config:
            for item in config.get('supplemental_nodal_loads',[]):
                extras_text.insert('end',f"{item.get('foundation','')}; {item.get('node','')}; "
                    f"{'CONFIRMADO' if item.get('confirmed_independent') else 'PENDENTE'}; "
                    f"{item.get('independence_reference','')}\n")
        source=ttk.Frame(outer);source.pack(fill='both',expand=False,pady=(5,0))
        ttk.Label(source,text='Fund. disponíveis (Ctrl/Ctrl+clique = multiselecção):').pack(anchor='w')
        sel=tk.Listbox(source,height=5,selectmode='extended',exportselection=False)
        sel.pack(side='left',fill='x',expand=True)
        for e in candidates:sel.insert('end',e['name'])
        names_present={row['name'] for row in config.get('members',[])} if config else set()
        for i,e in enumerate(candidates):
            if e['name'] in names_present:sel.selection_set(i)
        def import_members():
            indices=sel.curselection()
            if not indices:return
            already={ln.split(';')[0].strip() for ln in members_text.get('1.0','end').splitlines() if ln.strip()}
            for idx in indices:
                e=candidates[idx]
                if e['name'] in already:continue
                try:p=proposed_pad_geometry(e,self.node_coordinates,ks=15000.)
                except (NetworkError,KeyError) as exc:
                    messagebox.showerror(APP_NAME,str(exc),parent=win);return
                members_text.insert('end',f'{p.name}; {p.x:.4f}; {p.y:.4f}; {p.B:.3f}; {p.L:.3f}; {p.h:.3f}; {p.ks_kN_m3:.1f}; 0.0; auto; 0.2\n')
            messagebox.showinfo(APP_NAME,'Confirme as posições XY e defina ks individualmente. '                                 'As vigas DEVEM ser introduzidas na tabela inferior.',parent=win)
        ttk.Button(source,text='Adicionar selecção à tabela',command=import_members).pack(side='left',padx=8)
        def add_beam_from_plan_selection():
            selected=list(self._plan_selected_nodes)
            if len(selected)!=2:
                messagebox.showwarning(APP_NAME,'Na planta, seleccione exactamente dois nós antes de abrir o editor. '
                   'Alternativamente, introduza os dois IDs na tabela de vigas.',parent=win)
                return
            available={ln.split(';')[0].strip() for ln in members_text.get('1.0','end').splitlines() if ln.strip()}
            ends=[]
            for node in selected:
                try: matches=foundation_node_matches(node,candidates,self.node_coordinates,candidate_names=available)
                except NetworkError as exc:messagebox.showerror(APP_NAME,str(exc),parent=win);return
                if len(matches)!=1:
                    messagebox.showerror(APP_NAME,f'Nó {node}: associação da rede não única. '
                        f'Encontradas: {[e["name"] for e,_ in matches]}.',parent=win)
                    return
                if matches[0][1]!='cadastral':
                    if not messagebox.askyesno(APP_NAME,f'Nó {node} → {matches[0][0]["name"]}: '
                            f'associação por {matches[0][1]}, não confirmada pelo cadastro. '
                            'Confirma a pertença ao betão desta fundação?',parent=win):return
                ends.append(matches[0][0]['name'])
            if ends[0]==ends[1]:
                messagebox.showerror(APP_NAME,'Os dois nós têm de pertencer a fundações diferentes.',parent=win)
                return
            line=f'VE_{ends[0]}_{ends[1]}; {ends[0]}; {selected[0]}; {ends[1]}; {selected[1]}; 0.35; 0.50; auto'
            beams_text.insert('end',line+'\n')
            messagebox.showinfo(APP_NAME,'Viga por nós físicos criada. Confirme a secção, o terreno e os apoios; o modelo OpenSeesPy 3D não substitui as verificações EC2/EC7.',parent=win)
        ttk.Button(outer,text='Adicionar viga com os 2 nós previamente seleccionados na planta',
            command=add_beam_from_plan_selection).pack(anchor='w',pady=(4,1))
        outcome={'data':None}
        def save():
            try:
                nm=name.get().strip()
                if not nm or len(nm)>90:raise NetworkError('Designação inválida.')
                def parse_Ecm(text):
                    val=str(text).strip().casefold()
                    if val in ('','auto','automático','automatico'):
                        return current_ecm,'auto'
                    return float(val.replace(',','.')),'manual'
                members=[];seen=set()
                for ln in members_text.get('1.0','end').splitlines():
                    if not ln.strip():continue
                    parts=[x.strip() for x in ln.split(';')]
                    if len(parts) not in (7,8,9,10,11):raise NetworkError('Fundação: nome; X; Y; B; L; h; ks; ângulo; Ecm; nu; contorno (opcional).')
                    if parts[0] in seen:raise NetworkError('Fundação repetida: '+parts[0])
                    seen.add(parts[0]);member=dict(zip(('name','x','y','B','L','h','ks_kN_m3'),[parts[0]]+[float(x.replace(',','.')) for x in parts[1:7]]))
                    member['angle_deg']=float(parts[7].replace(',','.')) if len(parts)>=8 else 0.
                    member['Ecm_MPa'],member['Ecm_source']=parse_Ecm(parts[8] if len(parts)>=9 else 'auto')
                    member['nu']=float(parts[9].replace(',','.')) if len(parts)>=10 else .2
                    if len(parts)==11:
                        from .network_footprint import parse_footprint,footprint_vertices
                        member['footprint_local']=footprint_vertices(
                            parse_footprint(parts[10]),member['B'],member['L'])
                    members.append(member)
                beams=[]
                for ln in beams_text.get('1.0','end').splitlines():
                    if not ln.strip():continue
                    parts=[x.strip() for x in ln.split(';')]
                    if len(parts)==5:
                        beams.append(dict(start=parts[0],end=parts[1],b=float(parts[2].replace(',','.')),
                            h=float(parts[3].replace(',','.')),Ecm_MPa=parse_Ecm(parts[4])[0],Ecm_source=parse_Ecm(parts[4])[1]))
                    elif len(parts) in (7,8):
                        if len(parts)==8:
                            beamname,start,na,end,nb,b,h,E=parts
                        else:
                            start,na,end,nb,b,h,E=parts
                            beamname=f'VE_{start}_{end}_{na}_{nb}'
                        beams.append(dict(name=beamname,start=start,start_node=na,end=end,end_node=nb,
                            b=float(b.replace(',','.')),h=float(h.replace(',','.')),
                            Ecm_MPa=parse_Ecm(E)[0],Ecm_source=parse_Ecm(E)[1]))
                    else:
                        raise NetworkError('Viga: Nome; A; extremo A; B; extremo B; b; h; Ecm (ID / CENTRO / XY(x,y)).')
                if len(members)<2:raise NetworkError('Indique pelo menos duas sapatas.')
                names_in={e['name'] for e in candidates}
                if any(p['name'] not in names_in for p in members):raise NetworkError('Fundação não presente no cadastro.')
                w=float(weight.get().replace(',','.'))
                from .foundation_network import NetworkPad,NetworkBeam,_validate
                from .network_catalog import resolve_network_joint_beams
                resolved=resolve_network_joint_beams(beams,candidates,self.node_coordinates,members=members)

                if not math.isfinite(w) or w<0:raise NetworkError('Coeficiente do peso próprio inválido.')
                new_engine=engine.get()
                if new_engine!='opensees3d':raise NetworkError('O cálculo de vigas de equilíbrio exige OpenSeesPy 3D.')
                nx=int(mnx.get());ny=int(mny.get())
                if any(v<2 or v>24 or v%2 for v in (nx,ny)):
                    raise NetworkError('Malha 3D: nx e ny pares entre 2 e 24.')
                if any(p.get('footprint_local') for p in members) and new_engine!='opensees3d':
                    raise NetworkError('Contorno poligonal exige o motor opensees3d.')
                if load_mode.get()=='physical' and new_engine!='opensees3d':
                    raise NetworkError('Aplicação física de reacções exige o motor opensees3d.')
                if new_engine=='opensees3d' and len(members)>20:
                    raise NetworkError('OpenSeesPy 3D: máximo experimental de 20 sapatas por conjunto.')
                if any(b.get('start_node') for b in beams) and new_engine!='opensees3d':
                    raise NetworkError('Vigas por nós físicos exigem motor opensees3d; altere o selector Modelo.')
                friction_setting=None
                if friction_on.get():
                    if new_engine!='opensees3d':raise NetworkError('Contacto com atrito exige opensees3d.')
                    from .network_opensees3d import NetworkFriction3D
                    friction_setting=dict(mu=float(friction_mu.get().replace(',','.')),
                        kt_kN_m3=float(friction_kt.get().replace(',','.')),
                        reference=friction_ref.get().strip())
                    if contact_per:friction_setting['by_pad']=copy.deepcopy(contact_per)
                    from .interface_estimate import PREFIX, check_estimated_reference
                    fr=NetworkFriction3D(**friction_setting);fr.validate()
                    if contact_per and (friction_setting['reference']!='Parâmetros por sapata — consultar estimativas individuais.' or not math.isclose(friction_setting['mu'],next(iter(contact_per.values()))['mu'],rel_tol=1e-9) or not math.isclose(friction_setting['kt_kN_m3'],next(iter(contact_per.values()))['kt_kN_m3'],rel_tol=1e-9)):
                        raise ValueError('Para alterar o contacto individual, volte a estimar μ e kt ou desative a opção individual.')
                    for m in members:
                        local=fr.for_pad(m['name'])
                        if local.reference.startswith(PREFIX):check_estimated_reference(local.reference,local.mu,local.kt_kN_m3,m['ks_kN_m3'])
                additional=[]
                for line in extras_text.get('1.0','end').splitlines():
                    if not line.strip():continue
                    fields=[v.strip() for v in line.split(';')]
                    if len(fields)!=4 or fields[2].upper()!='CONFIRMADO' or not fields[3]:
                        raise NetworkError('Pilar adicional: Fundação; nó; CONFIRMADO; '
                            'fonte documental de independência (não vazia).')
                    if fields[0] not in {m['name'] for m in members}:
                        raise NetworkError(f'Pilar {fields[1]}: fundação fora da rede.')
                    additional.append(dict(foundation=fields[0],node=fields[1],
                        confirmed_independent=True,independence_reference=fields[3]))
                if additional and load_mode.get()!='physical':
                    raise NetworkError('Pilares adicionais requerem aplicação de acções physical.')
                continuity=[]
                for line in continuity_text.get('1.0','end').splitlines():
                    if not line.strip():continue
                    fields=[v.strip() for v in line.split(';')]
                    if len(fields)!=2 or not all(fields):
                        raise NetworkError('Continuidade: Fundação A; Fundação B.')
                    continuity.append(fields)
                if continuity:
                    from .network_interfaces import boundary,common_edge_segments,validated_continuity_pairs
                    pads_check=[NetworkPad(**{k:v for k,v in p.items() if k!='Ecm_source'}) for p in members]
                    names={p.name:p for p in pads_check}
                    for a,b in continuity:
                        if a not in names or b not in names or a==b:
                            raise NetworkError(f'Continuidade inválida: {a} / {b}.')
                        if not common_edge_segments(names[a],names[b]):
                            raise NetworkError(f'{a}/{b}: sem interface geométrica positiva.')
                merged=[]
                for line in union_text.get('1.0','end').splitlines():
                    if not line.strip():continue
                    names_union=[v.strip() for v in line.split(';')]
                    if len(names_union)<2 or not all(names_union):
                        raise NetworkError('União: indicar pelo menos duas fundações por grupo, separadas por ;.')
                    merged.append(names_union)
                rib_names=[t.strip() for t in rib_text.get('1.0','end').splitlines() if t.strip()]
                if rib_names and (len(set(rib_names))!=len(rib_names) or not merged):
                    raise NetworkError('Nervuras: nomes não repetidos e união monolítica obrigatória.')
                if rib_names:
                    from .network_plate_union import _embedded_beam_extra_height
                    _embedded_beam_extra_height(
                        [NetworkPad(**{k:v for k,v in p.items() if k!='Ecm_source'}) for p in members],
                        [NetworkBeam(**{k:v for k,v in b.items() if k!='Ecm_source'}) for b in resolved],
                        merged,rib_names)
                if not beams and not continuity and not merged:raise NetworkError('Declare uma viga ou continuidade física.')
                if not merged:
                    _validate([NetworkPad(**{k:v for k,v in p.items() if k!='Ecm_source'}) for p in members],
                              [NetworkBeam(**{k:v for k,v in b.items() if k!='Ecm_source'}) for b in resolved],[],grid=10,continuity_pairs=continuity)
                if merged and (new_engine!='opensees3d' or load_mode.get()!='physical'):
                    raise NetworkError('União exige motor OpenSeesPy 3D e cargas physical.')
                outcome['data']=dict(name=nm,members=members,beams=beams,self_weight_factor=w,
                                     supplemental_nodal_loads=additional,
                                     continuity_pairs=continuity,
                                     merged_plate_groups=merged,
                                     embedded_beam_names=rib_names,
                                     analysis_engine=new_engine,mesh_nx=nx,mesh_ny=ny,
                                     spatial_load_mode=load_mode.get(),
                                     recover_plate_sections=bool(plate_recovery.get()))
                from .vertical_estimate import validate_record
                if estimates:
                    retained={m['name']:estimates[m['name']] for m in members if m['name'] in estimates}
                    for m in members:
                        if m['name'] in retained:validate_record(retained[m['name']],m)
                    if retained:outcome['data']['ks_estimates']=retained
                if friction_setting is not None:outcome['data']['friction_contact']=friction_setting
                win.destroy()
            except (ValueError,NetworkError,KeyError) as exc:
                messagebox.showerror(APP_NAME,str(exc),parent=win)
        cmds=footer
        ttk.Button(cmds,text='Guardar rede',command=save).pack(side='right',padx=3)
        ttk.Button(cmds,text='Cancelar',command=win.destroy).pack(side='right',padx=3)
        # The mouse wheel scrolls the dialog outside editable controls; no
        # bind_all(), so other application windows keep their own wheel binds.
        def wheel(event):
            direction=-1 if event.delta>0 or getattr(event,'num',None)==4 else 1
            scroller.canvas.yview_scroll(direction*3,'units')
            return 'break'
        def bind_scroll(widget):
            if isinstance(widget,(tk.Text,tk.Listbox,ttk.Combobox)):
                return  # Preserve native editing/list scrolling.
            widget.bind('<MouseWheel>',wheel,add='+')
            widget.bind('<Button-4>',wheel,add='+')
            widget.bind('<Button-5>',wheel,add='+')
            for child in widget.winfo_children():bind_scroll(child)
        bind_scroll(scroller)
        scroller.canvas.configure(scrollregion=scroller.canvas.bbox('all'))
        win.grab_set();win.wait_window()
        return outcome['data']

    def _network_set_report_text(self, value):
        self.network_result_text.configure(state='normal')
        self.network_result_text.delete('1.0','end')
        self.network_result_text.insert('end',value)
        self.network_result_text.configure(state='disabled')

    def _network_show_summary(self):
        if self._network_display_result is not None:
            self._network_set_report_text(network_export.summary_text(self._network_display_result))

    def _network_show_full(self):
        if self._network_display_result is not None:
            self._network_set_report_text(network_report(self._network_display_result))

    def _network_render_case_list(self):
        if not hasattr(self,'network_case_tree'):
            return
        tree=self.network_case_tree
        tree.delete(*tree.get_children())
        result=self._network_display_result
        if result is None:return
        selected=self.network_case_filter.get()
        from .ui_workflow import normalized
        query=normalized(self.network_case_search.get()).split()
        for i,cse in enumerate(result.cases):
            if not all(t in normalized(f"{cse.case} {cse.kind} {cse.status} {cse.reason}") for t in query):continue
            is_blocked=cse.status=='BLOQUEADO'
            if selected=='Bloqueados' and not is_blocked:continue
            if selected=='Não bloqueados' and is_blocked:continue
            if selected=='Rejeitadas' and cse.status!='NÃO OK':continue
            if selected=='Aceites' and not network_export.accepted(cse):continue
            if selected=='ELU' and cse.kind!='ELU':continue
            if selected=='ELS' and not str(cse.kind).startswith('ELS'):continue
            # Keep one record per actual concomitant combination, not a
            # compacted envelope that could hide a non-conformity.
            tree.insert('','end',iid=str(i),values=(cse.case,cse.kind,cse.status,
                       cse.reason),tags=('blocked' if is_blocked or cse.status=='NÃO OK' else 'pending',))

    def _network_show_selected_case(self,event=None):
        if self._network_display_result is None:return
        selected=self.network_case_tree.selection()
        if not selected:return
        i=int(selected[0]);case=self._network_display_result.cases[i]
        from dataclasses import replace
        limited=replace(self._network_display_result,cases=[case])
        self._network_set_report_text(network_report(limited))

    def _show_network_result(self, result):
        self._network_display_result=result
        blocked=[c for c in result.cases if c.status=='BLOQUEADO']
        counts=network_export.counts(result)
        if blocked and any('atrito' in str(c.reason).lower() or 'transvers' in str(c.reason).lower()
                           for c in blocked):
            advice=('Contacto vertical ENT não resiste a Hx/Hy/Mz. '
                    'Para analisar o contacto tangencial, são necessários μ e kt fundamentados; '
                    'mesmo com convergência, GEO/STR/ELS continuam por verificar.')
        elif blocked:
            advice='Seleccione uma combinação bloqueada para consultar a causa exacta; não ignorar esforços.'
        else:
            advice='Equilíbrio numérico não equivale à aprovação EC2/EC7; verificar convergência, GEO, STR e ELS.'
        self.network_status.set(
            f'{result.name} · {len(result.cases)} combinações · '
            f'{len(blocked)} bloqueadas · {counts["accepted"]} aceites · {counts["rejected"]} rejeitadas · {counts["without"]} sem resposta · '
            f'Estado: {result.status}. {advice}')
        self.network_case_filter.set('Todos')
        self.network_case_search.set('')
        self._network_render_case_list()
        self._network_show_summary()

    def _network_live_entry(self):
        snap=self._network_calculation_snapshot
        if not snap:return None
        return next((e for e in self.foundation_registry if e['kind']=='network' and e['name']==snap[0]),None)

    def _ensure_network_result(self):
        if self.network_result is None or self._network_calculation_snapshot is None:
            raise CalculationError('Calcule primeiro o conjunto apresentado.')
        entry=self._network_live_entry();snap=self._network_calculation_snapshot
        if entry is None or entry['name']!=self.network_result.name:
            raise CalculationError('O conjunto calculado deixou de estar disponível. Recalcule.')
        if not snap[2]:
            current=current_component(self.foundation_registry,self.node_coordinates,entry)
            if current is None or current['network']!=entry['network']:
                raise CalculationError('As ligações do conjunto mudaram. Recalcule antes de exportar.')
        issues=network_source_issues(entry['network'],self.foundation_registry,self.node_coordinates)
        if issues:raise CalculationError('Dados de origem alterados: '+'; '.join(issues))
        project=self.project_from_gui()
        if foundation_input_fingerprint(project,entry)!=snap[1]:
            raise CalculationError('Os dados do conjunto foram alterados. Recalcule antes de exportar.')
        return self.network_result,entry

    def _network_export_ready(self):
        try:self._ensure_network_result();return True
        except (ValueError,CalculationError,NetworkError) as exc:
            messagebox.showerror(APP_NAME,str(exc));return False

    def _export_network_gui(self, fmt, *, profile="integral"):
        try:
            result,entry=self._ensure_network_result()
            name=re.sub(r'[^A-Za-z0-9_-]+','_',result.name).strip('_')
            output=filedialog.asksaveasfilename(title='Exportar conjunto — '+fmt.upper(),defaultextension='.'+fmt,
                filetypes=[(fmt.upper(),'*.'+fmt)],initialfile=f'{name}_Memoria.{fmt}')
            if not output:return
            exporter=getattr(network_export,'export_'+fmt)
            from functools import partial
            options={'profile':profile} if fmt=='pdf' else {}
            from .report_network_presentation import report_config
            self._start_single_report_export(partial(exporter,config=report_config(entry['network'],self.project_from_gui()),**options),result,output)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc))

    def _export_network_cases_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro a rede 3D.');return
        path=filedialog.asksaveasfilename(title='Exportar estados e motivos por combinação',
            defaultextension='.csv',filetypes=[('CSV','*.csv')],
            initialfile='rede_combinacoes_estado.csv')
        if path:
            from .network_summary import write_case_summary_csv
            try:
                n=write_case_summary_csv(self.network_result,path)
                self.status_var.set(f'Exportadas {n} combinações; dados em falta sem zeros fictícios. EC2/EC7 não verificados.')
            except (OSError,ValueError) as exc:
                messagebox.showerror(APP_NAME,str(exc))

    def _audit_whole_selection(self):
        try:
            j,e=self._whole_selected_job()
            if e['kind']!='network':raise CalculationError('Selecione uma fundação pertencente a um conjunto OpenSeesPy 3D.')
            self.network_result=j['result'];self._network_calculation_snapshot=(e['name'],j['signature'],False)
            self._show_network_result(self.network_result);self._set_unified_results(self.network_result,'network')
            self.results_mode_tabs.select(self.network_result_frame)
            self._network_mesh_audit_start()
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc),parent=self.root)

    def _network_mesh_audit_start(self):
        """Independent adaptive study, with cooperative cancellation and no project edits."""
        if self._network_mesh_busy or self._network_calculation_busy or self._extended_busy or any(t is not None and t.is_alive() for t in (self._project_export_worker,self._auto_worker,getattr(self,'_batch_worker',None))):
            messagebox.showwarning(APP_NAME,'Existe outro cálculo em curso.');return
        if not self._network_export_ready():return
        entry=self._network_live_entry()
        if entry['kind']!='network' or entry['network'].get('analysis_engine')!='opensees3d':
            messagebox.showwarning(APP_NAME,'A auditoria exige uma rede OpenSeesPy 3D.');return
        if not messagebox.askyesno(APP_NAME,'Executar a auditoria automática de todas as combinações?\n'
                'Malhas nominais: 4×4, 8×6, 10×10, 12×12, 14×14, 16×16, 20×20, 24×24. '
                'A execução termina após duas transições físicas consecutivas estáveis ou quando se esgotam os níveis admissíveis. '
                'Pode ser demorada. Nenhuma malha será adotada automaticamente e não constitui aprovação EC2/EC7.'):
            return
        try:
            project=copy.deepcopy(self.project_from_gui());registry=copy.deepcopy(self.foundation_registry)
            config=copy.deepcopy(entry['network'])
        except (ValueError,CalculationError,NetworkError) as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        self._network_mesh_signature=json.dumps({'registry':registry,'project':project.to_dict()},sort_keys=True,default=str)
        self._network_mesh_entry_name=entry['name'];self._network_mesh_busy=True;self.network_mesh_audit=None
        self._network_mesh_queue=queue.Queue();self.network_mesh_btn.configure(state='disabled')
        self._mesh_cancel=threading.Event()
        win=tk.Toplevel(self.root);win.title('Auditoria de convergência');win.transient(self.root)
        panel=ttk.Frame(win,padding=14);panel.pack(fill='both',expand=True)
        self._mesh_monitor=self._build_calculation_monitor(panel,self._mesh_cancel);self._mesh_window=win
        win.protocol('WM_DELETE_WINDOW',self._mesh_monitor['request_cancel']);win.grab_set()
        self.status_var.set('Auditoria automática de convergência em execução.')
        def worker():
            from .convergence_audit import run_registered_convergence
            from .calculation_progress import calculation_progress,CalculationCancelled,checkpoint
            try:
                with calculation_progress(lambda *a:self._network_mesh_queue.put(('stage',a)),self._mesh_cancel):
                    result=run_registered_convergence(config,registry,project);checkpoint()
                self._network_mesh_queue.put(('ok',result))
            except CalculationCancelled:self._network_mesh_queue.put(('cancel',None))
            except Exception as exc:self._network_mesh_queue.put(('err',f'{type(exc).__name__}: {exc}'))
        threading.Thread(target=worker,name='FootingsEC7-convergence',daemon=True).start()
        self.root.after(120,self._network_mesh_audit_poll)

    def _network_mesh_audit_poll(self):
        if not self._network_mesh_busy:return
        state=None;payload=None
        try:
            while True:
                state,payload=self._network_mesh_queue.get_nowait()
                if state=='stage':self._update_calculation_monitor(self._mesh_monitor,payload);state=None;continue
                break
        except queue.Empty:pass
        self._update_calculation_monitor(self._mesh_monitor)
        if state is None:self.root.after(120,self._network_mesh_audit_poll);return
        self._network_mesh_busy=False;self.network_mesh_btn.configure(state='normal')
        self._mesh_monitor['bar'].stop();self._mesh_window.grab_release();self._mesh_window.destroy()
        if state=='cancel':self.status_var.set('Auditoria cancelada; resultado incompleto descartado.');return
        if state!='ok':
            self.status_var.set('Falhou a auditoria de malha: sem qualificação local.');messagebox.showerror(APP_NAME,payload);return
        try:
            current=json.dumps({'registry':self.foundation_registry,'project':self.project_from_gui().to_dict()},sort_keys=True,default=str)
        except Exception:current=None
        if current!=self._network_mesh_signature or self._network_live_entry() is None or self._network_live_entry()['name']!=self._network_mesh_entry_name:
            self.status_var.set('Auditoria obsoleta: projeto alterado.');messagebox.showwarning(APP_NAME,'Dados alterados; repita o estudo.');return
        from .convergence_audit import format_convergence
        self.network_mesh_audit=payload
        self.network_result_text.configure(state='normal');self.network_result_text.insert('end','\n\n'+format_convergence(payload));self.network_result_text.configure(state='disabled')
        self.status_var.set('Auditoria: '+payload['status']+' — não constitui aprovação EC2/EC7')

    def _export_network_mesh_audit(self):
        if self.network_mesh_audit is None:
            messagebox.showwarning(APP_NAME,'Execute primeiro a auditoria de convergência.');return
        try:
            current=json.dumps({'registry':self.foundation_registry,'project':self.project_from_gui().to_dict()},sort_keys=True,default=str)
            if current!=self._network_mesh_signature or self._network_live_entry() is None or self._network_live_entry()['name']!=self._network_mesh_entry_name:
                raise CalculationError('Auditoria obsoleta: repita o estudo.')
            path=filedialog.asksaveasfilename(title='Guardar auditoria de convergência',defaultextension='.json',filetypes=[('JSON','*.json'),('Texto','*.txt')],initialfile='Auditoria_Convergencia.json')
            if path:
                from .convergence_audit import format_convergence
                with open(path,'w',encoding='utf-8') as f:
                    if path.lower().endswith('.txt'):f.write(format_convergence(self.network_mesh_audit))
                    else:json.dump(self.network_mesh_audit,f,ensure_ascii=False,indent=2,allow_nan=False)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc))

    def _export_network_plate_sections_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro uma rede com OpenSeesPy 3D.');return
        if not any(c.plate_sections for c in self.network_result.cases):
            messagebox.showwarning(APP_NAME,'Sem esforços de placa recuperados. Verifique o motor e as combinações.');return
        from .network_opensees3d import export_plate_sections_csv
        path=filedialog.asksaveasfilename(title='Guardar secções físicas ShellMITC4',
            defaultextension='.csv',filetypes=[('CSV','*.csv')],initialfile='rede_cortes_placa_v169.csv')
        if path:
            try:
                count=export_plate_sections_csv(self.network_result,path)
                self.status_var.set(f'Exportadas {count} secções de triagem ShellMITC4 — não EC2.')
            except (OSError,ValueError) as exc:
                messagebox.showerror(APP_NAME,str(exc))

    def _export_network_subdomain_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None or not any(c.subdomain_balance for c in self.network_result.cases):
            messagebox.showwarning(APP_NAME,'Sem balanço de subdomínios. Calcule a rede com nervuras '
                'internas e recuperação ShellMITC4 activada.');return
        from .network_opensees3d import export_subdomain_balance_csv
        path=filedialog.asksaveasfilename(title='Balanço de subdomínios — SEM EC2',
            defaultextension='.csv',filetypes=[('CSV','*.csv')],
            initialfile='rede_balanco_fronteira_fixa.csv')
        if path:
            try:
                n=export_subdomain_balance_csv(self.network_result,path)
                self.status_var.set(f'Exportados {n} balanços nodais 6D; não são forças resistentes EC2.')
            except (OSError,ValueError) as exc:messagebox.showerror(APP_NAME,str(exc))

    def _export_network_rib_profiles_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None or not any(c.rib_profiles for c in self.network_result.cases):
            messagebox.showwarning(APP_NAME,'Sem perfis de nervura incremental recuperados. '
                'Calcule uma rede com nervuras internas h > h_placa.');return
        from .network_opensees3d import export_rib_profiles_csv
        path=filedialog.asksaveasfilename(title='Perfis elásticos das nervuras e cortes da placa',
            defaultextension='.csv',filetypes=[('CSV','*.csv')],
            initialfile='rede_nervuras_cortes_v180.csv')
        if path:
            try:
                count=export_rib_profiles_csv(self.network_result,path)
                self.status_var.set(f'Exportadas {count} amostras de nervuras; NÃO constituem dimensionamento EC2.')
            except (OSError,ValueError) as exc:
                messagebox.showerror(APP_NAME,str(exc))

    def _export_network_plate_elements_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro uma rede com OpenSeesPy 3D.');return
        if not any(c.plate_elements for c in self.network_result.cases):
            messagebox.showwarning(APP_NAME,'Sem resultados de elementos ShellMITC4.');return
        from .network_opensees3d import export_plate_elements_csv
        path=filedialog.asksaveasfilename(title='Guardar esforços ShellMITC4 por elemento',
            defaultextension='.csv',filetypes=[('CSV','*.csv')],initialfile='rede_elementos_placa_v169.csv')
        if path:
            try:
                count=export_plate_elements_csv(self.network_result,path)
                self.status_var.set(f'Exportados {count} elementos de placa — médias Gauss, não EC2.')
            except (OSError,ValueError) as exc:
                messagebox.showerror(APP_NAME,str(exc))

    def _network_ec2_audit(self):
        """Recebe armaduras confirmadas, audita todas as combinações sem certificar EC2."""
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro a rede com OpenSeesPy.');return
        if not self._network_export_ready():return
        entry=self._network_live_entry()
        if entry.get('kind')!='network' or entry['network'].get('name')!=self.network_result.name:
            messagebox.showerror(APP_NAME,'Rede seleccionada diferente da rede calculada; não associar armaduras erradas.');return
        source=filedialog.askopenfilename(title='Detalhes de armaduras EC2 declarados (JSON)',
            filetypes=[('Ficheiro JSON','*.json')])
        if not source:return
        try:
            from .network_ec2_integral import (audit_network_ec2,
                beams_from_network_config,format_ec2_network_audit)
            with open(source,encoding='utf-8') as file:
                details=json.load(file)
            if not isinstance(details,dict):raise ValueError('JSON deve conter objecto de vigas.')
            project=self.project_from_gui()
            beams=beams_from_network_config(entry['network'],self.foundation_registry,
                self.node_coordinates)
            report=audit_network_ec2(self.network_result,beams,project.materials,
                details,mesh_audit=self.network_mesh_audit)
            self.network_ec2_report=report
            self.network_result_text.configure(state='normal')
            self.network_result_text.insert('end','\n\n'+format_ec2_network_audit(report))
            self.network_result_text.configure(state='disabled')
            messagebox.showinfo(APP_NAME,'Auditoria EC2 adicionada aos resultados. '
                'Estado global: NÃO QUALIFICADO; exporte JSON para rever pendências.')
        except (ValueError,TypeError,KeyError,OSError,json.JSONDecodeError) as exc:
            messagebox.showerror(APP_NAME,'Auditoria EC2 não executada: '+str(exc))

    def _export_network_ec2_audit(self):
        report=getattr(self,'network_ec2_report',None)
        if report is None:
            messagebox.showwarning(APP_NAME,'Execute primeiro a auditoria EC2 das vigas.');return
        path=filedialog.asksaveasfilename(title='Exportar auditoria EC2',defaultextension='.json',
            filetypes=[('JSON','*.json')])
        if not path:return
        try:
            with open(path,'w',encoding='utf-8') as file:
                json.dump(report,file,ensure_ascii=False,indent=2,allow_nan=False)
        except (OSError,TypeError,ValueError) as exc:
            messagebox.showerror(APP_NAME,str(exc))

    def _export_network_text(self):
        if not self._network_export_ready():return
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro uma rede de fundações.');return
        output=filedialog.asksaveasfilename(title='Guardar triagem da rede',defaultextension='.txt',
            filetypes=[('Texto UTF-8','*.txt')],initialfile='rede_fundacoes_triagem.txt')
        if output:
            with open(output,'w',encoding='utf-8') as f:f.write(network_report(self.network_result))

    def _export_network_contact_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro uma rede de fundações.');return
        from .network_opensees3d import export_contact_csv
        if not any(c.contact_points for c in self.network_result.cases):
            messagebox.showwarning(APP_NAME,'Sem resultados nodais de contacto 3D. Selecione o motor opensees3d e recalcule.');return
        output=filedialog.asksaveasfilename(title='Exportar pressão nodal de contacto OpenSeesPy',
                    defaultextension='.csv',filetypes=[('CSV','*.csv')],initialfile='rede_contacto_3D.csv')
        if output:
            rows=export_contact_csv(self.network_result,output)
            self.status_var.set(f'Contactos OpenSeesPy: {rows} nós/casos exportados para CSV (triagem; sem aprovação EC7).')

    def _export_network_spatial_csv(self):
        if not self._network_export_ready():return
        if self.network_result is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro a rede.');return
        from .network_opensees3d import export_spatial_load_csv
        if not any(c.applied_loads for c in self.network_result.cases):
            messagebox.showwarning(APP_NAME,'Não existem reacções espaciais auditáveis. '
                'Seleccione o modo physical e execute um caso sem bloqueio.');return
        output=filedialog.asksaveasfilename(title='Auditoria de acções espaciais OpenSeesPy',
                     defaultextension='.csv',filetypes=[('CSV','*.csv')],
                     initialfile='rede_accoes_espaciais_3D.csv')
        if output:
            rows=export_spatial_load_csv(self.network_result,output)
            self.status_var.set(f'Acções espaciais: {rows} parcelas nodais exportadas (diagnóstico, sem aprovação).')

    def _edit_strap_model(self, model:StrapModel)->Optional[StrapModel]:
        """Editor responsivo para vigas em qualquer azimute em planta."""
        win=tk.Toplevel(self.root)
        win.title('Viga de equilíbrio — '+model.name)
        win.transient(self.root)
        win.geometry('630x620')
        win.minsize(455,370)
        win.grab_set()
        footer=ttk.Frame(win,padding=(12,8))
        footer.pack(side='bottom',fill='x')
        scroller=ScrollableFrame(win,fit_width=True)
        scroller.pack(side='top',fill='both',expand=True)
        def scroll_editor(event):
            amount=(-3 if (getattr(event,'delta',0)>0 or getattr(event,'num',None)==4) else 3)
            scroller.canvas.yview_scroll(amount,'units')
            return 'break'
        win.bind('<MouseWheel>',scroll_editor)
        win.bind('<Button-4>',scroll_editor)
        win.bind('<Button-5>',scroll_editor)
        content=ttk.Frame(scroller.inner,padding=16)
        content.pack(fill='both',expand=True)
        ttk.Label(content,text='GEOMETRIA DA VIGA DE EQUILÍBRIO',
                  font=('Segoe UI',12,'bold')).grid(row=0,column=0,columnspan=2,sticky='w',pady=(0,9))
        ttk.Label(content,text='As dimensões B são longitudinais à viga; L são transversais. '
                  'O eixo local é definido pelas coordenadas dos dois nós.',
                  wraplength=500,justify='left').grid(row=1,column=0,columnspan=2,sticky='w',pady=(0,10))
        available_nodes=(model.node_edge,model.node_inner)
        edge_node=tk.StringVar(value=model.node_edge)
        ttk.Label(content,text='Nó do pilar de bordo').grid(row=2,column=0,sticky='w',pady=4)
        ttk.Combobox(content,textvariable=edge_node,values=available_nodes,
                     state='readonly',width=14).grid(row=2,column=1,sticky='ew',pady=4)
        orientation=tk.StringVar()
        ttk.Label(content,textvariable=orientation,style='Sub.TLabel',wraplength=495,
                  justify='left').grid(row=3,column=0,columnspan=2,sticky='w',pady=(2,12))
        def update_axis(*_args):
            try:
                n1=edge_node.get();n2=next(n for n in available_nodes if n!=n1)
                p1=self.node_coordinates[n1];p2=self.node_coordinates[n2]
                ddx=float(p2['x'])-float(p1['x']);ddy=float(p2['y'])-float(p1['y'])
                orientation.set(f'Nó interior: {n2}  |  eixo local s: '
                                f'distância {math.hypot(ddx,ddy):.3f} m  |  '
                                f'azimute {math.degrees(math.atan2(ddy,ddx)):.2f}°')
            except (KeyError,ValueError,StopIteration) as e:
                orientation.set('Sem coordenadas válidas: '+str(e))
        edge_node.trace_add('write',update_axis)
        update_axis()
        vars={}
        row=4
        for key,label in (
            ('B_edge','Sapata de bordo — B longitudinal'),
            ('L_edge','Sapata de bordo — L transversal'),
            ('h_edge','Sapata de bordo — espessura'),
            ('B_inner','Sapata interior — B longitudinal'),
            ('L_inner','Sapata interior — L transversal'),
            ('h_inner','Sapata interior — espessura'),
            ('column_edge_bx','Pilar de bordo — longitudinal s [m]'),
            ('column_edge_ly','Pilar de bordo — transversal t [m] (0=igual s)'),
            ('column_inner_bx','Pilar interior — longitudinal s [m]'),
            ('column_inner_ly','Pilar interior — transversal t [m] (0=igual s)'),
            ('beam_b','Viga — largura transversal'),
            ('beam_h','Viga — altura'),
            ('ks_edge_kN_m3','ELS: ks terreno sob sapata de bordo [kN/m³] (0=omitido)'),
            ('ks_inner_kN_m3','ELS: ks terreno sob sapata interior [kN/m³] (0=omitido)'),
            ('kt_edge_kN_m3','ELS contacto 3D: kt bordo [kN/m³]'),
            ('kt_inner_kN_m3','ELS contacto 3D: kt interior [kN/m³]'),
            ('mu_edge','ELS contacto 3D: μ interface bordo [−]'),
            ('mu_inner','ELS contacto 3D: μ interface interior [−]')):
            ttk.Label(content,text=label).grid(row=row,column=0,sticky='w',pady=4)
            var=tk.StringVar(value=f'{getattr(model,key):g}')
            vars[key]=var
            ttk.Entry(content,textvariable=var,width=13).grid(row=row,column=1,sticky='ew',pady=4)
            row+=1
        ttk.Label(content,text='Orientação das sapatas',font=('Segoe UI',10,'bold')).grid(row=row,column=0,columnspan=2,sticky='w',pady=(13,5))
        row+=1
        orientation_modes={}
        for which,title in [('edge','Sapata de bordo'),('inner','Sapata interior')]:
            existing=getattr(model,'pad_'+which+'_orientation')=='original'
            choices=['Alinhada à viga (modelo local s/t)',
                     'Preservar geometria original (XY global)']
            initial='Preservar geometria original (XY global)' if existing else choices[0]
            orient=tk.StringVar(value=initial)
            orientation_modes[which]=orient
            ttk.Label(content,text=title).grid(row=row,column=0,sticky='w',pady=4)
            ttk.Combobox(content,textvariable=orient,values=choices,state='readonly',width=39).grid(
                row=row,column=1,sticky='ew',pady=4)
            row+=1
        ttk.Label(content,text='Preservar XY mantém a implantação original, sem rodar nem mover a sapata. '
                  'Apenas a viga acompanha os dois nós. A análise espacial das ligações continua PENDENTE.',
                  foreground='#9d3f22',wraplength=510,justify='left').grid(
                  row=row,column=0,columnspan=2,sticky='w',pady=(2,8))
        row+=1
        ttk.Label(content,text='Motor ELS (interação solo–estrutura)').grid(row=row,column=0,sticky='w',pady=4)
        engine_labels={
            'Winkler unilateral — analítico':'analitico',
            'Comparar contacto com OpenSeesPy (2D)':'validacao_opensees',
            'MEF 3D experimental — placas e molas sem tração':'experimental_3d',
            'MEF 3D experimental — contacto com atrito':'experimental_3d_friction',
        }
        selected_engine=tk.StringVar(value=next(
            (k for k,v in engine_labels.items() if v==model.ssi_engine),
            'Winkler unilateral — analítico'))
        ttk.Combobox(content,textvariable=selected_engine,values=list(engine_labels),
                     state='readonly',width=44).grid(row=row,column=1,sticky='ew',pady=4)
        row+=1
        ttk.Label(content,text='Contacto 3D: referência geotécnica (obrigatória)').grid(
            row=row,column=0,sticky='w',pady=4)
        contact_source_var=tk.StringVar(value=model.contact_source)
        ttk.Entry(content,textvariable=contact_source_var,width=42).grid(row=row,column=1,sticky='ew',pady=4)
        row+=1
        def estimate_strap_contact():
            from .interface_estimate import number
            from .interface_dialog import estimate_dialog
            try:
                ks={key:number(vars[f'ks_{key}_kN_m3'].get(),f'ks {key}') for key in ('edge','inner')}
                values=estimate_dialog(win,{'Bordo':ks['edge'],'Interior':ks['inner']},self.vars['soil.phi_k_deg'].get())
                if values is not None:
                    refs=[]
                    for key,label in (('edge','Bordo'),('inner','Interior')):
                        est,ref=values[label];refs.append(label+': '+ref)
                        vars[f'mu_{key}'].set(f'{est.mu:.12g}');vars[f'kt_{key}_kN_m3'].set(f'{est.kt:.12g}')
                    contact_source_var.set(' || '.join(refs))
                    selected_engine.set('MEF 3D experimental — contacto com atrito')
            except ValueError as exc: messagebox.showerror(APP_NAME,str(exc),parent=win)
        ttk.Button(content,text='Estimar μ e kt…',command=estimate_strap_contact).grid(row=row,column=0,sticky='w',pady=4)
        ttk.Button(content,text='Ver referência',command=lambda:messagebox.showinfo('Contacto solo–estrutura',contact_source_var.get() or 'Sem referência definida.',parent=win)).grid(row=row,column=1,sticky='w',pady=4)
        row+=1
        ttk.Label(content,text='ELU MEF 3D — combinações específicas (ex.: 12 17-19; vazio=desligado)').grid(
            row=row,column=0,sticky='w',pady=4)
        fem_elu_var=tk.StringVar(value=model.fem_elu_cases)
        ttk.Entry(content,textvariable=fem_elu_var,width=42).grid(row=row,column=1,sticky='ew',pady=4)
        row+=1
        ttk.Label(content,text='Face do pilar (apenas modo local s/t)').grid(row=row,column=0,sticky='w',pady=4)
        side_labels={'Exterior (lado s−)':'left','Interior (lado s+)':'right'}
        side=tk.StringVar(value=next(k for k,v in side_labels.items() if v==model.boundary_side))
        ttk.Combobox(content,textvariable=side,values=list(side_labels),
                     state='readonly',width=22).grid(row=row,column=1,sticky='ew',pady=4)
        row+=1
        def reuse_saved_pads():
            try:
                current=StrapModel(name=model.name,node_edge=edge_node.get(),
                      node_inner=next(n for n in available_nodes if n!=edge_node.get()),
                      boundary_side=side_labels[side.get()],ssi_engine=engine_labels[selected_engine.get()],
                      contact_source=contact_source_var.get().strip(),
                      fem_elu_cases=fem_elu_var.get().strip(),
                      pad_edge_orientation=model.pad_edge_orientation,pad_inner_orientation=model.pad_inner_orientation,
                      pad_edge_original=model.pad_edge_original,pad_inner_original=model.pad_inner_original,
                      **{key:_finite(var.get(),key) for key,var in vars.items()})
                imported,notes=strap_from_existing_pads(current,self.foundation_registry,self.node_coordinates)
                for key,var in vars.items():var.set(f'{getattr(imported,key):g}')
                for which in ('edge','inner'):
                    if getattr(imported,'pad_'+which+'_orientation')=='original':
                        orientation_modes[which].set('Preservar geometria original (XY global)')
                        # Restore original geometry in the editor's backing model.
                        setattr(model,'pad_'+which+'_original',getattr(imported,'pad_'+which+'_original'))
                if not notes:notes=['Nenhuma sapata isolada cadastrada para estes nós; mantenha valores manuais.']
                messagebox.showinfo(APP_NAME,'Geometria dos apoios\n\n'+'\n'.join(notes),parent=win)
            except Exception as exc:
                messagebox.showerror(APP_NAME,str(exc),parent=win)
        ttk.Button(content,text='Reutilizar dimensões das sapatas existentes',command=reuse_saved_pads).grid(
            row=row,column=0,columnspan=2,sticky='ew',pady=(8,3))
        row+=1
        ttk.Label(content,text='O modelo 1D só calcula a projeção longitudinal. Componentes transversais e torção NÃO são ignoradas: são apresentadas como PENDENTES na aba Resultados. O modo 3D OpenSeesPy é EXPERIMENTAL; atrito só com ks, kt, μ e fonte geotécnica. Sem EC7 GEO ou EC2 definitivo. A viga não apoia diretamente no terreno.',
                  foreground='#9d3f22',wraplength=500,justify='left').grid(
                  row=row,column=0,columnspan=2,sticky='w',pady=(12,4))
        content.columnconfigure(1,weight=1)
        result=[None]
        def accept():
            try:
                values={k:_finite(v.get(),k) for k,v in vars.items()}
                n1=edge_node.get();n2=next(n for n in available_nodes if n!=n1)
                proposed=StrapModel(name=model.name,node_edge=n1,node_inner=n2,
                                    boundary_side=side_labels[side.get()],
                                    beam_soil_contact=model.beam_soil_contact,
                                    ssi_engine=engine_labels[selected_engine.get()],
                                    contact_source=contact_source_var.get().strip(),
                                    fem_elu_cases=fem_elu_var.get().strip(),
                                    pad_edge_orientation=('original' if orientation_modes['edge'].get().startswith('Preservar') else 'local'),
                                    pad_inner_orientation=('original' if orientation_modes['inner'].get().startswith('Preservar') else 'local'),
                                    pad_edge_original=model.pad_edge_original,
                                    pad_inner_original=model.pad_inner_original,
                                    **values)
                if proposed.fem_elu_cases:
                    parse_case_spec(proposed.fem_elu_cases)
                    if proposed.ssi_engine not in ('experimental_3d','experimental_3d_friction'):
                        raise ValueError('Para calcular ELU MEF, selecione um dos motores 3D.')
                if proposed.ssi_engine=='experimental_3d_friction':
                    FrictionContact3D(proposed.kt_edge_kN_m3,proposed.kt_inner_kN_m3,
                                      proposed.mu_edge,proposed.mu_inner,proposed.contact_source).validate()
                _strap_reactions_geometry(proposed,self.node_coordinates)
                result[0]=proposed
                win.destroy()
            except (ExtendedInputError,ValueError,StopIteration,KeyError) as exc:
                messagebox.showerror(APP_NAME,str(exc),parent=win)
        ttk.Button(footer,text='Cancelar',command=win.destroy).pack(side='right',padx=5)
        ttk.Button(footer,text='Guardar geometria',style='Accent.TButton',
                   command=accept).pack(side='right',padx=5)
        win.protocol('WM_DELETE_WINDOW',win.destroy)
        self.root.wait_window(win)
        return result[0]

    def _site_calculate_registered(self, entry=None, explicit_model=False):
        """Compute the connected physical system by default, not isolated pairs."""
        if self._network_calculation_busy:return
        if self._network_mesh_busy or (self._project_export_worker is not None and self._project_export_worker.is_alive()) or self._extended_busy or (self._auto_worker is not None and self._auto_worker.is_alive()):
            messagebox.showwarning(APP_NAME,'Existe outro cálculo em curso. Conclua-o antes de iniciar um novo.');return
        if entry is None:
            selection=self.plan_tree.selection()
            if not selection:
                messagebox.showwarning(APP_NAME,'Selecione uma sapata ou viga para calcular.');return
            entry=self.foundation_registry[int(selection[0])]
        try:
            kind=entry['kind']
            if not explicit_model and role(entry)!='alternative' and kind in ('isolated','combined','strip','core','network'):
                if kind=='network' and role(entry)=='automatic' and not connected_sources(self.foundation_registry,entry):raise CalculationError('O conjunto já não tem ligações físicas. Selecione uma sapata.')
                names=list(member_names(entry)) if kind=='network' else [entry['name']]
                self.calculate_whole_project_gui(selected_names=names)
                return
            if not explicit_model and role(entry)!='alternative':
                try:
                    component=derive_component(self.foundation_registry,self.node_coordinates,entry)
                except NetworkError as original:
                    # Preview the full synchronization on a copy. No signing of
                    # unsupported edits and no partial changes on refusal/error.
                    from .connected_workflow import synchronize_component_geometry
                    candidate=copy.deepcopy(self.foundation_registry)
                    try:
                        selected=next(e for e in candidate if e['name']==entry['name'])
                        changed=synchronize_component_geometry(candidate,self.node_coordinates,selected)
                        if not changed:raise original
                        component=derive_component(candidate,self.node_coordinates,selected)
                    except (ValueError,TypeError,KeyError,StopIteration):
                        raise original
                    if not messagebox.askyesno('Atualizar ligações antes de calcular',
                        'A implantação do cadastro mudou. Atualizar as seguintes ligações para a geometria atual?\n\n'+
                        '\n'.join(changed)+'\n\nOs extremos físicos serão preservados/verificados; os cálculos anteriores serão invalidados. Não altera dimensões nem ações.',parent=self.root):return
                    self.foundation_registry=candidate
                    self.network_result=None;self._network_calculation_snapshot=None;self._network_display_result=None
                    self._refresh_foundation_registry();self._schedule_site_plan()
                    entry=selected
                if component is not None:
                    entry=install_component(self.foundation_registry,component);kind='network'
                elif role(entry)=='automatic':raise CalculationError('O conjunto já não tem ligações físicas. Selecione uma sapata.')
            if kind in ('isolated','combined','strip','core') and not explicit_model:
                linked=[x for x in associated_assemblies(self.foundation_registry,entry['name']) if x['kind']=='strap']
                if linked:raise CalculationError('Existem ligações de formato anterior. Converta-as para OpenSeesPy 3D antes do cálculo.')
            if kind=='network':
                if entry['network'].get('analysis_engine')!='opensees3d':raise CalculationError('Modelo anterior: reveja a ligação e guarde-a como OpenSeesPy 3D antes do cálculo.')
                issues=network_source_issues(entry['network'],self.foundation_registry,self.node_coordinates)
                if issues:raise CalculationError('Reconfirme a geometria das ligações:\n'+'\n'.join(issues))
                if len(network_components(entry['network']))!=1:raise CalculationError('O modelo contém grupos fisicamente desligados.')
                self._start_connected_calculation(entry, explicit_model or role(entry)=='alternative')
                return
            elif kind=='strap':
                raise CalculationError('Esta ligação pertence ao formato antigo. Recrie ou converta a viga no editor OpenSeesPy 3D; o cálculo 1D foi retirado da interface.')
            else:
                if kind in ('isolated','combined','strip','core') and self.vars['imef.enabled'].get():
                    self.calculate_whole_project_gui(selected_names=[entry['name']]);return
                self._site_load_registered(entry=entry)
                if kind=='isolated':
                    self.calculate()
                elif kind=='strip':
                    # Necessária tabela de cargas por metro, não pode ser inferida
                    # dos nós sem hipótese de repartição/tributação validada.
                    config=self._extended_config_from_gui()
                    if not config.line_cases and not config.core_line_cases:
                        self._navigate('geometry')
                        messagebox.showwarning(APP_NAME,
                             'A sapata corrida requer ações ELU/ELS por metro de parede.\n'
                             'Preencha a tabela na aba Tipologias / Materiais e volte a clicar Calcular.\n'
                             'As coordenadas dos nós definem a implantação, não as cargas por metro.')
                        return
                    self.calculate_extended_gui()
                else:self.calculate_extended_gui()
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc))

    def _start_connected_calculation(self,entry,explicit_model=False):
        # Primary models use the same validated selection and session cache.
        # Explicit alternatives remain isolated from primary project results.
        if not explicit_model:
            self.calculate_whole_project_gui(selected_names=list(member_names(entry)))
            return
        case_workers=2 if self._parallel_mef.get() else 1
        project=self.project_from_gui()
        registry=copy.deepcopy(self.foundation_registry)
        cfg=copy.deepcopy(entry['network'])
        fingerprint=foundation_input_fingerprint(project,entry)
        if not explicit_model:
            from .session_results import prune_results
            self._whole_results=prune_results(project,self._whole_results,affected=member_names(entry))
            self.foundation_registry=project.foundation_registry;self._refresh_project_result_rows()
        self._network_calculation_busy=True
        self._network_calculation_snapshot=None
        self.network_result=None;self._network_display_result=None
        self.network_mesh_audit=None;self.network_ec2_report=None
        self._network_set_report_text('Cálculo em curso…')
        self.network_status.set('A calcular o conjunto de fundações…')
        self._set_calculation_buttons_state('disabled')
        win=tk.Toplevel(self.root);self._network_progress_window=win
        win.title('Cálculo do conjunto');win.transient(self.root);win.resizable(False,False)
        panel=ttk.Frame(win,padding=20);panel.pack(fill='both',expand=True)
        ttk.Label(panel,text='Análise acoplada · OpenSeesPy 3D',style='Section.TLabel').pack(anchor='w')
        ttk.Label(panel,text=f'{len(cfg["members"])} sapatas · {len(cfg["beams"])} vigas',style='Sub.TLabel').pack(anchor='w',pady=(4,10))
        from .calculation_progress import calculation_progress, CalculationCancelled, checkpoint
        cancel=threading.Event();self._connected_monitor=self._build_calculation_monitor(panel,cancel)
        win.protocol('WM_DELETE_WINDOW',self._connected_monitor['request_cancel']);win.grab_set()
        self.status_var.set('A calcular conjunto ligado…')
        def worker():
            try:
                with calculation_progress(lambda *v:self._network_calculation_queue.put(('stage',v,entry['name'],fingerprint,explicit_model)),cancel):
                    result=solve_registered_network(cfg,registry,project,case_workers=case_workers)
                    checkpoint()
                self._network_calculation_queue.put(('ok',result,entry['name'],fingerprint,explicit_model))
            except CalculationCancelled as exc:self._network_calculation_queue.put(('cancelled',str(exc),entry['name'],fingerprint,explicit_model))
            except Exception as exc:self._network_calculation_queue.put(('error',str(exc),entry['name'],fingerprint,explicit_model))
        self._network_calculation_worker=threading.Thread(target=worker,daemon=True,name='FootingsEC7-connected')
        self._network_calculation_worker.start();self.root.after(150,self._poll_connected_calculation)

    def _poll_connected_calculation(self):
        self._update_calculation_monitor(self._connected_monitor)
        try:
            while True:
                state,result,name,signature,explicit=self._network_calculation_queue.get_nowait()
                if state!='stage':break
                self._update_calculation_monitor(self._connected_monitor,result)
        except queue.Empty:
            if self._network_calculation_busy:self.root.after(120,self._poll_connected_calculation)
            return
        self._network_calculation_busy=False;self._set_calculation_buttons_state('normal')
        win=self._network_progress_window
        self._connected_monitor['bar'].stop()
        try:win.grab_release();win.destroy()
        except tk.TclError:pass
        if state=='cancelled':
            self.status_var.set(str(result));self.network_status.set(str(result));return
        if state!='ok':
            self.status_var.set('Falha no cálculo do conjunto.');self.network_status.set(str(result));messagebox.showerror(APP_NAME,str(result));return
        try:
            entry=next(e for e in self.foundation_registry if e['name']==name and e['kind']=='network')
            project=self.project_from_gui()
            if foundation_input_fingerprint(project,entry)!=signature:raise CalculationError('Dados alterados durante a análise. Recalcule.')
            self.network_result=result;self._network_calculation_snapshot=(name,signature,explicit)
            self.strap_result=None;self.result=None;self.extended_result=None;self.batch_result=None
            record_calculation(project,entry,result.status,'conjunto: '+result.method)
            if not explicit:self._remember_individual_result(entry,result)
            self._show_network_result(result)
            self._set_unified_results(result,'network')
            self.results_mode_tabs.select(self.network_result_frame);self._navigate('results')
            self._refresh_foundation_registry();self._schedule_site_plan()
            self.status_var.set(f'{name}: {result.status} — EC2/EC7 por verificar.')
        except Exception as exc:
            self.network_result=None;self._network_calculation_snapshot=None;messagebox.showerror(APP_NAME,str(exc))

    def _show_strap_result(self,r:StrapResult)->None:
        diag=r.assembly_diagnostic
        lines=[f'CONJUNTO: {r.model.name}',f'NÓS: {r.model.node_edge} (bordo) / {r.model.node_inner} (interior)',
               f'ESTADO GLOBAL DO CONJUNTO: {r.status} — DIMENSIONAMENTO INTEGRAL PENDENTE',
               'Uma sapata calculada isoladamente usa reações ORIGINAIS, não as redistribuídas pela viga.',
               f'Sapata de bordo: {diag["foundation_edge"]} | Sapata interior: {diag["foundation_inner"]}',
               f'Viga: {diag["beam"]} | Geotecnia: {diag["geotechnical"]}',
               'Nenhuma aprovação local da viga valida automaticamente as duas sapatas.',
               f'BORDO: {r.model.B_edge:.2f} × {r.model.L_edge:.2f} × {r.model.h_edge:.2f} m',
               f'INTERIOR: {r.model.B_inner:.2f} × {r.model.L_inner:.2f} × {r.model.h_inner:.2f} m',
               f'VIGA: {r.model.beam_b:.2f} × {r.model.beam_h:.2f} m',
               '', 'CASO      COMB.      R1 [kN]    R2 [kN]    q1 [kPa]    q2 [kPa]    Mmax [kNm]    Vmax [kN]']
        gate=r.release_audit
        lines.extend(['',f'AUDITORIA DE PRONTIDÃO: {gate.status}',
                      f'{gate.blockers} pendências; {gate.verified_numeric} controlos numéricos consistentes.'])
        for e in gate.evidence:
            lines.append(f'  [{e.status}] {e.area} {e.case}: {e.evidence} | Ação: {e.next_step}')
        lines.append('')
        for c in r.cases:
            lines.append(f'{c.case:<9} {c.combination:<8} {c.R_edge:>10.2f} {c.R_inner:>11.2f} '
                         f'{fmt(c.q_edge_kpa,2):>11} {fmt(c.q_inner_kpa,2):>11} {c.M_beam_kNm:>13.2f} {c.V_beam_kN:>12.2f}')
        lines+=['', 'PASSAPORTE ESPACIAL (ações originais + pesos próprios, NÃO análise 3D):',
                'CASO / DA      FX[kN]      FY[kN]      FZ[kN]     MX[kNm]     MY[kNm]     MZ[kNm]']
        for c in r.cases:
            w=c.spatial_loads
            if w is not None:
                lines.append(f'{c.case} / {c.combination:<5} '+ ' '.join(f'{v:>11.3f}' for v in
                             (*w.force_kN,*w.moment_kNm)))
        mef_cases=[c for c in r.cases if c.opensees_3d is not None]
        if mef_cases:
            lines += ['', 'MEF 3D EXPERIMENTAL — não constitui dimensionamento final:']
            for c in mef_cases:
                z=c.opensees_3d
                lines.append(f'{c.case}: {z.status} · {z.mesh_nodes} nós / {z.mesh_shells} shells · {z.detail}')
                if z.executed:
                    lines.append(f'  qmax bordo/interior = {z.max_pressure_edge_kpa:.2f} / {z.max_pressure_inner_kpa:.2f} kPa; '
                        f'contacto = {z.contact_edge_percent:.1f} / {z.contact_inner_percent:.1f} %; '
                        f'ΔV={z.force_error_kN:.3g} kN, ΔMs={z.moment_error_kNm:.3g} kNm, '
                        f'ΔMt={z.transverse_moment_error_kNm:.3g} kNm')
                    if z.friction_ratio_peak is not None:
                        lines.append(f'  Contacto com atrito: aproveitamento local máximo '
                                     f'{100*z.friction_ratio_peak:.2f}%; '
                                     f'ΣRx={z.shear_reactions_kN[0]:.3f} kN; '
                                     f'ΣRy={z.shear_reactions_kN[1]:.3f} kN.')
                        lines.append('  Fecho 6D: ΔF='+str(tuple(round(v,5) for v in z.global_force_error_kN))
                                     +' kN; ΔM='+str(tuple(round(v,5) for v in z.global_moment_error_kNm))+' kNm.')
                    for tag,forces in z.beam_forces_local:
                        lines.append(f'  Viga MEF {tag}:  extremo i '
                            + ' '.join(f'{v:+.2f}' for v in forces[:6])
                            + '  | extremo j '
                            + ' '.join(f'{v:+.2f}' for v in forces[6:]))
                    if z.beam_forces_local:
                        lines.append('  Ordem: N,Vy,Vz (kN), T,My,Mz (kNm), eixos LOCAIS; '
                                     'esforços elásticos, não dimensionamento EC2.')
        geo_cases=[c for c in r.cases if getattr(c,'geo_review_3d',None) is not None]
        if geo_cases:
            lines += ['', 'EC7 — AUDITORIA GEO/ELS DAS REAÇÕES DE CONTACTO 3D (NÃO É APROVAÇÃO):']
            for c in geo_cases:
                gr=c.geo_review_3d
                lines.append(f'  {c.case}/{c.combination}: {gr.status}. {gr.detail}')
                for p in gr.pads:
                    which='Bordo' if p.pad_index==0 else 'Interior'
                    if p.eccentricity_B_m is not None:
                        lines.append(f'    {which}: N={p.N_contact_kN:.2f} kN; qmax={p.q_max_kPa:.2f} kPa; '
                                     f'eB={p.eccentricity_B_m:.4f} m; eL={p.eccentricity_L_m:.4f} m; '
                                     f'B′={p.B_eff_m:.3f} m; L′={p.L_eff_m:.3f} m.')
                    else:
                        lines.append(f'    {which}: sem compressão — verificar modelo.')
                for item in gr.bearing_screens:
                    label_pad='Bordo' if item.pad_index==0 else 'Interior'
                    ratio='—' if item.utilization_H0 is None else f'{item.utilization_H0:.3f}'
                    lines.append(f'    Triagem Anexo D: {label_pad}/{item.condition}, '
                                 f'V/Rd(H=0)={ratio} — {item.status}; NÃO APROVA.')
                for item in gr.inclined_bearing_screens:
                    lab='Bordo' if item.pad_index==0 else 'Interior'
                    ratio='—' if item.utilization_inclined is None else f'{item.utilization_inclined:.3f}'
                    lines.append(f'    GEO D.4, H individual — {lab}/{item.condition}: '
                                 f'H={item.horizontal_kN:.2f} kN; V/Rd(H)={ratio}; '
                                 f'{item.status}; NÃO APROVA.')
                for item in gr.pad_sliding_screens:
                    lab='Bordo' if item.pad_index==0 else 'Interior'
                    ratio='—' if item.utilization is None else f'{item.utilization:.3f}'
                    lines.append(f'    Deslizamento individual — {lab}/{item.condition}: '
                                 f'H={item.H_contact_kN:.2f} kN; H/R={ratio}; '
                                 f'{item.status}; NÃO APROVA.')
                for item in gr.sliding_screens:
                    ratio='—' if item.utilization is None else f'{item.utilization:.3f}'
                    lines.append(f'    Triagem deslizamento {item.condition}: '
                                 f'H/Rd,sem passivo={ratio} — {item.status}; NÃO APROVA.')
                for pending in gr.prerequisites:
                    lines.append('    PENDENTE: '+pending)
            lines.append('  GEO EC7 §6.5 e assentamentos EC7 §6.6 continuam por demonstrar.')
        ssi_cases=[c for c in r.cases if c.ssi is not None]
        if ssi_cases:
            lines += ['', 'INTERAÇÃO ELS (Winkler unilateral, ks fornecido — ensaio indicativo):',
                      'CASO       s_bordo [mm]  s_inter [mm]  Δs [mm]  qmax_bordo [kPa]  qmax_int [kPa]  CONTACTO (%)']
            for c in ssi_cases:
                t=c.ssi
                lines.append(f'{c.case:<10} {t.w_edge_mm:>12.3f} {t.w_inner_mm:>12.3f} '
                             f'{t.differential_mm:>9.3f} {t.q_edge_max_kpa:>17.2f} '
                             f'{t.q_inner_max_kpa:>16.2f} '
                             +(f'100/100' if t.full_contact else f'{100*t.contact_edge_ratio:.1f}/{100*t.contact_inner_ratio:.1f} — PARCIAL; VERIFICAR'))
            lines += ['ATENÇÃO: contacto parcial é apenas uma previsão do modelo; NÃO substitui assentamentos EC7;'
                      'o contacto unilateral é indicativo e as verificações de compatibilidade continuam pendentes.']
        else:
            lines += ['', 'INTERAÇÃO ELS: não calculada. Forneça ks para ambas as sapatas no editor.']
        if any(c.out_of_plane for c in r.cases):
            lines+=['', 'ATENÇÃO: EXISTEM AÇÕES TRANSVERSAIS / TORÇÃO NÃO VERIFICADAS. Apenas a projeção longitudinal é calculada.',
                    'CASO      Ht bordo [kN]    Ht interior [kN]   ΣHt [kN]   Mroll [kNm]']
            for c in r.cases:
                o=c.out_of_plane
                if o:lines.append(f'{c.case:<9} {o["Ht_edge_kN"]:>13.3f} {o["Ht_inner_kN"]:>18.3f} {o["Ht_total_kN"]:>10.3f} {o["M_roll_est_kNm"]:>13.3f}')
        lines += ['', 'PRÉ-DIMENSIONAMENTO DA VIGA — EC2 (não é aprovação final):']
        for c in r.cases:
            if not c.kind.upper().startswith("ELU"):continue
            b=c.beam_design
            if b is None:continue
            s=b.shear
            lines += [f'{c.case} {c.combination}: vão livre {b.span.x_right-b.span.x_left:.3f} m; '
                      f'M+={b.span.m_max:.2f}, M-={b.span.m_min:.2f} kNm; '
                      f'V={s.ved_kN:.2f} kN',
                      f'  Inferior As,req={b.bottom.as_required_mm2:.0f} mm²; '
                      f'proposta {b.bottom.bars}Ø{b.bottom.diameter_mm} '
                      f'({b.bottom.as_provided_mm2:.0f} mm²)',
                      f'  Superior As,req={b.top.as_required_mm2:.0f} mm²; '
                      f'proposta {b.top.bars}Ø{b.top.diameter_mm} '
                      f'({b.top.as_provided_mm2:.0f} mm²)',
                      f'  Estribos: {s.legs} ramos Ø{s.diameter_mm}/{s.spacing_mm} mm; '
                      f'VRd,max={s.vrdmax_kN:.2f} kN',
                      '  Confirme ancoragens, regiões D, rigidez e ligações (pendentes).']
        if any(getattr(c.opensees_3d,'stm_domain_reviews',()) for c in r.cases if c.opensees_3d):
            lines+=['', 'EC2 — DOMÍNIO DO MODELO DE ESCORAS E TIRANTES (2D/3D):']
            for c in r.cases:
                if c.opensees_3d is None:continue
                for st in getattr(c.opensees_3d,'stm_domain_reviews',()):
                    which='Bordo' if st.pad_index==0 else 'Interior'
                    lines.append(f'  ELU {c.case}/{c.combination} {which}: {st.status}; '
                                 f'F transversal={st.normal_shear_kN:.2f} kN; '
                                 f'T viga={st.beam_torsion_kNm:.2f} kNm; '
                                 f'M vertical={st.out_of_plane_bending_kNm:.2f} kNm. '
                                 'Exige topologia STM explícita e verificação EC2 dos nós.')
        if any(getattr(c.opensees_3d,'d_region_reviews',()) for c in r.cases if c.opensees_3d):
            lines+=['', 'EC2 — ZONAS D / AMARRAÇÃO RETA DA VIGA (GEOMETRIA, NÃO APROVAÇÃO):']
            for c in r.cases:
                if c.opensees_3d is None:continue
                for d in getattr(c.opensees_3d,'d_region_reviews',()):
                    pad='Bordo' if d.pad_index==0 else 'Interior'
                    available=f'{d.usable_straight_length_mm:.0f}' if d.usable_straight_length_mm is not None else '—'
                    need=f'{d.lb_screen_mm:.0f}' if d.lb_screen_mm is not None else '—'
                    lines.append(f'  ELU {c.case}/{c.combination} {pad}: {d.status}; '
                                 f'prolongamento={available} mm; lb,ref={need} mm; '
                                 'verificar escoras/tirantes e pormenorização real.')
        if any(c.pad_design_3d for c in r.cases):
            lines += ['', 'EC2 — DUAS SAPATAS / TRIAGEM DE CORTE E GEOMETRIA DO PUNÇOAMENTO',
                      'Atenção: QGauss/VRd,c NÃO constitui verificação resistente na secção crítica.']
            for c in r.cases:
                for pr in c.pad_design_3d:
                    name='Bordo' if pr.pad_index==0 else 'Interior'
                    lines.append(f'  ELU {c.case}/{c.combination}: sapata {name} — {pr.status}')
                    for face in (pr.B,pr.L):
                        if face is None:continue
                        ratio=f'{face.shear_ratio:.3f}' if face.shear_ratio is not None else '—'
                        vrd=f'{face.shear_vrdc_kN_m:.1f}' if face.shear_vrdc_kN_m is not None else '—'
                        lines.append(f'    {face.direction}: QGauss={face.shear_env_kN_m:.1f} kN/m; '
                                     f'VRd,c indicativo={vrd} kN/m; rácio={ratio}; {face.shear_screen}')
                    cuts=pr.critical_sections
                    if cuts is not None:
                        lines.append(f'    Cortes à face e a d — {cuts.status}; '
                                     f'V máx (sem cruzamento de viga)='
                                     f'{cuts.max_shear_kN_m if cuts.max_shear_kN_m is not None else "—"} kN/m; '
                                     f'M máx (sem cruzamento de viga)='
                                     f'{cuts.max_moment_kNm_m if cuts.max_moment_kNm_m is not None else "—"} kNm/m.')
                        for sec in cuts.cuts:
                            lines.append(f'      {sec.direction}{sec.side} {sec.reference}: '
                                         f'{sec.status}; '
                                         f'|V|/m={sec.demand_shear_kN_m if sec.demand_shear_kN_m is not None else "—"}; '
                                         f'|M|/m={sec.demand_moment_kNm_m if sec.demand_moment_kNm_m is not None else "—"}.')
                            if sec.beam_corridor is not None and sec.beam_corridor.crosses_cut:
                                region=sec.beam_corridor
                                lines.append(f'        Região D / faixa da viga: largura={region.width_m:.3f} m; '
                                             f'área de contacto={region.area_m2:.3f} m²; '
                                             f'força vertical externa={region.net_force_kN:.3f} kN; '
                                             f'momento externo={region.first_moment_kNm:.3f} kNm; '
                                             'NÃO utilizar como VEd/MEd EC2.')
                    geo=pr.punching_geometry
                    if geo is not None:
                        lines.append(f'    Perímetro de punçoamento (apenas geometria): {geo.status}; '
                                     f'folga mínima={min(geo.free_edge_m):.3f} m; 2d={geo.two_d_m:.3f} m.')
                    else:
                        lines.append('    Perímetro de punçoamento: geometria não confirmada.')
            lines.append('    Corte em secções críticas, punçoamento e ancoragens continuam PENDENTES.')
        lines += ['', 'VERIFICAÇÕES (incluindo pendências):']
        for c in r.cases:
            for check in c.checks:
                lines.append(f'{check.status:<10} {check.case:<12} {check.group} / {check.name}: '
                             f'{check.value:.2f} {check.unit}' if check.value is not None else
                             f'{check.status:<10} {check.case:<12} {check.group} / {check.name}')
        lines+=['','LIMITAÇÕES:']+['• '+w for w in r.warnings]+['','REFERÊNCIAS:']+['• '+ref for ref in r.references]
        self._set_unified_results(r,"strap")
        widget=self.strap_result_text
        widget.configure(state='normal');widget.delete('1.0','end');widget.insert('1.0','\n'.join(lines));widget.configure(state='disabled')

    def _site_export_strap_mesh(self):
        """Exporta malha 3D (e resultados só quando executados) para ParaView.

        Não gera deslocamentos/pressões quando OpenSeesPy não está disponível.
        """
        r=self.strap_result
        if r is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro a viga de equilíbrio.')
            return
        try:
            from .strap import build_strap_site_mesh
            from .mesh_export import write_vtk_3d
            current=self.project_from_gui()
            current.node_coordinates=dict(self.node_coordinates)
            item=next((i for i in self.foundation_registry
                       if i['name']==r.model.name and 'strap' in i),None)
            if item is None or json.dumps({'base':current.to_dict(),'strap':item['strap']},
                                          sort_keys=True,default=str)!=getattr(self,'_strap_inputs_snapshot',None):
                raise CalculationError('Dados alterados desde o último cálculo: recalcule antes de exportar.')
            g=_strap_reactions_geometry(r.model,self.node_coordinates)
            m=r.model
            if g['preserved_original']:
                # Geometria para INSPEÇÃO do projeto, sem importar campo de
                # deslocamentos de uma malha com outra topologia.
                mesh=build_strap_site_mesh(m,g)
                origin=(g['origin_x'],g['origin_y'])
                valid_case=None
                result=None
                initial=m.name+'_IMPLANTACAO_XY_MALHA.vtk'
            else:
                # Preserva o fluxo de exportação de resultados FE compatíveis
                # com a malha mecânica experimental do modelo local legado.
                from .opensees_3d import Pad3D, build_mesh_3d
                ks1=m.ks_edge_kN_m3 or 1.
                ks2=m.ks_inner_kN_m3 or 1.
                pads=(Pad3D('Bordo',0.,m.B_edge,m.L_edge,m.h_edge,ks1),
                      Pad3D('Interior',g['center_distance'],m.B_inner,m.L_inner,m.h_inner,ks2))
                mesh=build_mesh_3d(pads,azimuth_deg=g['azimuth_deg'])
                valid_case=next((c for c in r.cases if c.opensees_3d is not None
                                 and c.opensees_3d.executed),None)
                result=valid_case.opensees_3d if valid_case else None
                ux,uy=g['axis_s_x'],g['axis_s_y']
                origin=(g['origin_x']+g['c_edge']*ux,
                        g['origin_y']+g['c_edge']*uy)
                initial=m.name+'_MEF3D_'+(valid_case.case if valid_case else 'APENAS_MALHA')+'.vtk'
            path=filedialog.asksaveasfilename(defaultextension='.vtk',
                    initialfile=initial,
                    filetypes=[('ParaView / VTK','*.vtk')])
            if not path:return
            write_vtk_3d(mesh,path,result,offset_xy=origin)
            desc=('malha e resultados ELS '+valid_case.case if valid_case and result is not None
                  else 'APENAS implantação geométrica XY, sem resultados OpenSeesPy')
            self.status_var.set(f'{m.name}: VTK exportado ({desc}).')
            if result is None:
                messagebox.showinfo(APP_NAME,'Malha exportada apenas com geometria. '
                    'Não há pressões nem assentamentos: não existem resultados MEF 3D '
                    'compatíveis e executados para esta malha.')
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc))

    def _site_export_strap_html(self):
        r=self.strap_result
        if r is None:
            messagebox.showwarning(APP_NAME,'Calcule primeiro uma viga de equilíbrio.');return
        try:
            current=self.project_from_gui()
            current.node_coordinates=dict(self.node_coordinates)
            item=next((i for i in self.foundation_registry if i['name']==r.model.name and 'strap' in i),None)
            if item is None or json.dumps({'base':current.to_dict(),'strap':item['strap']},sort_keys=True,default=str)!=getattr(self,'_strap_inputs_snapshot',None):
                raise CalculationError('Os dados foram alterados desde o último cálculo. Recalcule antes de exportar.')
            path=filedialog.asksaveasfilename(defaultextension='.html',initialfile=r.model.name+'_viga_equilibrio_PRELIMINAR.html',
                                              filetypes=[('Relatório HTML','*.html')])
            if not path:return
            doc=professionally_format_strap_report(strap_result_to_html(r),r)
            Path(path).write_text(doc,encoding='utf-8')
            self.status_var.set(f'{r.model.name}: relatório preliminar exportado para {Path(path).name}')
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc))

    def _site_delete_registered(self):
        selection=self.plan_tree.selection()
        if not selection:return
        index=int(selection[0]);name=self.foundation_registry[index]['name']
        if self.foundation_registry[index]['kind'] in ('isolated','combined','strip','core'):
            linked=associated_assemblies(self.foundation_registry,name)
            if linked:
                messagebox.showerror(APP_NAME,
                    f'{name} pertence às redes/vigas: '+', '.join(x['name'] for x in linked)
                    +'. Elimine ou edite primeiro essas ligações, para não criar referências inválidas.')
                return
        if not messagebox.askyesno(APP_NAME,f'Eliminar {name} do cadastro? Não elimina nós/reacções.'):
            return
        del self.foundation_registry[index]
        self._refresh_foundation_registry();self._schedule_site_plan()
        self.status_var.set(f'{name}: removida do cadastro. Guarde o projeto para aplicar a alteração.')

    def _build_results_tab(self) -> None:
        page=self.tabs["results"]
        header=ttk.Frame(page);header.pack(fill="x",padx=7,pady=(4,6));self._results_header=header
        ttk.Label(header,text="Resultados e verificações",style="Section.TLabel").pack(side="left")
        self.project_export_btn=ttk.Button(header,text="Exportar projeto completo (ZIP)",command=self.export_project_gui)
        self.project_export_btn.pack(side="right",padx=4)
        self.results_mode_tabs=ttk.Notebook(page)
        self.results_mode_tabs.pack(fill="both",expand=True)
        f=ttk.Frame(self.results_mode_tabs,padding=3)
        self.ext_results_frame=ttk.Frame(self.results_mode_tabs,padding=4)
        self.overview_frame=ttk.Frame(self.results_mode_tabs,padding=8)
        self.results_mode_tabs.add(self.overview_frame,text="Síntese geral")
        self._build_unified_overview(self.overview_frame)
        self._build_project_results_view()
        self.isolated_result_frame=f
        self.results_mode_tabs.add(f,text="Isoladas / vários nós")
        self.results_mode_tabs.add(self.ext_results_frame,text="Duplas / Corridas / Núcleos")
        self.strap_result_frame=ttk.Frame(self.results_mode_tabs,padding=6)
        # Historical 1D results are not exposed as an active calculation tab.
        self.network_result_frame=ttk.Frame(self.results_mode_tabs,padding=6)
        self.results_mode_tabs.add(self.network_result_frame,text='Conjuntos · 3D')
        ttk.Label(self.network_result_frame,text='CONJUNTO DE FUNDAÇÕES',style='Title.TLabel').pack(anchor='w')
        self.network_status=tk.StringVar(value='Sem análise seleccionada.')
        ttk.Label(self.network_result_frame,textvariable=self.network_status,wraplength=1150,
                  style='Sub.TLabel').pack(anchor='w',fill='x',pady=(3,5))
        filterline=ttk.Frame(self.network_result_frame);filterline.pack(fill='x',pady=(0,5))
        ttk.Label(filterline,text='Combinações:').pack(side='left',padx=(0,4))
        self.network_case_filter=tk.StringVar(value='Todos')
        select_cases=ttk.Combobox(filterline,textvariable=self.network_case_filter,
                    values=('Todos','Aceites','Rejeitadas','Bloqueados','ELU','ELS','Não bloqueados'),state='readonly',width=19)
        select_cases.pack(side='left',padx=(0,8))
        select_cases.bind('<<ComboboxSelected>>',lambda _:self._network_render_case_list())
        self.network_case_search=tk.StringVar()
        ttk.Label(filterline,text='Pesquisar').pack(side='left')
        ttk.Entry(filterline,textvariable=self.network_case_search,width=12).pack(side='left',padx=3)
        self.network_case_search.trace_add('write',lambda *_:self._network_render_case_list())
        ttk.Button(filterline,text='Síntese',command=self._network_show_summary).pack(side='left',padx=3)
        exports=ttk.Menubutton(filterline,text='Exportar conjunto')
        em=tk.Menu(exports,tearoff=False)
        for fmt,title in (('xlsx','XLSX — dados integrais'),('pdf','PDF — memória integral'),('html','HTML — memória navegável')):em.add_command(label=title,command=lambda fmt=fmt:self._export_network_gui(fmt))
        em.add_command(label='PDF — síntese técnica',command=lambda:self._export_network_gui('pdf',profile='sintese'))
        exports.configure(menu=em);exports.pack(side='right',padx=3)
        casewrap=ttk.Frame(self.network_result_frame);casewrap.pack(fill='x',pady=(0,5))
        cols=('case','kind','status','diagnosis')
        self.network_case_tree=ttk.Treeview(casewrap,columns=cols,
                                          show='headings',height=5,selectmode='browse')
        for key,label,width in (('case','Caso',100),('kind','Tipo',85),
                                ('status','Estado',105),('diagnosis','Motivo / próximo passo',740)):
            self.network_case_tree.heading(key,text=label)
            self.network_case_tree.column(key,width=width,anchor='w',stretch=(key=='diagnosis'))
        self.network_case_tree.tag_configure('blocked',background='#ffeded')
        self.network_case_tree.tag_configure('pending',background='#f4f7fa')
        self.network_case_tree.grid(row=0,column=0,sticky='nsew')
        case_scroller=ttk.Scrollbar(casewrap,orient='vertical',command=self.network_case_tree.yview)
        case_xscroll=ttk.Scrollbar(casewrap,orient='horizontal',command=self.network_case_tree.xview)
        self.network_case_tree.configure(yscrollcommand=case_scroller.set,
                                         xscrollcommand=case_xscroll.set)
        case_scroller.grid(row=0,column=1,sticky='ns')
        case_xscroll.grid(row=1,column=0,sticky='ew')
        casewrap.columnconfigure(0,weight=1)
        casewrap.rowconfigure(0,weight=1)
        self.network_case_tree.bind('<<TreeviewSelect>>',self._network_show_selected_case)
        self._network_display_result=None
        wrap=ttk.Frame(self.network_result_frame);wrap.pack(fill='both',expand=True)
        self.network_result_text=tk.Text(wrap,wrap='none',font=('Courier New',10),state='disabled')
        sbar=ttk.Scrollbar(wrap,orient='vertical',command=self.network_result_text.yview)
        hbar=ttk.Scrollbar(wrap,orient='horizontal',command=self.network_result_text.xview)
        self.network_result_text.configure(yscrollcommand=sbar.set,xscrollcommand=hbar.set)
        self.network_result_text.grid(row=0,column=0,sticky='nsew')
        sbar.grid(row=0,column=1,sticky='ns');hbar.grid(row=1,column=0,sticky='ew')
        wrap.columnconfigure(0,weight=1);wrap.rowconfigure(0,weight=1)
        bottom=ttk.Frame(self.network_result_frame);bottom.pack(fill='x',pady=4)
        more=ttk.Menubutton(bottom,text='Auditorias e dados de detalhe…')
        mm=tk.Menu(more,tearoff=False)
        mm.add_command(label='Ver detalhe integral',command=self._network_show_full)
        for title,command in (
            ('Relatório de diagnóstico (.txt)',self._export_network_text),('Combinações (.csv)',self._export_network_cases_csv),
            ('Pressões nodais (.csv)',self._export_network_contact_csv),('Cargas espaciais (.csv)',self._export_network_spatial_csv),
            ('Cortes de placa (.csv)',self._export_network_plate_sections_csv),('Esforços Shell (.csv)',self._export_network_plate_elements_csv),
            ('Nervuras e faixas (.csv)',self._export_network_rib_profiles_csv),('Subdomínios (.csv)',self._export_network_subdomain_csv),
            ('Auditar convergência automaticamente',self._network_mesh_audit_start),('Exportar auditoria de malha (.json)',self._export_network_mesh_audit),
            ('Auditar armaduras EC2 (JSON)',self._network_ec2_audit),('Exportar auditoria EC2 (.json)',self._export_network_ec2_audit)):
            mm.add_command(label=title,command=command)
        more.configure(menu=mm);more.pack(side='left')
        self.network_mesh_btn=more
        ttk.Label(bottom,text='As verificações EC2/EC7 continuam por concluir.',style='Sub.TLabel').pack(side='left',padx=10)
        ttk.Label(self.strap_result_frame,text='VIGAS DE EQUILÍBRIO · DETALHE DE CÁLCULO',style='Title.TLabel').pack(anchor='w')
        self.strap_result_text=tk.Text(self.strap_result_frame,wrap='word',font=('Courier New',10),state='disabled')
        ss=ttk.Scrollbar(self.strap_result_frame,orient='vertical',command=self.strap_result_text.yview)
        self.strap_result_text.configure(yscrollcommand=ss.set)
        ss.pack(side='right',fill='y');self.strap_result_text.pack(fill='both',expand=True)
        controls=ttk.Frame(self.strap_result_frame)
        controls.pack(anchor='e',pady=4)
        ttk.Button(controls,text='Exportar malha 3D (.vtk)',
                   command=self._site_export_strap_mesh).pack(side='left',padx=4)
        ttk.Button(controls,text='Exportar relatório HTML',
                   command=self._site_export_strap_html).pack(side='left',padx=4)
        self.batch_results_frame=ttk.LabelFrame(f,text="Síntese do lote — duplo clique para examinar um nó",padding=5)
        bcols=("node","footing","status","B","L","h","qelu","qsls","failures","pending","reinforcements","notes")
        self.batch_tree=ttk.Treeview(self.batch_results_frame,columns=bcols,show="headings",height=8,selectmode="browse")
        bheads=("Nó","Fundação","Estado","B (m)","L (m)","h (m)","q ELU max (kPa)","q ELS max (kPa)","NÃO OK","VERIFICAR","Armaduras X / Y","Verificação / observações")
        for key,title in zip(bcols,bheads):
            self.batch_tree.heading(key,text=title);self.batch_tree.column(key,width=90 if key not in ("reinforcements","notes") else 230,anchor="w")
        self.batch_tree.tag_configure("OK",background="#e8f5e9");self.batch_tree.tag_configure("NÃO OK",background="#fdecea");self.batch_tree.tag_configure("VERIFICAR",background="#fff8e1");self.batch_tree.tag_configure("ERRO",background="#fdecea")
        self.batch_tree.pack(fill="both",expand=True)
        self.batch_tree.bind("<<TreeviewSelect>>",self._on_select_batch_node)
        self.batch_tree.bind("<Double-1>",self._on_select_batch_node)
        self.batch_results_frame.pack_forget()
        paned=ttk.Panedwindow(f,orient="horizontal"); paned.pack(fill="both",expand=True);self.results_paned=paned
        left=ttk.Frame(paned); right=ttk.Frame(paned); paned.add(left,weight=3); paned.add(right,weight=2)
        cols=("group","check","value","limit","util","status","ref")
        self.tree=ttk.Treeview(left,columns=cols,show="headings",height=18)
        widths=(120,250,105,105,75,85,150)
        for c,w in zip(cols,widths): self.tree.heading(c,text={"group":"Grupo","check":"Verificação","value":"Actuante","limit":"Limite","util":"Util.","status":"Estado","ref":"Referência"}[c]); self.tree.column(c,width=w,anchor="w")
        ysb=ttk.Scrollbar(left,orient="vertical",command=self.tree.yview); self.tree.configure(yscrollcommand=ysb.set)
        self.tree.pack(side="left",fill="both",expand=True); ysb.pack(side="right",fill="y")
        self.tree.tag_configure("OK",background="#e8f5e9"); self.tree.tag_configure("NÃO OK",background="#fdecea"); self.tree.tag_configure("VERIFICAR",background="#fff8e1"); self.tree.tag_configure("INFORMATIVO",background="#eef3f8")
        self.summary=tk.Text(right,wrap="word",font=("Courier New",10)); self.summary.pack(fill="both",expand=True)
        self.ext_results_scroll=ScrollableFrame(self.ext_results_frame,fit_width=True)
        self.ext_results_scroll.pack(fill="both",expand=True)
        self._build_extended_results_view(self.ext_results_scroll.inner)


    def _build_unified_overview(self,parent):
        ttk.Label(parent,text='SÍNTESE DE VERIFICAÇÕES',style='Title.TLabel').pack(anchor='w')
        ttk.Label(parent,text='Apresentação uniforme das tipologias · Não confundir resultados MEF com verificação EC2/EC7.',
                  style='Sub.TLabel').pack(anchor='w',pady=(1,12))
        top=ttk.Frame(parent);top.pack(fill='x',pady=(0,10))
        self.unified_values={}
        for i,(key,title) in enumerate((('name','FUNDAÇÃO'),('state','ESTADO GLOBAL'),
                    ('cases','COMBINAÇÕES'),('failures','NÃO CONFORMIDADES'),('pending','POR VERIFICAR'))):
            f=ttk.LabelFrame(top,text=title,padding=(10,8));f.grid(row=0,column=i,sticky='nsew',padx=3)
            top.columnconfigure(i,weight=1)
            var=tk.StringVar(value='—');self.unified_values[key]=var
            ttk.Label(f,textvariable=var,font=('Segoe UI',12,'bold')).pack(anchor='w')
        self.unified_method=tk.StringVar(value='Sem resultados. Selecione uma fundação na planta e clique Calcular.')
        self.unified_method_label=ttk.Label(parent,textvariable=self.unified_method,wraplength=900)
        self.unified_method_label.pack(anchor='w',pady=(0,9))
        filters=ttk.Frame(parent);filters.pack(fill='x',pady=(0,7))
        ttk.Label(filters,text='Estado:').pack(side='left',padx=(0,5))
        self.unified_filter=tk.StringVar(value='Condicionantes agrupadas')
        opts=['Condicionantes agrupadas','Pendentes e não conformes','Todos','NÃO OK','BLOQUEADO','VERIFICAR','OK','NÃO APLICÁVEL','INFORMATIVO']
        ctrl=ttk.Combobox(filters,values=opts,textvariable=self.unified_filter,width=27,state='readonly')
        ctrl.pack(side='left',padx=(0,6));ctrl.bind('<<ComboboxSelected>>',lambda _e:self._refresh_unified_tree())
        self.unified_search=tk.StringVar()
        ttk.Label(filters,text='Pesquisar').pack(side='left',padx=2)
        search=ttk.Entry(filters,textvariable=self.unified_search,width=13);search.pack(side='left',fill='x',expand=True,padx=3)
        self.unified_search.trace_add('write',lambda *_:self._refresh_unified_tree())
        search.bind('<Escape>',lambda _:self.unified_search.set(''))
        ttk.Button(filters,text='Detalhes',command=self._unified_open_details).pack(side='left',padx=3)
        more=ttk.Menubutton(filters,text='Mais…');menu=tk.Menu(more,tearoff=False)
        menu.add_command(label='Ver texto completo da verificação',command=self._unified_show_full_check)
        menu.add_command(label='Âmbito e bloqueios da RC',command=self._show_rc_scope)
        menu.add_command(label='Abrir modelo OpenSeesPy',command=lambda:self._navigate('opensees'))
        more.configure(menu=menu);more.pack(side='left',padx=3)
        ttk.Label(parent,text='VERIFICAÇÕES · selecione uma linha para consultar a referência e a nota',
                  font=('Segoe UI',10,'bold')).pack(anchor='w',pady=(4,5))
        body=ttk.Frame(parent);body.pack(fill='both',expand=True)
        cols=('status','case','group','check','value','ref','count')
        self.unified_tree=ttk.Treeview(body,columns=cols,show='headings',height=13,selectmode='browse')
        for k,title,w in zip(cols,('Estado','Combinação / exemplo','Grupo','Verificação','Valor','Referência','Casos'),
                             (105,146,120,305,130,145,58)):
            self.unified_tree.heading(k,text=title)
            self.unified_tree.column(k,width=w,anchor='w')
        y=ttk.Scrollbar(body,orient='vertical',command=self.unified_tree.yview)
        x=ttk.Scrollbar(body,orient='horizontal',command=self.unified_tree.xview)
        self.unified_tree.configure(yscrollcommand=y.set,xscrollcommand=x.set)
        self.unified_tree.grid(row=0,column=0,sticky='nsew');y.grid(row=0,column=1,sticky='ns');x.grid(row=1,column=0,sticky='ew')
        body.rowconfigure(0,weight=1);body.columnconfigure(0,weight=1)
        for status,color in (('NÃO OK','#fde7e7'),('VERIFICAR','#fff4db'),
                             ('OK','#eaf5f0'),('BLOQUEADO','#e7e9ed'),('NÃO APLICÁVEL','#edf1f4')):
            self.unified_tree.tag_configure(status,background=color)
        self.unified_tree.bind('<<TreeviewSelect>>',self._unified_select_check)
        self.unified_tree.bind('<Double-1>',lambda _e:self._unified_show_full_check())

        self.unified_note=tk.StringVar(value='Selecione uma verificação.')
        self.unified_note_label=ttk.Label(parent,textvariable=self.unified_note,wraplength=900)
        self.unified_note_label.pack(fill='x',pady=(9,2))
        parent.bind('<Configure>',lambda e:(self.unified_note_label.configure(wraplength=max(310,e.width-40)),
                                            self.unified_method_label.configure(wraplength=max(310,e.width-40))),add='+')
        self._overview=None;self._overview_kind=''

    def _show_rc_scope(self):
        """Contrato de lançamento: informativo e comum a todas as tipologias."""
        from .rc_acceptance import PROFILE, REQUIREMENTS
        pending=[name for name, _, status in REQUIREMENTS if status != 'PASS']
        messagebox.showinfo(
            'FootingsEC7 — âmbito de Release Candidate',
            'PERFIL PROPOSTO: '+PROFILE+'\n'
            'Estado: NÃO QUALIFICADO PARA RC.\n\n'
            'Permitido no âmbito limitado: importação, modelação, análise numérica, '
            'pré-dimensionamento e relatórios auditáveis.\n'
            'Não permitido: aprovação automática GEO/STR EC2/EC7 do conjunto.\n\n'
            'REQUISITOS PENDENTES:\n- '+'\n- '.join(pending)+'\n\n'
            'O êxito do OpenSeesPy não certifica a segurança da fundação.')

    def _set_unified_results(self,result,kind):
        overview=summarize(result,kind)
        self._overview=overview;self._overview_kind=kind
        self.unified_search.set('')
        self.unified_values['name'].set(overview.name)
        self.unified_values['state'].set(overview.status)
        self.unified_values['cases'].set(str(overview.combinations))
        self.unified_values['failures'].set(str(overview.failed))
        self.unified_values['pending'].set(str(overview.pending))
        self.unified_method.set(overview.typology+' · '+overview.method+' · Selecione «Todos» para consultar todas as combinações.')
        if kind=='strap':
            unusual=exceptional_settlements(result)
            if unusual:self.unified_method.set(self.unified_method.get()+' · ALERTA DE PLAUSIBILIDADE: '+unusual[0])
        self._refresh_unified_tree()

    def _refresh_unified_tree(self):
        if not hasattr(self,'unified_tree'):return
        for row in self.unified_tree.get_children():self.unified_tree.delete(row)
        if self._overview is None:return
        selection=self.unified_filter.get()
        from .ui_workflow import normalized
        tokens=normalized(self.unified_search.get()).split()
        def matches(c):return all(t in normalized(' '.join(str(v) for v in (c.combination,c.group,c.check,c.status,c.value,c.reference,c.note))) for t in tokens)
        if selection=='Condicionantes agrupadas':
            # Uma linha por verificação, estado e grupo; nunca confundir
            # o número de ocorrências com resultados independentes aprovados.
            groups={}
            for i,c in enumerate(self._overview.checks):
                if c.status not in ('NÃO OK','BLOQUEADO','VERIFICAR') or not matches(c):continue
                key=(c.group,c.check,c.status)
                groups.setdefault(key,[]).append(i)
            ordered=sorted(groups.items(),key=lambda item:({'NÃO OK':0,'BLOQUEADO':1,'VERIFICAR':2}.get(item[0][2],3),-len(item[1]),item[0]))
            for key,indices in ordered:
                i=indices[0];c=self._overview.checks[i]
                display=c.combination+(f' (+{len(indices)-1})' if len(indices)>1 else '')
                self.unified_tree.insert('','end',iid=str(i),
                    values=(c.status,display,c.group,c.check,c.value,c.reference,len(indices)),tags=(c.status,))
            return
        for i,c in enumerate(self._overview.checks):
            if not matches(c):continue
            if selection=='Pendentes e não conformes' and c.status not in ('NÃO OK','BLOQUEADO','VERIFICAR'):continue
            if selection not in ('Todos','Pendentes e não conformes') and c.status!=selection:continue
            self.unified_tree.insert('','end',iid=str(i),values=(c.status,c.combination,c.group,
                                        c.check,c.value,c.reference,1),tags=(c.status,))

    def _unified_select_check(self,_event=None):
        sel=self.unified_tree.selection()
        if sel and self._overview is not None:
            c=self._overview.checks[int(sel[0])]
            self.unified_note.set('Verificação: '+c.check+' | Exemplo de combinação: '+c.combination+
                ' | Referência: '+c.reference+' | '+(c.note or 'Sem notas adicionais.'))

    def _unified_show_full_check(self):
        """Full audit note in a resizable, scrollable and copyable window."""
        if self._overview is None or not self.unified_tree.selection():
            messagebox.showinfo(APP_NAME,'Seleccione primeiro uma verificação na tabela.')
            return
        i=int(self.unified_tree.selection()[0]);c=self._overview.checks[i]
        content=('VERIFICAÇÃO: '+str(c.check)+'\nESTADO: '+str(c.status)+
                 '\nCOMBINAÇÃO: '+str(c.combination)+'\nGRUPO: '+str(c.group)+
                 '\nVALOR: '+str(c.value)+'\nREFERÊNCIA: '+str(c.reference)+
                 '\n\nNOTA TÉCNICA\n'+str(c.note or 'Sem notas adicionais.'))
        win=tk.Toplevel(self.root);win.title('Verificação completa · FootingsEC7')
        win.geometry('850x490');win.minsize(480,290)
        box=ttk.Frame(win,padding=8);box.pack(fill='both',expand=True)
        text=tk.Text(box,wrap='word',font=('Courier New',10))
        scroll=ttk.Scrollbar(box,orient='vertical',command=text.yview)
        text.configure(yscrollcommand=scroll.set)
        text.pack(side='left',fill='both',expand=True);scroll.pack(side='right',fill='y')
        text.insert('1.0',content);text.configure(state='disabled')
        bar=ttk.Frame(win,padding=7);bar.pack(fill='x')
        ttk.Button(bar,text='Copiar texto',command=lambda:self.root.clipboard_clear() or
                   self.root.clipboard_append(content)).pack(side='left')
        ttk.Button(bar,text='Fechar',command=win.destroy).pack(side='right')

    def _unified_open_details(self):
        key={'strap':self.strap_result_frame,'extended':self.ext_results_frame,
             'isolated':self.isolated_result_frame,'network':self.network_result_frame}.get(self._overview_kind)
        if key is not None and str(key) in self.results_mode_tabs.tabs():self.results_mode_tabs.select(key)

    def _build_opensees_tab(self):
        self.viewer_3d=OpenSeesViewer(self.tabs['opensees'])
        self.viewer_3d.on_opsvis_request=self._replay_opsvis_case
        self.viewer_3d.pack(fill='both',expand=True)

    def _replay_opsvis_case(self, selected_case, destination):
        """Reexecuta SOMENTE a combinação selecionada e captura domínio ativo.

        Nunca chama OpsVis sobre o último domínio OpenSees, que foi apagado
        após a análise e pode pertencer a outra fundação ou combinação.
        Usa o instantâneo das entradas da análise exibida, não alterações
        entretanto introduzidas na interface.
        """
        snapshot=getattr(self,'_strap_inputs_snapshot',None)
        if not snapshot:
            raise ValueError('Calcule novamente a fundação antes do OpsVis.')
        from .opsvis_bridge import OpsvisCapture
        source=json.loads(snapshot)
        base=ProjectData.from_dict(source['base'])
        model=StrapModel.from_dict(source['strap'])
        if selected_case.kind=='ELU':
            ids=set(parse_case_spec(model.fem_elu_cases))
            if str(selected_case.case) not in ids:
                raise ValueError('A combinação ELU não foi selecionada para MEF no cálculo original.')
        capture=OpsvisCapture(Path(destination),str(selected_case.case),selected_case.combination)
        result=calculate_strap(model,base,
                               only_case=(str(selected_case.case),selected_case.combination),
                               postprocess_callback=capture)
        if len(result.cases)!=1 or result.cases[0].opensees_3d is None or not result.cases[0].opensees_3d.executed:
            state=result.cases[0].opensees_3d if result.cases else None
            raise RuntimeError('A reanálise selecionada não convergiu: '+
                               (state.detail if state else 'sem caso MEF válido.'))
        return capture

    def _build_extended_results_view(self, f: Any) -> None:
        header=ttk.Frame(f)
        header.pack(fill="x",pady=(3,8))
        self.ext_result_headline=tk.StringVar(value="Sem análise calculada — selecione uma tipologia e execute Calcular.")
        ttk.Label(header,textvariable=self.ext_result_headline,font=("Segoe UI",12,"bold")).pack(anchor="w")
        self.ext_result_context=tk.StringVar(value="A síntese por combinação e as verificações surgem após o cálculo.")
        ttk.Label(header,textvariable=self.ext_result_context,style="Sub.TLabel").pack(anchor="w",pady=(2,0))
        cards=ttk.Frame(f)
        cards.pack(fill="x",pady=(0,8))
        self.ext_kpi={}
        self.ext_kpi_panels=[]
        for idx,(key,label) in enumerate((("status","ESTADO GLOBAL"),("cases","COMBINAÇÕES"),
                                            ("qmax","PRESSÃO MÁXIMA"),("pending","PENDÊNCIAS"))):
            panel=ttk.LabelFrame(cards,text=label,padding=(10,7))
            self.ext_kpi_panels.append(panel)
            panel.grid(row=0,column=idx,sticky="nsew",padx=(0,7) if idx<3 else 0,pady=(0,3))
            cards.columnconfigure(idx,weight=1)
            v=tk.StringVar(value="—");self.ext_kpi[key]=v
            ttk.Label(panel,textvariable=v,font=("Segoe UI",13,"bold"),foreground="#1d4762").pack(anchor="w")
        self.ext_kpi_cards=cards
        self._extended_card_columns=4
        controls=ttk.Frame(f)
        controls.pack(fill="x",pady=(0,6))
        ttk.Label(controls,text="Combinação:").pack(side="left",padx=(0,4))
        self.ext_filter_case=tk.StringVar(value="Todas")
        self.ext_case_filter_combo=ttk.Combobox(controls,textvariable=self.ext_filter_case,state="readonly",width=16,values=["Todas"])
        self.ext_case_filter_combo.pack(side="left",padx=(0,9))
        ttk.Label(controls,text="Estado:").pack(side="left")
        self.ext_filter_status=tk.StringVar(value="Todos")
        ttk.Combobox(controls,textvariable=self.ext_filter_status,state="readonly",width=16,
                     values=["Todos","NÃO OK","VERIFICAR","OK","INFORMATIVO"]).pack(side="left",padx=(4,12))
        ttk.Button(controls,text="Limpar filtros",command=self._clear_extended_filters).pack(side="left")
        for var in (self.ext_filter_case,self.ext_filter_status):
            var.trace_add("write",lambda *_:self._render_extended_checks())
        ttk.Label(f,text="01 · RESUMO POR COMBINAÇÃO  |  Selecione uma linha para filtrar as verificações",
                  font=("Segoe UI",10,"bold")).pack(anchor="w",pady=(4,3))
        casebox=ttk.Frame(f)
        casebox.pack(fill="both",expand=True)
        casecols=("case","kind","pressure","fails","pending")
        self.ext_case_tree=ttk.Treeview(casebox,columns=casecols,show="headings",height=5,selectmode="browse")
        titles=("Combinação","Tipo","q máx. (kPa)","NÃO OK","VERIFICAR")
        for key,title,width in zip(casecols,titles,(140,110,150,100,110)):
            self.ext_case_tree.heading(key,text=title);self.ext_case_tree.column(key,width=width,anchor="center",stretch=True)
        ysb=ttk.Scrollbar(casebox,orient="vertical",command=self.ext_case_tree.yview)
        self.ext_case_tree.configure(yscrollcommand=ysb.set)
        self.ext_case_tree.pack(side="left",fill="both",expand=True);ysb.pack(side="right",fill="y")
        self.ext_case_tree.bind("<<TreeviewSelect>>",self._select_extended_case)
        ttk.Label(f,text="02 · VERIFICAÇÕES  |  As verificações pendentes não representam conformidade",
                  font=("Segoe UI",10,"bold")).pack(anchor="w",pady=(10,3))
        checkbox=ttk.Frame(f)
        checkbox.pack(fill="both",expand=True)
        checkcols=("status","group","case","name","value","limit","util","ref")
        self.ext_check_tree=ttk.Treeview(checkbox,columns=checkcols,show="headings",height=8,selectmode="browse")
        widths=(100,120,145,320,115,115,85,165)
        titles=("Estado","Grupo","Combinação","Verificação","Atuante","Limite","Util.","Referência")
        for key,title,width in zip(checkcols,titles,widths):
            self.ext_check_tree.heading(key,text=title);self.ext_check_tree.column(key,width=width,anchor="w",stretch=True)
        for state,color in (("NÃO OK","#fee8e8"),("VERIFICAR","#fff3d6"),("OK","#e9f7ee"),("INFORMATIVO","#edf3fa")):
            self.ext_check_tree.tag_configure(state,background=color)
        vscroll=ttk.Scrollbar(checkbox,orient="vertical",command=self.ext_check_tree.yview)
        hscroll=ttk.Scrollbar(checkbox,orient="horizontal",command=self.ext_check_tree.xview)
        self.ext_check_tree.configure(yscrollcommand=vscroll.set,xscrollcommand=hscroll.set)
        self.ext_check_tree.grid(row=0,column=0,sticky="nsew");vscroll.grid(row=0,column=1,sticky="ns")
        hscroll.grid(row=1,column=0,sticky="ew")
        checkbox.rowconfigure(0,weight=1);checkbox.columnconfigure(0,weight=1)
        ttk.Label(f,text="03 · ADVERTÊNCIAS / LIMITAÇÕES",font=("Segoe UI",10,"bold")).pack(anchor="w",pady=(10,3))
        warningbox=ttk.Frame(f)
        warningbox.pack(fill="x")
        self.ext_warning_text=tk.Text(warningbox,height=4,wrap="word",font=("Segoe UI",9),relief="flat",background="#fffaf0",state="disabled")
        wy=ttk.Scrollbar(warningbox,orient="vertical",command=self.ext_warning_text.yview)
        self.ext_warning_text.configure(yscrollcommand=wy.set)
        self.ext_warning_text.pack(side="left",fill="x",expand=True);wy.pack(side="right",fill="y")
        cmds=ttk.Frame(f)
        cmds.pack(fill="x",pady=(9,3))
        ttk.Label(cmds,text="EXPORTAR MEMÓRIA:",style="Sub.TLabel").pack(side="left",padx=(0,9))
        for kind in ('xlsx','pdf','html'):
            ttk.Button(cmds,text=kind.upper(),command=lambda k=kind:self.export_extended_gui(k)).pack(side="left",padx=3)
        ttk.Button(cmds,text="Voltar à geometria",command=lambda:self._navigate("geometry")).pack(side="right")

    def _show_extended_results_screen(self) -> None:
        self._navigate("results")
        self.results_mode_tabs.select(self.ext_results_frame)

    def _clear_extended_filters(self) -> None:
        self.ext_filter_case.set("Todas")
        self.ext_filter_status.set("Todos")
        for item in self.ext_case_tree.selection():self.ext_case_tree.selection_remove(item)

    def _select_extended_case(self,event:Any=None) -> None:
        chosen=self.ext_case_tree.selection()
        if chosen:self.ext_filter_case.set(str(self.ext_case_tree.item(chosen[0],"values")[0]))

    def _render_extended_checks(self) -> None:
        if not hasattr(self,"ext_check_tree"):return
        for item in self.ext_check_tree.get_children():self.ext_check_tree.delete(item)
        r=self.extended_result
        if r is None:return
        rank={"NÃO OK":0,"VERIFICAR":1,"OK":2,"INFORMATIVO":3}
        for c in sorted(r.checks,key=lambda c:(rank.get(c.status,4),-(c.utilization or 0),c.case,c.group)):
            if self.ext_filter_case.get()!="Todas" and c.case.split()[0]!=self.ext_filter_case.get():continue
            if self.ext_filter_status.get()!="Todos" and c.status!=self.ext_filter_status.get():continue
            def numeric(v):return "—" if v is None else f"{v:.3f}"
            self.ext_check_tree.insert("","end",values=(c.status,c.group,c.case,c.name,
                numeric(c.value)+(f" {c.unit}" if c.unit else ""),numeric(c.limit),numeric(c.utilization),c.reference),tags=(c.status,))

    def _display_extended_result(self,r: ExtendedResult) -> None:
        info=extended.case_summary(r)
        pressure=max((i["qmax"] for i in info),default=None)
        n_failed=sum(c.status=="NÃO OK" for c in r.checks)
        n_pending=sum(c.status=="VERIFICAR" for c in r.checks)
        self._set_unified_results(r,"extended")
        self.ext_result_headline.set(f"{r.project.name} · {_typology_name(r.project.kind)}")
        self.ext_result_context.set(f"B={r.project.B:.2f} m · L={r.project.L:.2f} m · h={r.project.h:.2f} m | "
                                    f"{n_failed} não conformidades · {n_pending} verificações pendentes")
        self.ext_kpi["status"].set(r.status)
        self.ext_kpi["cases"].set(str(len(info)))
        self.ext_kpi["qmax"].set("—" if pressure is None else f"{pressure:.2f} kPa")
        self.ext_kpi["pending"].set(str(n_pending))
        for item in self.ext_case_tree.get_children():self.ext_case_tree.delete(item)
        for i in info:
            self.ext_case_tree.insert("","end",values=(i["case"],i["kind"],f'{i["qmax"]:.2f}',
                                                i["nonconformities"],i["pending"]))
        self.ext_case_filter_combo.configure(values=["Todas"]+[i["case"] for i in info])
        self._clear_extended_filters();self._render_extended_checks()
        self.ext_warning_text.configure(state="normal")
        self.ext_warning_text.delete("1.0","end")
        self.ext_warning_text.insert("1.0","\n\n".join("• "+w for w in r.warnings) or "Sem advertências adicionais.")
        self.ext_warning_text.configure(state="disabled")

    def _build_help_tab(self) -> None:
        frame=self.tabs["help"]
        ttk.Label(frame,text="Manual de utilização",style="Title.TLabel").pack(anchor="w",pady=(0,7))
        ttk.Label(frame,text=f"Guia operacional · FootingsEC7 v{VERSION} · NP EN 1997-1 e NP EN 1992-1-1",style="Sub.TLabel").pack(anchor="w",pady=(0,12))
        manual = tk.Text(frame,wrap="word",font=("Segoe UI",10),bg="white",fg="#17344c",
                         padx=22,pady=17,relief="flat",spacing1=2,spacing3=9)
        scrollbar=ttk.Scrollbar(frame,command=manual.yview)
        manual.configure(yscrollcommand=scrollbar.set)
        manual.pack(side="left",fill="both",expand=True)
        scrollbar.pack(side="right",fill="y")
        manual_text = """GUIA RÁPIDO — FLUXO DE TRABALHO

A aplicação segue agora a ordem: Projeto → Ações → Solo → Geometria →
Assentamentos → Planta → Resultados → OpenSeesPy.

PAINEL DE RESULTADOS
- "Síntese geral" apresenta todas as tipologias com o mesmo formato.
- Não confundir o cálculo estrutural ELU com análise de deformações ELS.
- Ver detalhes por tipologia ou o visualizador OpenSeesPy 3D.
- As pressões, assentamentos e esforços MEF só surgem após execução
  real, com a malha e as coordenadas compatíveis.
- Campos sem resultados mostram apenas a geometria e NÃO podem ser
  utilizados para inferir segurança EC2/EC7.
- O modelo 3D mostra esforços locais nos extremos i/j; o gráfico não
  interpola diagramas internos, não representa armaduras calculadas.
- Em OpenSeesPy 3D, "Exportar cargas STM 3D" guarda em JSON as ações
  equivalentes de cada ligação (ELU), NÃO cria um modelo resistente.
- Para resolver um STM 3D explícito com topologia e apoios definidos pelo
  engenheiro use tools/check_stm_v141.py; nenhum resultado equivale a OK EC2.
- Se ks estiver associado a assentamentos desproporcionais, rever
  obrigatoriamente a unidade kN/m³ e a origem geotécnica.



01  PROJETO
    Designação, autor e notas começam vazios num novo projeto.
    Introduza o nome do projeto e o autor. Use Guardar para criar o primeiro JSON.
    O mesmo JSON pode conter reações de vários nós e geometrias individuais.

02  IMPORTAÇÃO E COMBINAÇÕES
    Na área Ações e combinações, importe CSV/XLSX com Node/Case, FX, FY, FZ, MX, MY e MZ.
    Escolha o nó ou especifique TODOS / 1-5,8 para calcular vários nós.
    Também pode importar coordenadas pelo botão "Importar coordenadas dos nós (m)".
    Formato aceite: Node;X (m);Y (m);Z (m);Support; separador ponto e vírgula,
    decimais com vírgula ou ponto e UTF-16 com BOM; a linha final *;;;; é ignorada.
    A coluna Support é guardada, mas não determina por si só o tipo de fundação.
    Para sapata dupla: selecione a tipologia e clique em "Posicionar pelo CSV de nós…".
    Indique os dois identificadores; confirme as dimensões de cada secção.
    As posições locais são obtidas subtraindo o ponto médio das coordenadas globais XY,
    sem rodar os eixos. A sapata tem de conter integralmente ambos os pilares.
    As coordenadas são guardadas no JSON e não alteram dimensões automaticamente.
    Confirme que reações e coordenadas pertencem ao mesmo modelo de cálculo.
    Defina as combinações ELS característica, frequente e quase permanente sem sobreposições.
    As combinações C1/C2 devem ser classificadas de acordo com as ações de origem;
    ELU genéricas não permitem reconstruir formalmente A1/A2 da DA1.

03  TIPOLOGIA, GEOMETRIA E MATERIAIS
    Na aba Tipologias / Materiais selecione isolada, dupla, corrida ou núcleo.
    Cada tipologia mostra só os seus parâmetros geométricos específicos.
    Os materiais EC2/LNEC são comuns às quatro tipologias. Escolha a classe
    de betão (C12/15 a C90/105) e a designação do aço (A400 NR, A500 NR ou
    A500 NR SD); fck/fyk são preenchidos automaticamente.
    Em projeto antigo com resistência fora do catálogo, surge Personalizado,
    sem substituir a resistência guardada. A designação do aço não prova
    certificação; confirme Documento de Classificação LNEC e produto.
    B e L são dimensões da base em X e Y. As coordenadas ex/eY referem-se ao centro
    geométrico da sapata. Para um pilar 0,30 x 0,30 no bordo esquerdo de uma base
    1,00 x 1,00: ex=-0,35 m; eY=0. Escolha referência de bordo no auto-dimensionamento.
    A planta dinâmica indica a implantação; não substitui verificações de resistência.

04  SOLO
    Escolha parâmetros geotécnicos EC7, ou Apenas σadm quando esse for o único dado.
    Em modo σadm, a comparação em ELS é condicionada ao limite documentado.
    Um fator de conversão ELU não equivale a capacidade resistente GEO regulamentar.

05  OUTRAS TIPOLOGIAS / RESULTADOS
    No topo de Tipologias / Materiais escolha dupla, corrida ou núcleo.
    Os resultados estão exclusivamente em RESULTADOS > Duplas / Corridas / Núcleos.
    Consulte a síntese por combinação, depois utilize o filtro de estado e consulte
    advertências. Só as verificações implementadas podem ser consideradas concluídas.
    Para pilares de sapatas duplas utilize (um por linha):
       15087; -1; 0; 0.30; 0.30       pilar retangular legado
       15088; 1; 0; CIRC; 0.30      pilar circular Ø0,30 m
       15089; 2; 0; RECT; 0.30; 0.40 pilar retangular explícito
    x e y são coordenadas do centro do pilar relativas ao centro da sapata.
    Use o comando único Calcular para a tipologia selecionada e os botões de exportação.
    A planta atualiza enquanto altera dimensões ou coordenadas.
    - DUPLA: precisamente dois pilares. Cada linha: nó; x; y; bx; ly.
      Os nós devem existir nas reações e as combinações ser compatíveis.
    - CORRIDA: parede paralela ao eixo Y; introduza posição X, espessura e reações
      por metro de comprimento, não reações globais em kN confundidas com kN/m.
      Linha: combinação; tipo; N; Hx; Hy; Mx; My; Mz.
    - NÚCLEO: defina segmentos de parede x1; y1; x2; y2; espessura,
      bem como o nó de resultante global ou a lista de nós posicionados.
    Modelos adicionais fornecem equilíbrio/pressões e GEO global condicionado;
    o dimensionamento EC2 local e a interação solo-estrutura permanecem pendentes.

06  DIMENSIONAMENTO E RESULTADOS
    Selecione o âmbito Fundação atual ou Lote de nós isolados e use Calcular. Consulte as utilizações, casos
    condicionantes e avisos antes de aceitar uma solução. VERIFICAR não equivale a OK.
    Auto-dimensionamento aplica-se às sapatas isoladas no âmbito validado.

07  ASSENTAMENTOS
    As linhas de descrição/espessura/módulo estão vazias num novo projeto.
    Não se assume um módulo geotécnico sem o utilizador o fornecer.
    Quando faltam dados de deformabilidade, o resultado de assentamento
    é pendente, não é dado como verificado.

08  GUARDAR SEM PERDER AS VERSÕES ANTERIORES
    Ctrl+S / Guardar: atualiza o ficheiro aberto e arquiva o estado anterior quando
    existem alterações. Guardar revisão: atribui uma descrição, por exemplo
    Nó 15 — sapata 1,50 × 1,80. Histórico: visualize e restaure uma revisão antiga.
    Depois de restaurar, clique Guardar para fixar o estado recuperado.
    Guardar como: cria uma cópia independente num novo caminho.
    Todas as reações, geometrias por nó e definições das três tipologias são guardadas.
    Uma revisão inclui os DADOS do projeto, não substitui a memória de cálculo emitida.

09  EXPORTAÇÃO E RASTREABILIDADE
    XLSX: memória de cálculo. PDF e HTML: relatórios síntese.
    ZIP de lote: XLSX técnico por nó + JSON.gz integral, com PDF/HTML opcionais.
    Após qualquer alteração de dados, recalcular antes de exportar resultados.
    Guarde o projeto e os relatórios em local sujeito a cópias de segurança.

10  ECRÃS PEQUENOS E INSTALAÇÃO
    A roda do rato desloca a área de trabalho selecionada, mesmo por cima
    de campos e etiquetas. Nas tabelas e editores de texto mantém-se o
    deslocamento próprio. Use a barra horizontal se o ecrã for estreito.
    O menu Navegação permite abrir qualquer área, mesmo em ecrãs pequenos. Ctrl+S guarda, Ctrl+O abre.
    Extraia o pacote completo. Execute Instalar_dependencias_FootingsEC7.bat,
    seguido de Executar_FootingsEC7.bat. Mantenha FootingsEC7.py,
    FootingsEC7.ico e FootingsEC7_icon.png na mesma pasta.

DOMÍNIO DE APLICAÇÃO E LIMITAÇÕES

    As avaliações geotécnicas dependem dos parâmetros disponíveis e das hipóteses
    adotadas. A pressão σadm não substitui uma investigação geotécnica completa.
    Condições sísmicas, estratificação intensa, encostas, liquefação, EQU/UPL/HYD
    rigorosos, amarrações alternativas e análise estrutural tridimensional de
    sapatas duplas/corridas/núcleos necessitam de estudo independente.
    Qualquer resultado deve ser revisto pelo engenheiro responsável pelo projeto.
"""
        manual.insert("1.0",manual_text)
        manual.configure(state="disabled")

    def _float(self,key:str) -> float:
        raw=str(self.vars[key].get()).strip().replace(",",".")
        if raw=="": return 0.0
        try: return float(raw)
        except ValueError as exc: raise CalculationError(f"Valor inválido em {key}: {raw}") from exc

    def _geometry_materials_from_gui(self):
        g=Geometry(
            B=self._float("geo.B"), L=self._float("geo.L"), h=self._float("geo.h"),
            bx=self._float("geo.bx"), ly=self._float("geo.ly"),
            column_shape=GUI_COLUMN_SHAPES.get(str(self.vars["geo.column_shape"].get()), str(self.vars["geo.column_shape"].get())),
            column_offset_x=self._float("geo.column_offset_x"), column_offset_y=self._float("geo.column_offset_y"),
            position_reference_x=GUI_POSITION_X.get(str(self.vars["geo.position_reference_x"].get()),str(self.vars["geo.position_reference_x"].get())),
            position_reference_y=GUI_POSITION_Y.get(str(self.vars["geo.position_reference_y"].get()),str(self.vars["geo.position_reference_y"].get())),
            D=self._float("geo.D"), action_height_above_base=self._float("geo.h") if getattr(self,"_action_reference_policy","registered")=="footing_top" else self._float("geo.action_height_above_base"),
            base_inclination_deg=self._float("geo.base_inclination_deg"), c_nom=self._float("geo.c_nom"),
            nominal_bar_diameter_mm=self._float("geo.nominal_bar_diameter_mm"),
            gamma_concrete=self._float("geo.gamma_concrete"), gamma_backfill=self._float("geo.gamma_backfill"),
        )
        m=Materials(
            fck=self._float("mat.fck"), fyk=self._float("mat.fyk"), gamma_c=self._float("mat.gamma_c"),
            gamma_s=self._float("mat.gamma_s"), alpha_cc=self._float("mat.alpha_cc"),
            c_min_dur_mm=self._float("mat.c_min_dur_mm"), delta_c_dev_mm=self._float("mat.delta_c_dev_mm"),
            max_aggregate_mm=self._float("mat.max_aggregate_mm"),
            crack_width_limit_mm=self._float("mat.crack_width_limit_mm"),
            steel_stress_limit_ratio=self._float("mat.steel_stress_limit_ratio"),
            concrete_stress_limit_ratio=self._float("mat.concrete_stress_limit_ratio"),
        )
        return g,m

    def project_from_gui(self) -> ProjectData:
        g,m=self._geometry_materials_from_gui()
        s=Soil(
            geotechnical_input_mode=GUI_SOIL_INPUT_MODES.get(str(self.vars["soil.geotechnical_input_mode"].get()),str(self.vars["soil.geotechnical_input_mode"].get())),
            limit_state=GUI_LIMIT_STATES.get(str(self.vars["soil.limit_state"].get()),str(self.vars["soil.limit_state"].get())),
            q_rd_kpa=self._float("soil.q_rd_kpa"),
            q_rd_source=str(self.vars["soil.q_rd_source"].get()).strip(),
            q_rd_scope=GUI_QRD_SCOPES.get(str(self.vars["soil.q_rd_scope"].get()),str(self.vars["soil.q_rd_scope"].get())),
            sigma_adm_kpa=self._float("soil.sigma_adm_kpa"),
            sigma0_reference_kpa=self._float("soil.sigma0_reference_kpa"),
            sigma_adm_type=GUI_SIGMA_TYPES.get(str(self.vars["soil.sigma_adm_type"].get()),str(self.vars["soil.sigma_adm_type"].get())),
            sigma_adm_source=str(self.vars["soil.sigma_adm_source"].get()).strip(),
            allow_elu_reference=False,
            estimated_elu_enabled=bool(self.vars["soil.estimated_elu_enabled"].get()),
            estimated_elu_factor=self._float("soil.estimated_elu_factor"),
            analysis_mode=GUI_ANALYSIS_MODES.get(str(self.vars["soil.analysis_mode"].get()), str(self.vars["soil.analysis_mode"].get())), phi_k_deg=self._float("soil.phi_k_deg"),
            c_k=self._float("soil.c_k"), cu_k=self._float("soil.cu_k"), gamma_unsat=self._float("soil.gamma_unsat"),
            gamma_sat=self._float("soil.gamma_sat"), gamma_water=self._float("soil.gamma_water"),
            water_table_depth=self._float("soil.water_table_depth"), interface_delta_ratio=self._float("soil.interface_delta_ratio"),
            base_air_water_access=bool(self.vars["soil.base_air_water_access"].get()),
            include_passive_resistance=bool(self.vars["soil.include_passive_resistance"].get()),
            passive_resistance_kN=self._float("soil.passive_resistance_kN"),
            passive_mobilisation_factor=self._float("soil.passive_mobilisation_factor"),
            q_sls_limit=self._float("soil.q_sls_limit"), min_contact_ratio_sls_pct=self._float("soil.min_contact_ratio_sls_pct"),
            settlement_limit_mm=self._float("soil.settlement_limit_mm"), differential_settlement_limit_mm=self._float("soil.differential_settlement_limit_mm"),
            angular_distortion_limit_ratio=self._float("soil.angular_distortion_limit_ratio"),
        )
        def act(key:str,name:str)->ActionSet:
            return ActionSet(name,self._float(f"act.{key}.N"),self._float(f"act.{key}.Hx"),self._float(f"act.{key}.Hy"),self._float(f"act.{key}.Mx"),self._float(f"act.{key}.My"),self._float(f"act.{key}.Mz"))
        layers=[]
        for desc,thick,mod in self.layer_rows:
            t=thick.get().strip().replace(",","."); mm=mod.get().strip().replace(",",".")
            if not t and not mm: continue
            try: tv=float(t); mv=float(mm)
            except ValueError as exc: raise CalculationError("Dados inválidos nas camadas de assentamento.") from exc
            if tv>0 and mv>0: layers.append(SoilLayer(tv,mv,desc.get().strip()))
        reaction_table = ReactionTableConfig(
            rows=[ReactionRow(**asdict(row)) for row in self.reaction_rows],
            selected_node=str(self.vars["reaction.selected_node"].get()),
            sls_cases=str(self.vars["reaction.sls_cases"].get()),
            sls_frequent_cases=str(self.vars["reaction.sls_frequent_cases"].get()),
            sls_quasi_permanent_cases=str(self.vars["reaction.sls_quasi_permanent_cases"].get()),
            c1_cases=str(self.vars["reaction.c1_cases"].get()),
            c2_cases=str(self.vars["reaction.c2_cases"].get()),
            ec7_mode=GUI_EC7_MODES.get(str(self.vars["reaction.ec7_mode"].get()), str(self.vars["reaction.ec7_mode"].get())),
            fz_compression_sign=GUI_FZ_SIGNS.get(str(self.vars["reaction.fz_compression_sign"].get()), str(self.vars["reaction.fz_compression_sign"].get())),
            invert_transverse_and_moments=bool(self.vars["reaction.invert_transverse_and_moments"].get()),
            source_name=self.reaction_source_name,
            da1_generation_reference=str(self.vars["reaction.da1_generation_reference"].get()).strip(),
        )
        imef={}
        if bool(self.vars['imef.enabled'].get()):
            nx,ny=self._float('imef.mesh_nx'),self._float('imef.mesh_ny')
            if not all(__import__('math').isfinite(v) and v.is_integer() for v in (nx,ny)):raise CalculationError('Malha MEF independente: valores inteiros obrigatórios.')
            imef=dict(enabled=True,ks_kN_m3=self._float('imef.ks_kN_m3'),kt_kN_m3=self._float('imef.kt_kN_m3'),mu=self._float('imef.mu'),reference=str(self.vars['imef.reference'].get()).strip(),mesh_nx=int(nx),mesh_ny=int(ny))
        from .action_reference import apply_top_reference
        return apply_top_reference(ProjectData(
            action_reference_policy=getattr(self,"_action_reference_policy","footing_top"),
            network_punching_beta_mode=getattr(self,"_network_punching_beta_mode","general"),
            network_geometry_lock=__import__("copy").deepcopy(getattr(self,"_network_geometry_lock",{})),
            independent_mef_settings=imef,
            batch_node_spec=str(self.batch_spec_var.get()),
            node_geometries={key:dict(value) for key,value in self.node_geometry_overrides.items()},
            extended_foundation=self._extended_config_from_gui().to_dict(),
            linear_actions=catalog_to_dict(self.linear_actions_catalog) if self.linear_actions_catalog else {},
            linear_elu_cases=self.linear_elu_cases_var.get(),
            linear_foundation_paths=[dict(p) for p in self.linear_selected_paths],
            node_coordinates={k:dict(v) for k,v in self.node_coordinates.items()},
            node_coordinates_source=self.node_coordinates_source,
            selected_foundation_type=FOUNDATION_TYPES.get(self.foundation_type_var.get(),"isolated"),
            concrete_class_label=self.concrete_class_var.get(),
            steel_class_label=self.steel_class_var.get(),
            project_name=str(self.vars["project_name"].get()),
            foundation_name=str(self.vars['foundation_name'].get()).strip(),
            node_foundation_names={**self.node_foundation_names,
                **({str(self.vars['reaction.selected_node'].get()):str(self.vars['foundation_name'].get()).strip()}
                   if str(self.vars['reaction.selected_node'].get()).strip() and str(self.vars['foundation_name'].get()).strip() else {})},
            foundation_registry=validate_foundation_registry(self.foundation_registry), author=str(self.vars["author"].get()),
            notes=self.notes_text.get("1.0","end").strip(), geometry=g, materials=m, soil=s,
            actions_c1=act("C1","DA1 - Combinação 1"), actions_c2=act("C2","DA1 - Combinação 2"),
            actions_sls=act("SLS","ELS"), reaction_table=reaction_table, layers=layers,
        ))

    def load_project_to_gui(self,p:ProjectData)->None:
        if getattr(self,'_response_cache',None) is not None:
            self._response_cache.cleanup();self._response_cache=None
        self._action_reference_policy=p.action_reference_policy
        self._network_punching_beta_mode=p.network_punching_beta_mode
        self._network_geometry_lock=__import__("copy").deepcopy(p.network_geometry_lock)
        self._confirmed_materials=asdict(p.materials)
        self._whole_results={};self._whole_row_jobs={}
        if hasattr(self,"project_results_tree"):
            self._refresh_project_result_rows()
            self._reset_project_filters()
            self.project_results_status.set("Sem cálculo integral nesta sessão.")
        self.foundation_registry=archive_equivalent_models(validate_foundation_registry(p.foundation_registry))
        self.network_result=None;self._network_display_result=None;self._network_calculation_snapshot=None
        self.network_mesh_audit=None;self.network_ec2_report=None
        if hasattr(self,'network_status'):
            self.network_status.set('Sem análise seleccionada.');self.network_case_tree.delete(*self.network_case_tree.get_children());self._network_set_report_text('Selecione uma sapata ou viga e calcule o conjunto.')
        self.node_foundation_names=dict(p.node_foundation_names)
        self._plan_selected_nodes=[]
        self.node_coordinates={str(k):dict(v) for k,v in p.node_coordinates.items()}
        self.node_coordinates_source=p.node_coordinates_source
        self.linear_actions_catalog=catalog_from_dict(p.linear_actions) if p.linear_actions else None
        self.linear_selected_paths=[dict(v) for v in p.linear_foundation_paths]
        if hasattr(self,'linear_elu_cases_var'):self.linear_elu_cases_var.set(p.linear_elu_cases)
        self._refresh_linear_actions_status()
        if hasattr(self,'node_coordinates_status'):
            self.node_coordinates_status.set(
                f"Coordenadas: {p.node_coordinates_source or 'projeto'} · {len(p.node_coordinates)} nós"
                if p.node_coordinates else 'Sem coordenadas importadas')
        if hasattr(self,"ext_kind_var"):
            self._load_extended_config(extended.ExtendedProject.from_dict(p.extended_foundation) if p.extended_foundation else extended.ExtendedProject(name="",global_node=""))
        self.extended_result=None
        self.strap_result=None
        if hasattr(self,'viewer_3d'):self.viewer_3d.clear()
        if hasattr(self,'_overview'):
            self._overview=None
            for item in self.unified_tree.get_children():self.unified_tree.delete(item)
            for var in self.unified_values.values():var.set('—')
            self.unified_method.set('Sem resultados. Selecione uma fundação e clique Calcular.')
        self._extended_inputs_snapshot=None
        mapping={"project_name":p.project_name,"foundation_name":p.foundation_name,"author":p.author,"batch.nodes":p.batch_node_spec}
        self.node_geometry_overrides={str(k):dict(v) for k,v in p.node_geometries.items()}
        self.batch_result=None
        self.batch_export_btn.configure(state="disabled")
        for prefix,obj in (("geo",p.geometry),("mat",p.materials),("soil",p.soil)):
            for k,v in asdict(obj).items(): mapping[f"{prefix}.{k}"]=v
        for k,default in dict(enabled=False,ks_kN_m3=0.,kt_kN_m3=0.,mu=0.,reference='',mesh_nx=12,mesh_ny=12).items():
            mapping['imef.'+k]=p.independent_mef_settings.get(k,default)
        mapping["geo.column_shape"] = _gui_label(GUI_COLUMN_SHAPES, p.geometry.column_shape, "Retangular")
        mapping["geo.position_reference_x"] = _gui_label(GUI_POSITION_X,p.geometry.position_reference_x,list(GUI_POSITION_X)[0])
        mapping["geo.position_reference_y"] = _gui_label(GUI_POSITION_Y,p.geometry.position_reference_y,list(GUI_POSITION_Y)[0])
        mapping["geo.nominal_bar_diameter_mm"] = min(
            LONGITUDINAL_BAR_DIAMETERS_MM,
            key=lambda value: abs(float(value)-float(p.geometry.nominal_bar_diameter_mm)),
        )
        mapping["soil.analysis_mode"] = _gui_label(GUI_ANALYSIS_MODES, p.soil.analysis_mode, "Drenada e não drenada")
        mapping["soil.geotechnical_input_mode"] = _gui_label(GUI_SOIL_INPUT_MODES,
            "limit" if p.soil.geotechnical_input_mode=="sigma_adm" else p.soil.geotechnical_input_mode,
            "Analítico — parâmetros do terreno (EC7)")
        mapping["soil.limit_state"] = _gui_label(GUI_LIMIT_STATES,p.soil.limit_state,"Tensão admissível — ELS (σadm)")
        mapping["soil.q_rd_scope"] = _gui_label(GUI_QRD_SCOPES,p.soil.q_rd_scope,"")
        mapping["soil.sigma_adm_type"] = _gui_label(GUI_SIGMA_TYPES, p.soil.sigma_adm_type, "Bruta (gross)")
        for key,obj in (("C1",p.actions_c1),("C2",p.actions_c2),("SLS",p.actions_sls)):
            for k in ("N","Hx","Hy","Mx","My","Mz"): mapping[f"act.{key}.{k}"]=getattr(obj,k)
        mapping.update({
            "reaction.selected_node": p.reaction_table.selected_node,
            "reaction.sls_cases": p.reaction_table.sls_cases,
            "reaction.sls_frequent_cases": p.reaction_table.sls_frequent_cases,
            "reaction.sls_quasi_permanent_cases": p.reaction_table.sls_quasi_permanent_cases,
            "reaction.c1_cases": p.reaction_table.c1_cases,
            "reaction.c2_cases": p.reaction_table.c2_cases,
            "reaction.ec7_mode": _gui_label(GUI_EC7_MODES, p.reaction_table.ec7_mode, "ELU genéricas — avaliação C1/M1 e C2/M2 (aproximação EC7)"),
            "reaction.da1_generation_reference": p.reaction_table.da1_generation_reference,
            "reaction.fz_compression_sign": _gui_label(GUI_FZ_SIGNS, p.reaction_table.fz_compression_sign, "Compressão negativa"),
            "reaction.invert_transverse_and_moments": p.reaction_table.invert_transverse_and_moments,
        })
        for key,val in mapping.items():
            if key in self.vars: self.vars[key].set(val)
        self._sync_material_classes_from_strengths()
        if p.concrete_class_label in EC2_CONCRETE_CLASSES and EC2_CONCRETE_CLASSES[p.concrete_class_label]==p.materials.fck:
            self.concrete_class_var.set(p.concrete_class_label)
        if p.steel_class_label in LNEC_STEEL_CLASSES and LNEC_STEEL_CLASSES[p.steel_class_label]==p.materials.fyk:
            self.steel_class_var.set(p.steel_class_label)
        if hasattr(self,"foundation_type_var"):
            self.foundation_type_var.set(next((title for title,kind in FOUNDATION_TYPES.items() if kind==p.selected_foundation_type),"Sapata isolada"))
            self._show_foundation_form()
        self.notes_text.delete("1.0","end"); self.notes_text.insert("1.0",p.notes)
        self.reaction_rows = [ReactionRow(**asdict(row)) for row in p.reaction_table.rows]
        self.reaction_source_name = p.reaction_table.source_name
        nodes = sorted({row.node for row in self.reaction_rows}, key=lambda value: (not str(value).isdigit(), int(value) if str(value).isdigit() else str(value)))
        if hasattr(self, "node_combo"):
            self.node_combo.configure(values=nodes)
            self.reaction_source_var.set(f"{self.reaction_source_name or 'Tabela guardada'} — {len(self.reaction_rows)} linhas, {len(nodes)} nós" if self.reaction_rows else "Modo manual")
            self.refresh_reaction_tree()
        while len(self.layer_rows)<len(p.layers): self._add_layer_row()
        for i,row in enumerate(self.layer_rows):
            if i<len(p.layers): row[0].set(p.layers[i].description); row[1].set(p.layers[i].thickness); row[2].set(p.layers[i].oedometric_modulus_mpa)
            else: row[0].set(""); row[1].set(""); row[2].set("")
        if hasattr(self,'plan_tree'):self._refresh_foundation_registry()
        if hasattr(self,'plan_canvas'):self._schedule_site_plan()

    def _on_select_batch_node(self,_event=None)->None:
        if self.batch_result is None:return
        selection=self.batch_tree.selection()
        if not selection:return
        node=selection[0]
        if node not in self.batch_result.results:
            self.status_var.set(f"Nó {node}: {self.batch_result.errors.get(node,'Sem resultado')}");return
        self.vars["reaction.selected_node"].set(node)
        self.vars["foundation_name"].set(self.batch_result.results[node].project.foundation_name)
        self.refresh_reaction_tree()
        self.result=self.batch_result.results[node]
        self.show_result(self.result)
        self.status_var.set(f"Nó {node} — {self.result.overall_status}")

    def _show_batch_result(self,batch:BatchCalculationResult)->None:
        self.results_mode_tabs.select(self.overview_frame)
        self.batch_result=batch
        for item in self.batch_tree.get_children():self.batch_tree.delete(item)
        for node in batch.nodes:
            info=_batch_node_summary(batch,node)
            fmt_float=lambda key: fmt(info[key],2) if info.get(key) is not None else "—"
            self.batch_tree.insert("","end",iid=node,values=(node,batch.project.node_foundation_names.get(node,f"Sapata Nó {node}"),info["status"],fmt_float("B"),fmt_float("L"),fmt_float("h"),fmt_float("qelu"),fmt_float("qsls"),info.get("failures","—"),info.get("pending","—"),f"{info.get('x','—')} / {info.get('y','—')}",info.get("error") or info.get("governing","—")),tags=("ERRO" if node in batch.errors else info["status"],))
        self.batch_results_frame.pack(fill="x",before=self.results_paned,pady=(0,8))
        self.batch_export_btn.configure(state="normal")
        node=next((n for n in batch.nodes if n in batch.results),None)
        if node is not None:
            self.batch_tree.selection_set(node);self._on_select_batch_node()
        else:
            self.result=None
        self._navigate("results");self.results_mode_tabs.select(self.overview_frame)
        self.status_var.set(f"Lote: {len(batch.results)}/{len(batch.nodes)} nós calculados; {len(batch.errors)} erros. Estado: {batch.summary_status}")

    def preflight_node_batch_gui(self)->None:
        """Pré-valida todos os nós sem iniciar o dimensionamento."""
        try:
            project=self.project_from_gui()
            spec=project.batch_node_spec or project.reaction_table.selected_node
            nodes=parse_node_selection(spec,available_reaction_nodes(project.reaction_table.rows))
            result=preflight_node_batch(project,nodes)
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        dlg=tk.Toplevel(self.root);dlg.title("FootingsEC7 — Validação prévia de dados")
        dlg.geometry("1040x470")
        ttk.Label(dlg,text=f"Validação prévia — {len(nodes)} nós | sem cálculos estruturais ou geotécnicos",
                  font=("Segoe UI",11,"bold")).pack(anchor="w",padx=12,pady=(12,5))
        console=tk.Text(dlg,wrap="none",font=("Courier New",9))
        console.pack(fill="both",expand=True,padx=12,pady=6)
        errors=0
        for node,rec in result.items():
            if rec["status"].startswith("ERRO"):
                errors+=1
                console.insert("end",f"Nó {node:>7} | ERRO | {rec['error']}\n")
            else:
                console.insert("end",f"Nó {node:>7} | OK | ELU={rec['elu']:<3} ELS={rec['sls']:<3} | {rec['geometry']} | {rec['soil']} | {rec['warning']}\n")
        console.insert("end",f"\nTotal: {len(nodes)-errors} nós com dados válidos; {errors} com erros. ")
        console.insert("end","A validade dos dados não representa conformidade regulamentar da sapata.\n")
        console.configure(state="disabled")
        ttk.Button(dlg,text="Fechar",command=dlg.destroy).pack(pady=8)
        self.status_var.set(f"Validação prévia: {len(nodes)-errors} válidos; {errors} com erros.")

    def run_node_batch(self)->None:
        if self.vars['imef.enabled'].get():
            messagebox.showwarning(APP_NAME,'O lote de nós utiliza o método analítico de referência. Para MEF 3D, registe as fundações e utilize Calcular projeto / Fundações selecionadas.');return
        if (self._batch_worker is not None and self._batch_worker.is_alive()) or (self._auto_worker is not None and self._auto_worker.is_alive()):return
        try:
            project=self.project_from_gui(); nodes=parse_node_selection(project.batch_node_spec,available_reaction_nodes(project.reaction_table.rows))
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc));return
        self._batch_cancel_event=threading.Event()
        self.batch_button.configure(state="disabled");self._set_calculation_buttons_state("disabled");self.auto_button.configure(state="disabled");self.batch_cancel_button.configure(state="normal");self.batch_cancel_button.pack(side="left",padx=2);self.batch_export_btn.configure(state="disabled")
        self.status_var.set(f"A iniciar cálculo conjunto de {len(nodes)} nós...")
        def progress(i:int,n:int,node:str,state:str)->None:self._batch_queue.put(("progress",(i,n,node,state)))
        auto=bool(self.batch_auto_var.get())
        # O trabalhador não pode aceder a variáveis Tk; congela-se a escolha em projeto.
        def worker_safe()->None:
            try:self._batch_queue.put(("done",calculate_node_batch(project,nodes,progress,cancel_event=self._batch_cancel_event,auto_dimension=auto)))
            except Exception as exc:self._batch_queue.put(("error",exc))
        self._batch_worker=threading.Thread(target=worker_safe,name="FootingsEC7-node-batch",daemon=True)
        self._batch_worker.start();self.root.after(100,self._poll_batch_queue)

    def cancel_node_batch(self)->None:
        if self._batch_cancel_event is not None:self._batch_cancel_event.set();self.status_var.set("A interromper o lote após o nó em curso...")

    def _poll_batch_queue(self)->None:
        finished=False
        try:
            while True:
                kind,payload=self._batch_queue.get_nowait()
                if kind=="progress":
                    i,n,node,state=payload;self.status_var.set(f"Cálculo conjunto — nó {node} ({i}/{n}) — {state}")
                elif kind=="done":
                    self.foundation_registry,self.node_foundation_names=reconcile_isolated(
                        self.foundation_registry,payload.results,self.node_foundation_names,source='lote')
                    # Geometrias obtidas no dimensionamento automático passam a ser
                    # a geometria oficial deste nó nos cálculos futuros.
                    self.node_geometry_overrides={k:dict(v) for k,v in payload.project.node_geometries.items()}
                    payload.project.node_foundation_names.update(self.node_foundation_names)
                    live_project=self.project_from_gui()
                    live_project.node_geometries={**live_project.node_geometries,**payload.project.node_geometries}
                    for entry in self.foundation_registry:
                        if entry['kind']=='isolated' and entry['nodes'][0] in payload.results:
                            record_calculation(live_project,entry,payload.results[entry['nodes'][0]].overall_status,'lote')
                    self._refresh_foundation_registry();self._schedule_site_plan()
                    self._show_batch_result(payload)
                    finished=True
                elif kind=="error":messagebox.showerror(APP_NAME,str(payload));self.status_var.set("Cálculo conjunto interrompido");finished=True
        except queue.Empty:pass
        if finished or self._batch_worker is None or not self._batch_worker.is_alive():
            self.batch_button.configure(state="normal");self._set_calculation_buttons_state("normal");self.auto_button.configure(state="normal");self.batch_cancel_button.configure(state="disabled");self.batch_cancel_button.pack_forget()
            self._batch_worker=None;self._batch_cancel_event=None
        else:self.root.after(100,self._poll_batch_queue)

    def export_node_batch_gui(self)->None:
        if self.batch_result is None:messagebox.showinfo(APP_NAME,"Calcule primeiro o lote de nós.");return
        try:
            if not batch_matches_project(self.batch_result,self.project_from_gui()):
                raise CalculationError("Existem alterações posteriores ao cálculo conjunto. Volte a executar o lote antes de exportar os resultados.")
        except Exception as exc:
            messagebox.showerror(APP_NAME,str(exc));return
        if self._export_worker is not None:
            messagebox.showinfo(APP_NAME,"A exportação anterior continua em curso.");return
        dialog=tk.Toplevel(self.root);dialog.title("Exportação do lote");dialog.transient(self.root);dialog.grab_set()
        ttk.Label(dialog,text="O ZIP otimizado contém Excel técnico e dados internos integrais em JSON.gz por nó.",padding=14).pack(anchor="w")
        def export_mode(kind:str):
            dialog.destroy()
            ext=".xlsx" if kind=="summary" else ".zip"
            path=filedialog.asksaveasfilename(defaultextension=ext,filetypes=[("Memória consolidada Excel","*.xlsx")] if kind=="summary" else [("Pacote de memórias por nó","*.zip")],initialfile=f"{self.vars['project_name'].get()}_lote{ext}")
            if not path:return
            batch=self.batch_result
            self.batch_export_btn.configure(state="disabled")
            self.status_var.set("A preparar exportação em segundo plano...")
            def worker()->None:
                try:
                    if kind=="summary":export_batch_xlsx(batch,path)
                    else:
                        export_batch_full_zip(batch,path,include_pdf=(kind=="all"),include_html=(kind=="all"),
                            progress_callback=lambda i,total,node,stage:self._export_queue.put(("progress",(i,total,node,stage))))
                    self._export_queue.put(("done",path))
                except Exception as exc:self._export_queue.put(("error",str(exc)))
            self._export_worker=threading.Thread(target=worker,daemon=True,name="FootingsEC7-export-lote")
            self._export_worker.start();self.root.after(150,self._poll_export_queue)
        ttk.Button(dialog,text="Excel consolidado: todos os nós e verificações",command=lambda:export_mode("summary")).pack(fill="x",padx=14,pady=4)
        ttk.Button(dialog,text="ZIP otimizado: XLSX técnico + dados integrais por nó",command=lambda:export_mode("full")).pack(fill="x",padx=14,pady=4)
        ttk.Button(dialog,text="ZIP otimizado: XLSX + dados integrais + PDF/HTML",command=lambda:export_mode("all")).pack(fill="x",padx=14,pady=4)
        ttk.Button(dialog,text="Cancelar",command=dialog.destroy).pack(pady=10)

    def _poll_export_queue(self)->None:
        try:kind,value=self._export_queue.get_nowait()
        except queue.Empty:
            if self._export_worker is not None and self._export_worker.is_alive():
                self.root.after(250,self._poll_export_queue)
            return
        if kind=="progress":
            i,total,node,stage=value
            self.status_var.set(f"Exportação ZIP: nó {node} ({i}/{total}) — {stage}")
            self.root.after(150,self._poll_export_queue)
            return
        self._export_worker=None
        monitor=getattr(self,"_export_monitor",None)
        if monitor is not None:
            win,bar=monitor;bar.stop();win.destroy();self._export_monitor=None
        self.batch_export_btn.configure(state="normal" if self.batch_result is not None else "disabled")
        if kind=="done":self.status_var.set(f"Memória exportada: {Path(value).name}")
        elif kind=="cancelled":self.status_var.set("Exportação cancelada; ficheiro anterior preservado.")
        else:
            self.status_var.set("Falha na exportação.")
            messagebox.showerror(APP_NAME,value)

    def calculate(self)->None:
        if self.vars['imef.enabled'].get():
            entry=self._active_registered_foundation()
            if entry is None:messagebox.showwarning(APP_NAME,'Registe a sapata na planta antes do cálculo MEF independente.');return
            
            if not self._site_update_active_registry():return
            entry=next(e for e in self.foundation_registry if e['name']==entry['name'])
            self._site_calculate_registered(entry=entry);return
        try:
            if self._active_registered_foundation() and not self._site_update_active_registry():return
            self.status_var.set("Cálculo em curso..."); self.root.update_idletasks()
            self.result=calculate_project(self.project_from_gui())
            node=str(self.result.project.reaction_table.selected_node).strip()
            if node and any(str(rr.node)==node for rr in self.result.project.reaction_table.rows):
                self.foundation_registry,self.node_foundation_names=reconcile_isolated(
                    self.foundation_registry,{node:self.result},self.node_foundation_names,source='individual')
                self.vars['foundation_name'].set(self.node_foundation_names[node])
                live_project=self.project_from_gui()
                for entry in self.foundation_registry:
                    if entry['kind']=='isolated' and entry['nodes']==[node]:
                        record_calculation(live_project,entry,self.result.overall_status,'cálculo individual')
                        self._remember_individual_result(entry,self.result);break
                self._refresh_foundation_registry();self._schedule_site_plan()
            self.batch_result=None;self.batch_results_frame.pack_forget();self.batch_export_btn.configure(state="disabled")
            self.show_result(self.result); self.status_var.set(f"Cálculo concluído - resultado global: {self.result.overall_status}"); self._navigate("results");self.results_mode_tabs.select(self.overview_frame)
        except Exception as exc:
            self.status_var.set("Erro"); messagebox.showerror(APP_NAME,str(exc))

    def show_result(self, r: CalculationResult) -> None:
        self._set_unified_results(r,"isolated")
        for item in self.tree.get_children():
            self.tree.delete(item)
        for c in r.checks:
            self.tree.insert(
                "", "end",
                values=(c.group, c.name, f"{fmt(c.value)} {c.unit}", f"{fmt(c.limit)} {c.unit}", fmt(c.utilization, 3), c.status, c.reference),
                tags=(c.status,),
            )
        rx, ry = r.reinforcement["x"], r.reinforcement["y"]
        lines = [f"FUNDAÇÃO: {r.project.foundation_name or 'Não designada'}", f"RESULTADO GLOBAL DA ALTERNATIVA ISOLADA: {r.overall_status}"]
        node=str(r.project.reaction_table.selected_node).strip()
        linked=associated_straps(self.foundation_registry,node) if node else []
        if linked:
            names=', '.join(x['name'] for x in linked)
            lines.extend(['', 'ATENÇÃO — SAPATA ASSOCIADA A VIGA DE EQUILÍBRIO',
                f'Esta análise isolada utiliza reações ORIGINAIS do nó {node}.',
                f'Não é verificação desta sapata no conjunto: {names}.',
                'Selecione a viga na Planta / Fundações e calcule o CONJUNTO.',
                'A aprovação do conjunto depende das duas sapatas, viga, terreno e ligações.', ''])
        if r.structural.get("mode") == "imported_envelope":
            lines += [
                f"Nó analisado: {r.structural.get('selected_node', '-')}",
                f"Combinações ELU: {len(r.structural.get('elu_cases', []))}",
                f"Combinações ELS: {len(r.structural.get('sls_cases', []))}",
            ]
            elu_contacts = [(k, c) for k, c in r.contacts.items() if k.startswith("ELU")]
            sls_contacts = [(k, c) for k, c in r.contacts.items() if k.startswith("ELS")]
            if elu_contacts:
                key, contact = max(elu_contacts, key=lambda item: item[1].q_max)
                lines += ["", f"Pressão ELU máxima: {contact.q_max:.1f} kPa ({key})"]
            if sls_contacts:
                key, contact = max(sls_contacts, key=lambda item: item[1].q_max)
                lines.append(f"Pressão ELS máxima: {contact.q_max:.1f} kPa ({key})")
                key_min, contact_min = min(sls_contacts, key=lambda item: item[1].contact_ratio)
                lines.append(f"Contacto ELS mínimo: {contact_min.contact_ratio*100:.1f}% ({key_min})")
            lines += [
                "",
                f"Flexão x governante: {r.structural.get('governing_flexure_x', '-')}",
                f"Flexão y governante: {r.structural.get('governing_flexure_y', '-')}",
                f"Corte governante: {r.structural.get('governing_shear', '-')}",
                f"Punçoamento governante: {r.structural.get('governing_punching') or 'por verificar'}",
            ]
        else:
            lines.append("")
            for key, label in (("C1","C1"), ("C2","C2"), ("SLS","ELS")):
                contact = r.contacts.get(key)
                if contact is None:
                    lines.append(f"{label} · Sem solução de contacto. Consulte a verificação de equilíbrio.")
                else:
                    lines.append(f"{label} · {contact.q_min:.1f} a {contact.q_max:.1f} kPa · "
                                 f"área em contacto {contact.contact_ratio:.1%}")
        lines += [
            "",
            f"Armadura x: φ{rx.diameter_mm}/{rx.spacing_mm} mm  (As={rx.As_provided_mm2_per_m:.0f} mm²/m)",
            f"Armadura y: φ{ry.diameter_mm}/{ry.spacing_mm} mm  (As={ry.As_provided_mm2_per_m:.0f} mm²/m)",
        ]
        if "x_top" in r.reinforcement:
            rt=r.reinforcement["x_top"]
            lines.append(f"Armadura superior x: φ{rt.diameter_mm}/{rt.spacing_mm} mm  (As={rt.As_provided_mm2_per_m:.0f} mm²/m)")
        if "y_top" in r.reinforcement:
            rt=r.reinforcement["y_top"]
            lines.append(f"Armadura superior y: φ{rt.diameter_mm}/{rt.spacing_mm} mm  (As={rt.As_provided_mm2_per_m:.0f} mm²/m)")
        transverse=_governing_transverse_reinforcement(r)
        if transverse.get("required"):
            if transverse.get("standard_solution_available"):
                lines += [
                    "",
                    (f"Armadura transversal de punçoamento: φ{transverse['diameter_mm']} / "
                     f"{transverse['tangential_spacing_mm']} mm no contorno; "
                     f"{transverse['bars_per_perimeter']} ramos/perímetro; "
                     f"s radial={transverse['radial_spacing_mm']} mm; "
                     f"mínimo {transverse['number_of_perimeters']} perímetros."),
                ]
            else:
                lines += ["", "Armadura transversal de punçoamento: sem solução no catálogo adotado."]
        if r.settlement.get("computed"):
            case = r.settlement.get("governing_case")
            suffix = f" — combinação {case}" if case else ""
            lines += ["", f"Assentamento máximo: {r.settlement['maximum_mm']:.2f} mm{suffix}"]
            if "differential_mm" in r.settlement:
                lines.append(f"Assentamento diferencial estimado: {r.settlement['differential_mm']:.2f} mm")
            if "rotation_x_rad" in r.settlement:
                lines.append(f"Rotação x/y: {r.settlement['rotation_x_rad']:.3e} / {r.settlement['rotation_y_rad']:.3e} rad")
            if r.settlement.get("depth_criterion_m") is not None:
                lines.append(f"Profundidade de influência adoptada: {r.settlement['depth_criterion_m']:.2f} m")
        if r.warnings:
            lines += ["", "ADVERTÊNCIAS TÉCNICAS:"] + [f"- {w}" for w in summarized_technical_warnings(r.warnings)]
        self.summary.configure(state="normal")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", "\n".join(lines))
        self.summary.configure(state="disabled")

    def auto_size(self)->None:
        if self.vars['imef.enabled'].get():
            messagebox.showwarning(APP_NAME,'O dimensionamento automático analítico não é uma verificação MEF. Desative expressamente o percurso MEF para utilizar o método de referência.');return
        if self._auto_worker is not None and self._auto_worker.is_alive():
            return
        try:
            project=self.project_from_gui()
            if project.reaction_table.rows and project.reaction_table.selected_node:
                rows=selected_reaction_rows(project.reaction_table)
                ids=parse_case_spec(project.reaction_table.sls_cases)|parse_case_spec(project.reaction_table.sls_frequent_cases)|parse_case_spec(project.reaction_table.sls_quasi_permanent_cases)
                elu=[r for r in rows if r.case not in ids]
                if elu and not any(reaction_to_action(r,project.reaction_table).N>0 for r in elu):
                    raw_pos=sum(r.FZ>0 for r in elu); raw_neg=sum(r.FZ<0 for r in elu)
                    suggested="Compressão positiva" if raw_pos>raw_neg else "Compressão negativa"
                    raise CalculationError(f"Convenção de FZ incompatível. Seleccione «{suggested}».")
        except Exception as exc:
            self.status_var.set("Erro de dados"); messagebox.showerror(APP_NAME,str(exc)); return
        limit_choice=messagebox.askyesnocancel(APP_NAME,'Bloquear as dimensões máximas B, L e h aos valores atuais?\nSim: não permite aumentos.\nNão: dimensionamento automático habitual.\nCancelar: não calcular.',parent=self.root)
        if limit_choice is None:return
        limits=(project.geometry.B,project.geometry.L,project.geometry.h) if limit_choice else None
        self._auto_cancel_event=threading.Event()
        self.auto_button.configure(state="disabled"); self._set_calculation_buttons_state("disabled"); self.cancel_auto_button.configure(state="normal");self.cancel_auto_button.pack(side="left",padx=2)
        self.status_var.set("Dimensionamento automático: preparação...")
        def progress(i:int,n:int,g:Geometry,message:str)->None:
            self._auto_queue.put(("progress",(i,n,g.B,g.L,g.h,message)))
        def worker()->None:
            try:
                self._auto_queue.put(("done",auto_size_project(project,progress_callback=progress,cancel_event=self._auto_cancel_event,max_dimensions=limits)))
            except Exception as exc:
                self._auto_queue.put(("error",exc))
        self._auto_worker=threading.Thread(target=worker,name="FootingsEC7-auto-size",daemon=True)
        self._auto_worker.start(); self.root.after(100,self._poll_auto_queue)

    def cancel_auto_size(self)->None:
        if self._auto_cancel_event is not None:
            self._auto_cancel_event.set(); self.status_var.set("A cancelar o dimensionamento automático...")

    def _poll_auto_queue(self)->None:
        finished=False
        try:
            while True:
                kind,payload=self._auto_queue.get_nowait()
                if kind=="progress":
                    i,n,B,L,h,message=payload
                    self.status_var.set(f"Dimensionamento automático — iteração {i}/{n}; B={B:.2f} m, L={L:.2f} m, h={h:.2f} m — {message}")
                elif kind=="done":
                    p,r=payload;self.load_project_to_gui(p)
                    node=str(r.project.reaction_table.selected_node).strip()
                    if node:
                        self.foundation_registry,self.node_foundation_names=reconcile_isolated(
                            self.foundation_registry,{node:r},self.node_foundation_names,source='dimensionamento automático')
                        self.node_geometry_overrides[node]=asdict(r.project.geometry)
                        live_project=self.project_from_gui()
                        for entry in self.foundation_registry:
                            if entry['kind']=='isolated' and entry['nodes']==[node]:
                                record_calculation(live_project,entry,r.overall_status,'dimensionamento automático')
                        self._refresh_foundation_registry();self._schedule_site_plan()
                    self.result=r; self.show_result(r)
                    self.status_var.set(f"Dimensionamento automático concluído — resultado global: {r.overall_status}")
                    self._navigate("results");self.results_mode_tabs.select(self.overview_frame); finished=True
                elif kind=="error":
                    self.status_var.set("Dimensionamento automático interrompido")
                    messagebox.showerror(APP_NAME,str(payload)); finished=True
        except queue.Empty:
            pass
        if finished or self._auto_worker is None or not self._auto_worker.is_alive():
            self.auto_button.configure(state="normal"); self._set_calculation_buttons_state("normal"); self.cancel_auto_button.configure(state="disabled");self.cancel_auto_button.pack_forget()
            self._auto_worker=None; self._auto_cancel_event=None
        else:
            self.root.after(100,self._poll_auto_queue)

    def _choose_project_export(self,project,cache):
        """Explicit scope and formats. Counts come from the same eligibility rules as the exporter."""
        from .project_export import export_scope
        rows=export_scope(project,cache)
        eligible=[r for r in rows if r['eligibility'].startswith('ELEGÍVEL')]
        if not eligible:raise CalculationError('Não existem fundações com cálculo registado e dados atuais. Calcule o projeto antes de exportar.')
        cached=sum(r['reuse'] for r in eligible);out={}
        win=tk.Toplevel(self.root);win.title('Exportar projeto');win.transient(self.root);win.resizable(False,False)
        f=ttk.Frame(win,padding=18);f.pack(fill='both',expand=True)
        ttk.Label(f,text='Pacote de memórias do projeto',style='Section.TLabel').pack(anchor='w')
        ttk.Label(f,text=f'{len(eligible)} modelos elegíveis · {cached} com resultado atual na sessão · {len(rows)-len(eligible)} restantes no índice.',wraplength=460).pack(anchor='w',pady=(4,9))
        scope=tk.StringVar(value='session' if cached else 'recalculate')
        ttk.Label(f,text='Âmbito',font=('Segoe UI',10,'bold')).pack(anchor='w')
        session=ttk.Radiobutton(f,text='Só resultados atuais da sessão (sem novo cálculo)',variable=scope,value='session');session.pack(anchor='w')
        if not cached:session.configure(state='disabled')
        ttk.Radiobutton(f,text='Todos os elegíveis (autorizar recálculo quando necessário)',variable=scope,value='recalculate').pack(anchor='w')
        ttk.Separator(f).pack(fill='x',pady=10)
        ttk.Label(f,text='Formatos das memórias individuais',font=('Segoe UI',10,'bold')).pack(anchor='w')
        vars={k:tk.BooleanVar(value=True) for k in ('xlsx','pdf','html')}
        for k,title in (('xlsx','XLSX — dados técnicos'),('pdf','PDF — memória de cálculo'),('html','HTML — memória navegável')):
            ttk.Checkbutton(f,text=title,variable=vars[k]).pack(anchor='w')
        individual=tk.BooleanVar(value=True)
        ttk.Checkbutton(f,text='Incluir relatórios de cada sapata e viga dos conjuntos',variable=individual).pack(anchor='w')
        ttk.Label(f,text='O índice de resultados e os dados JSON.gz integrais são sempre incluídos. As omissões e os estados pendentes ficam explícitos.',wraplength=460,style='Sub.TLabel').pack(anchor='w',pady=8)
        caption=tk.StringVar()
        def update(*_):
            n=cached if scope.get()=='session' else len(eligible)
            caption.set(f'{n} modelos a exportar · {0 if scope.get()=="session" else len(eligible)-cached} a recalcular')
        scope.trace_add('write',update);update()
        ttk.Label(f,textvariable=caption,style='Section.TLabel').pack(anchor='w',pady=(3,8))
        buttons=ttk.Frame(f);buttons.pack(fill='x')
        def confirm():
            out.update(session_only=scope.get()=='session',include_elements=individual.get(),**{'include_'+k:v.get() for k,v in vars.items()});win.destroy()
        ttk.Button(buttons,text='Continuar…',style='Accent.TButton',command=confirm).pack(side='right')
        ttk.Button(buttons,text='Cancelar',command=win.destroy).pack(side='right',padx=5)
        win.grab_set();self.root.wait_window(win)
        return out or None

    def export_project_gui(self) -> None:
        """Exportação global assíncrona; o recálculo exige escolha explícita."""
        if self._export_worker is not None:
            messagebox.showinfo(APP_NAME,"Já existe uma exportação em curso.");return
        if self._network_calculation_busy or self._network_mesh_busy or self._extended_busy or any(t is not None and t.is_alive() for t in (self._auto_worker,self._batch_worker)):
            messagebox.showwarning(APP_NAME,"Aguarde o fim do cálculo atual.");return
        if self._project_export_worker is not None:
            if self._project_export_cancel is not None and messagebox.askyesno(APP_NAME,'Exportação em curso. Pretende cancelar após a fundação atual?'):
                self._project_export_cancel.set()
            return
        try:
            project=self.project_from_gui()
            cache={name:(job['signature'],job['result']) for name,job in getattr(self,'_whole_results',{}).items() if job.get('result') is not None}
            options=self._choose_project_export(project,cache)
            if options is None:return
            safe=re.sub(r'[^A-Za-z0-9_-]+','_',project.project_name).strip('_') or 'Projeto'
            path=filedialog.asksaveasfilename(title='Exportar projeto — ZIP',defaultextension='.zip',initialfile=f'{safe}_Memorias.zip',filetypes=[('Pacote ZIP','*.zip')])
            if not path:return
            self._project_export_cancel=threading.Event()
            self.project_export_btn.configure(text='Cancelar exportação')
            self.status_var.set('Projeto: a preparar exportação…')
            win=tk.Toplevel(self.root);win.title('Exportação do projeto');win.transient(self.root);win.resizable(False,False)
            frame=ttk.Frame(win,padding=18);frame.pack(fill='both',expand=True)
            ttk.Label(frame,text='Exportação do projeto',style='Section.TLabel').pack(anchor='w')
            label=tk.StringVar(value='A preparar os modelos selecionados…')
            ttk.Label(frame,textvariable=label,wraplength=420).pack(anchor='w',pady=6)
            bar=ttk.Progressbar(frame,mode='indeterminate',length=390);bar.pack(fill='x',pady=8);bar.start(12)
            def cancel():
                self._project_export_cancel.set();label.set('Cancelamento solicitado. A terminar o modelo atual…');button.configure(state='disabled')
            button=ttk.Button(frame,text='Cancelar',command=cancel);button.pack(anchor='e');win.protocol('WM_DELETE_WINDOW',cancel)
            self._project_export_monitor=(win,bar,label)
            def progress(i,total,name,stage):self._project_export_queue.put(('progress',(i,total,name,stage)))
            def worker():
                try:
                    result=export_calculated_project_zip(project,path,progress,cancel_event=self._project_export_cancel,cached_results=cache,**options)
                    self._project_export_queue.put(('done',(path,result)))
                except Exception as exc:self._project_export_queue.put(('error',str(exc)))
            self._project_export_worker=threading.Thread(target=worker,name='FootingsEC7-project-export',daemon=True)
            self._project_export_worker.start();self.root.after(100,self._poll_project_export)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc))

    def _poll_project_export(self) -> None:
        try:
            while True:
                kind,value=self._project_export_queue.get_nowait()
                if kind=='progress':
                    i,total,name,stage=value
                    self.status_var.set(f'Exportar projeto {i}/{total}: {name} — {stage}')
                    if getattr(self,'_project_export_monitor',None) and not self._project_export_cancel.is_set():
                        _,bar,label=self._project_export_monitor;bar.stop();bar.configure(mode='determinate',maximum=max(total,1),value=i if stage in ('Concluído','Erro') else max(0,i-1));label.set(f'{i}/{total} · {name} — {stage}')
                elif kind=='done':
                    path,rows=value
                    successful=sum(bool(r['report']) for r in rows)
                    failed=sum(bool(r['error']) and not r['report'] for r in rows)
                    self.status_var.set(f'Arquivo {Path(path).name}: {successful} memórias, {failed} erros. Consulte o resumo.')
                    messagebox.showinfo(APP_NAME,f'Exportação concluída: {successful} fundações.\n'
                        f'{failed} erros individuais.\n\n'
                        f'Ficheiro: {path}\nConsulte 00_RESUMO_PROJETO.html no ZIP.')
                elif kind=='error':
                    self.status_var.set('Falha ou cancelamento da exportação do projeto')
                    messagebox.showerror(APP_NAME,value)
        except queue.Empty:pass
        if self._project_export_worker is not None and self._project_export_worker.is_alive():
            self.root.after(120,self._poll_project_export)
        else:
            self._project_export_worker=None;self._project_export_cancel=None
            if getattr(self,'_project_export_monitor',None):
                win,bar,_=self._project_export_monitor;bar.stop();win.destroy();self._project_export_monitor=None
            self.project_export_btn.configure(state='normal',text='Exportar projeto completo (ZIP)')

    def _refresh_workspace_label(self) -> None:
        name = Path(self.project_path).name if self.project_path else "Projeto não guardado"
        rev = int(self._workspace_meta.get("revision", 0))
        self.workspace_label.set(f"{name}  ·  Rev. {rev}" if rev else name)

    def new_project(self)->None:
        if self._network_calculation_busy or self._network_mesh_busy or self._extended_busy or any(t is not None and t.is_alive() for t in (self._project_export_worker,self._export_worker,self._auto_worker,self._batch_worker)):
            messagebox.showwarning(APP_NAME, "Aguarde a conclusão ou cancele a operação atual antes de mudar de projeto.")
            return
        if not self._allow_project_change("criar um projeto"):
            return
        self.project_path = None
        self._workspace_meta = {"revision": 0, "history": []}
        self.result = None
        self.batch_result = None
        self.batch_results_frame.pack_forget()
        self.load_project_to_gui(ProjectData(layers=[],action_reference_policy="footing_top",independent_mef_settings={"enabled":True}))
        self._mark_project_clean()
        self._refresh_workspace_label()
        self.status_var.set("Novo projeto criado — guardar revisões para preservar os nós e alterações")

    def open_project(self)->None:
        if self._network_calculation_busy or self._network_mesh_busy or self._extended_busy or any(t is not None and t.is_alive() for t in (self._project_export_worker,self._export_worker,self._auto_worker,self._batch_worker)):
            messagebox.showwarning(APP_NAME, "Aguarde a conclusão ou cancele a operação atual antes de mudar de projeto.")
            return
        path = filedialog.askopenfilename(filetypes=[("Projeto FootingsEC7", "*.json"), ("Todos os ficheiros", "*.*")])
        if not path:
            return
        try:
            if not self._allow_project_change("abrir o projeto"):
                return
            project, meta = read_project_workspace(path)
            self.batch_results_frame.pack_forget()
            self.load_project_to_gui(project)
            self.project_path = path
            self._workspace_meta = meta
            self.result = None
            self.batch_result = None
            self._mark_project_clean()
            self._refresh_workspace_label()
            self.status_var.set(f"Projeto aberto: {Path(path).name} | Rev. {meta['revision']}")
        except Exception as exc:
            messagebox.showerror(APP_NAME, f"Não foi possível abrir o projeto:\n{exc}")

    def save_project(self, label: str = "") -> bool:
        if not self._site_update_active_registry():return False
        path = self.project_path
        if not path:
            return self.save_project_as(label=label)
        try:
            project = self.project_from_gui()
            previous = int(self._workspace_meta.get("revision", 0))
            meta = write_project_revision(path, project, label, force_revision=bool(label.strip()))
            self._workspace_meta = meta
            self._refresh_workspace_label()
            if meta["revision"] == previous:
                self.status_var.set(f"Projeto já atualizado: {Path(path).name} — sem alterações desde a última gravação")
            else:
                self.status_var.set(f"Revisão {meta['revision']} guardada: {Path(path).name} — anteriores recuperáveis em Histórico")
            self._mark_project_clean(project)
            return True
        except Exception as exc:
            messagebox.showerror(APP_NAME, f"Falha ao guardar:\n{exc}")
            return False

    def save_project_as(self, label: str = "") -> bool:
        if not self._site_update_active_registry():return False
        path = filedialog.asksaveasfilename(title="Guardar projeto como...", defaultextension=".json",
                initialfile=Path(self.project_path).name if self.project_path else "Projeto_FootingsEC7.json",
                filetypes=[("Projeto FootingsEC7", "*.json")])
        if not path:
            return False
        if Path(path).exists() and str(Path(path).resolve()) != str(Path(self.project_path or "").resolve()):
            if not messagebox.askyesno(APP_NAME, "O ficheiro já existe. Guardar por cima?\nO histórico existente será preservado."):
                return False
        try:
            project = self.project_from_gui()
            carry = self._workspace_meta if not Path(path).exists() else None
            meta = write_project_revision(path, project, label or "Nova cópia do projeto", carry_history=carry)
            self.project_path = path
            self._workspace_meta = meta
            self._refresh_workspace_label()
            self.status_var.set(f"Projeto guardado: {Path(path).name} — revisão {meta['revision']}")
            self._mark_project_clean(project)
            return True
        except Exception as exc:
            messagebox.showerror(APP_NAME, f"Falha ao guardar como:\n{exc}")
            return False

    def save_named_revision(self) -> None:
        try:
            node = str(self.vars["reaction.selected_node"].get()).strip() or "manual"
            name = simpledialog.askstring("Guardar revisão", "Descrição da nova revisão (ex.: Nó 12 — sapata 1,60 × 1,80):",
                                          initialvalue=f"Nó {node} — solução revista", parent=self.root)
            if name is not None:
                self.save_project(label=name)
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def show_project_history(self) -> None:
        if not self.project_path:
            messagebox.showinfo(APP_NAME, "Guarde o projeto para começar o histórico de revisões.")
            return
        try:
            live, meta = read_project_workspace(self.project_path)
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return
        dialog = tk.Toplevel(self.root)
        dialog.title("Histórico de revisões do projeto")
        dialog.geometry("850x450")
        dialog.transient(self.root)
        dialog.grab_set()
        ttk.Label(dialog, text="Histórico do projeto — escolha uma revisão para restaurar", font=("Segoe UI", 13, "bold")).pack(anchor="w", padx=18, pady=(18, 8))
        ttk.Label(dialog, text="Restaurar carrega os dados na interface; só ficam definitivos depois de clicar em Guardar.",
                  style="Sub.TLabel").pack(anchor="w", padx=18, pady=(0, 10))
        cols = ("number", "saved_at", "node", "label")
        tree = ttk.Treeview(dialog, columns=cols, show="headings", selectmode="browse")
        for key, label, width in (("number", "Rev.", 65), ("saved_at", "Guardada em", 160),
                                   ("node", "Nó", 85), ("label", "Descrição", 470)):
            tree.heading(key, text=label)
            tree.column(key, width=width, stretch=(key == "label"))
        scrollbar = ttk.Scrollbar(dialog, command=tree.yview)
        tree.configure(yscrollcommand=scrollbar.set)
        tree.pack(side="left", fill="both", expand=True, padx=(18, 0), pady=(0, 80))
        scrollbar.pack(side="left", fill="y", pady=(0, 80))
        snapshots = list(meta.get("history", [])) + [{"revision": meta["revision"],
            "saved_at": meta.get("saved_at", ""), "node": live.reaction_table.selected_node,
            "label": meta.get("label", "Atual"), "project": live.to_dict()}]
        for i, row in enumerate(snapshots):
            tree.insert("", "end", iid=str(i), values=(row.get("revision", ""), row.get("saved_at", ""),
                row.get("node", ""), row.get("label", "")))
        tree.selection_set(str(len(snapshots) - 1))
        buttons = ttk.Frame(dialog)
        buttons.place(relx=1, rely=1, x=-18, y=-18, anchor="se")
        def restore():
            if not tree.selection():
                return
            if not self._allow_project_change("restaurar a revisão"):
                return
            row = snapshots[int(tree.selection()[0])]
            project = ProjectData.from_dict(row["project"])
            self.load_project_to_gui(project)
            self.result = None
            self.batch_result = None
            self.status_var.set(f"Revisão {row['revision']} recuperada na interface; guarde para a tornar atual")
            dialog.destroy()
        ttk.Button(buttons, text="Fechar", command=dialog.destroy).pack(side="right", padx=4)
        ttk.Button(buttons, text="Restaurar revisão", style="Accent.TButton", command=restore).pack(side="right", padx=4)
        tree.bind("<Double-1>", lambda event: restore())

    def _ensure_result(self)->CalculationResult:
        current=self.project_from_gui()
        if current.independent_mef_settings.get('enabled') is True:
            raise CalculationError('Percurso MEF ativo: calcule e exporte pela síntese do projeto; a memória analítica não é o resultado MEF.')
        if self.result is None:
            raise CalculationError("Calcule primeiro a sapata individual. Se estiver em rede, exporte os resultados do conjunto na respetiva vista.")
        elif not results_match_project(self.result,current,self.batch_result is not None and
                                    str(self.result.project.reaction_table.selected_node) in self.batch_result.results and
                                    self.batch_result.results[str(self.result.project.reaction_table.selected_node)] is self.result):
            raise CalculationError(
                "Os dados de entrada foram alterados após o cálculo. Execute novamente o cálculo do nó "
                "ou do lote antes de exportar a memória. Nunca serão exportados resultados desatualizados."
            )
        return self.result

    def _start_single_xlsx_export(self,exporter,result,path):
        self._start_single_report_export(exporter,result,path)

    def _start_single_report_export(self,exporter,result,path):
        from .ui_workflow import atomic_export,ExportCancelled
        if self._export_worker is not None or self._project_export_worker is not None:
            messagebox.showinfo(APP_NAME,'Já existe uma exportação em curso.');return
        cancel=threading.Event()
        fmt=Path(path).suffix.upper().lstrip('.')
        self.status_var.set(f'A exportar {fmt}…')
        win=tk.Toplevel(self.root);win.title('Exportar memória');win.transient(self.root);win.resizable(False,False)
        frame=ttk.Frame(win,padding=18);frame.pack(fill='both',expand=True)
        ttk.Label(frame,text='Exportação '+fmt,style='Section.TLabel').pack(anchor='w')
        ttk.Label(frame,text=Path(path).name,wraplength=400).pack(anchor='w',pady=6)
        info=tk.StringVar(value='A preparar o ficheiro. Pode continuar a consultar os resultados.')
        ttk.Label(frame,textvariable=info,wraplength=400).pack(anchor='w')
        bar=ttk.Progressbar(frame,mode='indeterminate',length=350);bar.pack(fill='x',pady=12);bar.start(12)
        def request_cancel():
            cancel.set();info.set('Cancelamento solicitado. A terminar a escrita temporária…');button.configure(state='disabled')
        button=ttk.Button(frame,text='Cancelar',command=request_cancel);button.pack(anchor='e')
        win.protocol('WM_DELETE_WINDOW',request_cancel)
        self._export_monitor=(win,bar)
        def worker():
            try:
                atomic_export(exporter,result,path,cancel);self._export_queue.put(('done',path))
            except ExportCancelled as exc:self._export_queue.put(('cancelled',str(exc)))
            except Exception as exc:self._export_queue.put(('error',str(exc)))
        self._export_worker=threading.Thread(target=worker,daemon=True,name='FootingsEC7-export-'+fmt)
        self._export_worker.start();self.root.after(150,self._poll_export_queue)

    def export_xlsx_gui(self) -> None:
        try:
            result = self._ensure_result()
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".xlsx",
            filetypes=[("Memória de cálculo Excel", "*.xlsx")],
            initialfile=f"{self.project_from_gui().project_name}_memoria_calculo.xlsx",
        )
        if not path:
            return
        try:
            self._start_single_xlsx_export(export_xlsx,result,path)
        except Exception as exc:
            messagebox.showerror(APP_NAME, str(exc))

    def export_html_gui(self)->None:
        try:r=self._ensure_result()
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc));return
        path=filedialog.asksaveasfilename(defaultextension=".html",filetypes=[("Relatório síntese HTML","*.html")],initialfile=f"{self.project_from_gui().project_name}_relatorio_sintese.html")
        if not path:return
        self._start_single_report_export(lambda data,target:Path(target).write_text(result_to_html(data),encoding="utf-8"),r,path)

    def export_pdf_gui(self)->None:
        try:r=self._ensure_result()
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc));return
        path=filedialog.asksaveasfilename(defaultextension=".pdf",filetypes=[("Relatório síntese PDF","*.pdf")],initialfile=f"{self.project_from_gui().project_name}_relatorio_sintese.pdf")
        if not path:return
        try:self._start_single_report_export(export_pdf,r,path)
        except Exception as exc:messagebox.showerror(APP_NAME,str(exc))


# -----------------------------------------------------------------------------
# Testes internos e linha de comandos
# -----------------------------------------------------------------------------


