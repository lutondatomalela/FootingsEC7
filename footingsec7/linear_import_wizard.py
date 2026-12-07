"""Fluxo único e reversível para importar ações distribuídas (kN/m, kNm/m).

O assistente NÃO identifica automaticamente paredes apenas com reações. Não
modifica o projeto até ao compromisso final explícito do utilizador.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import re
import csv
import io
from pathlib import Path
from typing import Any, Callable

from .data import tk, ttk, messagebox
from tkinter import filedialog
from .inputs import parse_case_spec
from .linear_reactions import LinearReactionCatalog, convert_line_case, suggested_groups
from . import extended


def id_sort(value: str) -> tuple[int, int | str]:
    return (0, int(value)) if value.isdigit() else (1, value)


def compact_case_ids(cases: list[str]) -> str:
    """Compacta casos inteiros consecutivos, sem alterar a semântica."""
    numerics = sorted({int(v) for v in cases if v.isdigit()})
    others = sorted({v for v in cases if not v.isdigit()})
    ranges = []
    i = 0
    while i < len(numerics):
        start = end = numerics[i]
        while i+1 < len(numerics) and numerics[i+1] == end+1:
            i += 1
            end = numerics[i]
        ranges.append(str(start) if start == end else f'{start}-{end}')
        i += 1
    return ' '.join(ranges + others)


@dataclass
class ImportResult:
    kind: str
    ids: list[str]
    converted: dict[str, list[extended.LineCase]]
    wall_lines: str = ""
    line_text: str = ""
    els_cases: set[str] | None = None
    foundation_name: str = ''


def validate_wall_values(raw: tuple[str, ...], id_: str) -> extended.WallSegment:
    if len(raw) != 5:
        raise ValueError(f"ID {id_}: indique X1, Y1, X2, Y2 e espessura.")
    try:
        vals = tuple(float(v.strip().replace(',', '.')) for v in raw)
    except ValueError:
        raise ValueError(f"ID {id_}: as coordenadas e a espessura devem ser números.") from None
    x1, y1, x2, y2, t = vals
    if not all(math.isfinite(v) for v in vals) or t <= 0:
        raise ValueError(f"ID {id_}: valores finitos e espessura positiva são obrigatórios.")
    if math.hypot(x2-x1, y2-y1) < 1e-8:
        raise ValueError(f"ID {id_}: troço de parede sem comprimento.")
    return extended.WallSegment(x1, y1, x2, y2, t, id_)


def compile_import(catalog: LinearReactionCatalog, kind: str, ids: list[str],
                   els_spec: str, fz_positive: bool, invert: bool,
                   els_kind: str = 'ELS_C',
                   walls: dict[str, extended.WallSegment] | None = None) -> ImportResult:
    """Valida todos os IDs/combinações/geometria antes de alterar qualquer estado da GUI."""
    if kind not in ('strip', 'core'):
        raise ValueError('Escolha sapata corrida ou fundação de núcleo.')
    if len(ids) != len(set(ids)):
        raise ValueError('A mesma reação não pode ser associada duas vezes.')
    if not ids or (kind == 'core' and len(ids) < 2):
        raise ValueError('Selecione pelo menos um ID para corrida ou dois para núcleo.')
    unknown = sorted(set(ids) - set(catalog.eligible), key=id_sort)
    if unknown:
        raise ValueError('IDs sem todas as combinações válidas: ' + ', '.join(unknown[:12]))
    if els_kind not in ('ELS_C', 'ELS_F', 'ELS_QP'):
        raise ValueError('Tipo de combinação ELS inválido.')
    els = parse_case_spec(els_spec)
    if not els or not (els & catalog.all_cases) or catalog.all_cases <= els:
        raise ValueError('Indique casos ELS existentes e deixe pelo menos um caso ELU.')
    nonexistent = els - catalog.all_cases
    if nonexistent:
        raise ValueError('Casos ELS não encontrados no ficheiro: '+', '.join(sorted(nonexistent, key=id_sort)[:15]))
    converted = {id_: [convert_line_case(r, els_kind if r.case in els else 'ELU',
                      fz_positive, invert) for r in catalog.eligible[id_]] for id_ in ids}
    result = ImportResult(kind, list(ids), converted, els_cases=els)
    if kind == 'strip' and len(ids) == 1:
        rows = sorted(converted[ids[0]], key=lambda r:id_sort(r.case))
        result.line_text = '\n'.join(
            f'{r.case}; {r.kind}; {r.N_per_m:.6g}; {r.Hx_per_m:.6g}; {r.Hy_per_m:.6g}; '
            f'{r.Mx_per_m:.6g}; {r.My_per_m:.6g}; {r.Mz_per_m:.6g}' for r in rows)
    else:
        walls = walls or {}
        if set(walls) != set(ids):
            missing = sorted(set(ids) - set(walls), key=id_sort)
            raise ValueError('Faltam troços de parede para os IDs: '+', '.join(missing[:12]))
        lines=[]
        for id_ in ids:
            w = walls[id_]
            if w.source_id != id_:
                raise ValueError(f'Parede do ID {id_}: associação de origem incompatível.')
            validate_wall_values(tuple(str(v) for v in (w.x1,w.y1,w.x2,w.y2,w.thickness)), id_)
            lines.append(f'{w.x1:g}; {w.y1:g}; {w.x2:g}; {w.y2:g}; {w.thickness:g}; {id_}')
        result.wall_lines='\n'.join(lines)
    return result


WALL_CSV_COLUMNS=('ID','X1','Y1','X2','Y2','ESPESSURA')


def wall_layout_template(ids: list[str], existing: dict[str, extended.WallSegment] | None = None) -> str:
    """Modelo auditável com uma linha por origem. Coordenadas locais em metros."""
    buf=io.StringIO();writer=csv.writer(buf,delimiter=';',lineterminator='\n')
    writer.writerow(WALL_CSV_COLUMNS)
    existing=existing or {}
    for id_ in ids:
        w=existing.get(id_)
        writer.writerow([id_]+([f'{v:g}' for v in (w.x1,w.y1,w.x2,w.y2,w.thickness)]
                             if w else ['','','','','']))
    return buf.getvalue()


def parse_wall_layout(text: str, selected_ids: list[str]) -> dict[str, extended.WallSegment]:
    """Valida layout CSV (separador ;), sem supor paredes a partir de nós."""
    reader=csv.reader(io.StringIO(text.lstrip('\ufeff')),delimiter=';')
    header=next(reader,None)
    if not header or tuple(s.strip().upper() for s in header)!=WALL_CSV_COLUMNS:
        raise ValueError('Cabeçalho esperado: ID;X1;Y1;X2;Y2;ESPESSURA (m, coordenadas locais).')
    allowed=set(selected_ids)
    result={}
    for lineno,rec in enumerate(reader,2):
        if not rec or all(not c.strip() for c in rec):continue
        if len(rec)!=6:
            raise ValueError(f'Linha {lineno}: seis colunas obrigatórias.')
        n=rec[0].strip()
        if n not in allowed:
            raise ValueError(f'Linha {lineno}: ID {n} não pertence à fundação selecionada.')
        if n in result:
            raise ValueError(f'Linha {lineno}: ID {n} repetido.')
        result[n]=validate_wall_values(tuple(rec[1:]),n)
    return result


class LinearImportWizard:
    """Passos: 1) ID(s) e tipo; 2) condições e paredes; 3) aplicar atomicamente."""
    def __init__(self, parent: tk.Misc, catalog: LinearReactionCatalog,
                 coordinates: dict[str, dict[str, Any]], initial_kind: str,
                 sls_cases: str, existing_walls: str, on_apply: Callable[[ImportResult], None],
                 project_foundations: list[dict[str, Any]] | None = None):
        self.parent, self.catalog, self.coordinates = parent, catalog, coordinates
        self.on_apply = on_apply
        self.project_foundations = [dict(e) for e in (project_foundations or [])
                                    if e.get('kind') in ('strip', 'core') and e.get('nodes')]
        self.foundation_choices = {f"{e['name']}  ·  {'Corrida' if e['kind']=='strip' else 'Núcleo'}  ·  "
                                   f"{len(e['nodes'])} nós ({sum(str(n) in catalog.eligible for n in e['nodes'])} válidos)":e
                                   for e in self.project_foundations}
        self.group_choice = tk.StringVar(value='Seleção manual (sem cadastro)')
        self.group_warning = tk.StringVar(value='')
        self.group_has_columns=False
        self.group_zero_vertical=False
        self.kind = tk.StringVar(value=initial_kind if initial_kind in ('strip','core') else 'strip')
        # Pré-preencher apenas casos existentes: evita avisos desnecessários se
        # a tabela exportada tiver menos combinações do que a seleção global.
        try:
            configured = parse_case_spec(sls_cases.strip())
        except ValueError:
            configured = set()
        if not configured:
            # Convenção utilizada no exemplo, nunca uma classificação normativa.
            configured = parse_case_spec('302-318')
        detected = sorted(configured & catalog.all_cases, key=id_sort)
        self.els = tk.StringVar(value=compact_case_ids(detected) if detected else '')
        self.els_kind = tk.StringVar(value='ELS_C')
        self.compression = tk.BooleanVar(value=True)
        self.invert = tk.BooleanVar(value=False)
        self.query = tk.StringVar(value='')
        self.only_selected=tk.BooleanVar(value=False)
        self.query.trace_add('write',lambda *_: self._render_ids())
        self.ids: list[str] = []
        self.walls: dict[str, extended.WallSegment] = {}
        self.stage = 0
        self.proposals = suggested_groups(catalog, coordinates)
        try:
            self.previous_walls = extended.parse_walls(existing_walls)
        except Exception:
            self.previous_walls = []
        for w in self.previous_walls:
            if w.source_id:
                self.walls[w.source_id] = w
        self.window = tk.Toplevel(parent)
        self.window.title('Assistente de reações por metro · FootingsEC7')
        self.window.geometry('1010x690')
        self.window.minsize(780, 565)
        self.window.transient(parent)
        self.window.grab_set()
        self.window.columnconfigure(0, weight=1)
        self.window.rowconfigure(2, weight=1)
        header = ttk.Frame(self.window, padding=(20,15,20,8));header.grid(row=0,column=0,sticky='ew')
        ttk.Label(header, text='IMPORTAR REAÇÕES POR METRO', font=('Segoe UI',15,'bold')).pack(anchor='w')
        ttk.Label(header,text=f'{catalog.source}  ·  {len(catalog.eligible)} IDs válidos  ·  '
                  f'{len(catalog.all_cases)} combinações  ·  {len(catalog.skipped)} IDs excluídos',
                  style='Sub.TLabel').pack(anchor='w',pady=(4,0))
        self.steps = ttk.Label(self.window,text='',font=('Segoe UI',10,'bold'))
        self.steps.grid(row=1,column=0,sticky='w',padx=20,pady=(0,6))
        self.area = ttk.Frame(self.window,padding=(20,6,20,4));self.area.grid(row=2,column=0,sticky='nsew')
        self.area.columnconfigure(0,weight=1);self.area.rowconfigure(0,weight=1)
        footer=ttk.Frame(self.window,padding=(20,8,20,16));footer.grid(row=3,column=0,sticky='ew')
        self.note=tk.StringVar(value='')
        ttk.Label(footer,textvariable=self.note,style='Sub.TLabel',wraplength=540).pack(side='left',fill='x',expand=True)
        self.cancel_btn=ttk.Button(footer,text='Cancelar',command=self.window.destroy)
        self.cancel_btn.pack(side='right',padx=(8,0))
        self.next_btn=ttk.Button(footer,text='Continuar  →',style='Accent.TButton',command=self._forward)
        self.next_btn.pack(side='right')
        self.back_btn=ttk.Button(footer,text='←  Voltar',command=self._back)
        self.back_btn.pack(side='right',padx=(0,8))
        self._show(0)

    def _clear(self):
        for widget in self.area.winfo_children():widget.destroy()

    def _show(self, stage: int) -> None:
        self.stage=stage;self._clear()
        for row in range(6):self.area.rowconfigure(row,weight=0)
        self.area.rowconfigure(3 if stage==0 else 2,weight=1 if stage==0 or self.kind.get()=='core' or len(self.ids)>1 else 0)
        self.steps.configure(text=('ETAPA 1 DE 2    ·    Selecionar reações' if stage==0 else
                                   'ETAPA 2 DE 2    ·    Confirmar ações e geometria'))
        self.back_btn.configure(state=('disabled' if stage==0 else 'normal'))
        self.next_btn.configure(text=('Continuar  →' if stage==0 else 'Importar para a fundação'))
        if stage==0:self._page_selection()
        else:self._page_confirm()

    def _page_selection(self) -> None:
        known=ttk.LabelFrame(self.area,text='1. Escolher fundação identificada no projeto (opcional)',padding=(10,7))
        known.grid(row=0,column=0,sticky='ew',pady=(1,9))
        known.columnconfigure(0,weight=1)
        if self.foundation_choices:
            options=['Seleção manual (sem cadastro)']+list(self.foundation_choices)
            self.foundation_combo=ttk.Combobox(known,textvariable=self.group_choice,values=options,
                                               state='readonly',width=63)
            self.foundation_combo.grid(row=0,column=0,sticky='w')
            ttk.Button(known,text='Carregar nós da fundação',command=self._choose_foundation).grid(row=0,column=1,padx=(9,0))
            ttk.Label(known,textvariable=self.group_warning,style='Sub.TLabel',wraplength=850,
                      justify='left').grid(row=1,column=0,columnspan=2,sticky='w',pady=(5,0))
        else:
            ttk.Label(known,style='Sub.TLabel',wraplength=870,
               text='Sem cadastro de fundações carregado. Abra primeiro um projeto com a lista de sapatas, '
                    'ou escolha manualmente os IDs das reações.').grid(row=0,column=0,sticky='w')
        kindbar=ttk.Frame(self.area);kindbar.grid(row=1,column=0,sticky='ew',pady=(1,8))
        ttk.Label(kindbar,text='Tipologia: ').pack(side='left')
        for label,val in [('Sapata corrida','strip'),('Sapata de núcleo','core')]:
            ttk.Radiobutton(kindbar,text=label,variable=self.kind,value=val,
                            command=self._type_changed).pack(side='left',padx=(4,14))
        searchbar=ttk.Frame(self.area);searchbar.grid(row=2,column=0,sticky='ew',pady=(0,8))
        ttk.Label(searchbar,text='Procurar ID:').pack(side='left')
        search=ttk.Entry(searchbar,textvariable=self.query,width=22)
        search.pack(side='left',padx=8)
        ttk.Button(searchbar,text='Limpar pesquisa',command=lambda:self.query.set('')).pack(side='left')
        ttk.Checkbutton(searchbar,text='Só IDs selecionados',variable=self.only_selected,
                        command=self._render_ids).pack(side='left',padx=(12,0))
        ttk.Button(searchbar,text='Sugerir grupo',command=self._suggest).pack(side='right')
        frame=ttk.Frame(self.area);frame.grid(row=3,column=0,sticky='nsew')
        frame.rowconfigure(0,weight=1);frame.columnconfigure(0,weight=1)
        cols=('marked','id','cases','fz','hint','coord')
        self.tree=ttk.Treeview(frame,columns=cols,show='headings',selectmode='none',height=10)
        for name,label,width in zip(cols,('','ID','Casos','|FZ| máx. [kN/m]','Sugestão','XY [m]'),(44,94,70,138,345,145)):
            self.tree.heading(name,text=label)
            self.tree.column(name,width=width,anchor='center' if name in ('marked','cases') else 'w',stretch=name=='hint')
        self.tree.tag_configure('picked',background='#dcecf8')
        self.tree.grid(row=0,column=0,sticky='nsew')
        bar=ttk.Scrollbar(frame,orient='vertical',command=self.tree.yview)
        bar.grid(row=0,column=1,sticky='ns');self.tree.configure(yscrollcommand=bar.set)
        self.tree.bind('<ButtonRelease-1>', self._clicked)
        addbar=ttk.Frame(self.area);addbar.grid(row=4,column=0,sticky='ew',pady=(9,0))
        ttk.Label(addbar,text='Adicionar IDs:').pack(side='left')
        self.manual=tk.StringVar()
        ttk.Entry(addbar,textvariable=self.manual,width=32).pack(side='left',padx=6)
        ttk.Button(addbar,text='Adicionar',command=self._manual_add).pack(side='left')
        ttk.Button(addbar,text='Limpar seleção',command=self._clear_selected).pack(side='right')
        self.picked_label=ttk.Label(self.area,text='');self.picked_label.grid(row=5,column=0,sticky='w',pady=(7,0))
        ttk.Label(self.area,style='Sub.TLabel',wraplength=850,
            text='Clique numa linha para incluir/excluir o ID. As sugestões não comprovam a tipologia. '
                 'As paredes e os comprimentos devem ser confirmados antes de integrar kN/m em kN.').grid(row=6,column=0,sticky='w',pady=(8,0))
        self._render_ids()
        self.note.set('Não é necessário preparar as paredes antes de importar. Se escolher núcleo, poderá defini-las no passo seguinte.')

    def _choose_foundation(self):
        entry=self.foundation_choices.get(self.group_choice.get())
        if entry is None:
            self.group_warning.set('Escolha uma fundação do cadastro para carregar os seus nós.');return
        wanted=[str(n) for n in entry.get('nodes',[])]
        unavailable=[n for n in wanted if n not in self.catalog.eligible]
        if unavailable:
            reasons=[]
            for n in unavailable[:10]:
                msg=self.catalog.skipped.get(n)
                reasons.append(f"{n}: {msg[0][:100]}" if msg else f'{n}: sem reação por metro')
            self.group_warning.set(f"{entry['name']}: {len(unavailable)} de {len(wanted)} IDs incompletos. "
                 + ' | '.join(reasons) + '. A seleção NÃO foi aplicada. Corrija a origem das ações.')
            self.note.set('Não é permitido importar apenas os IDs válidos de uma fundação sem rever os restantes.')
            return
        self.kind.set(entry['kind'])
        self.ids=list(dict.fromkeys(wanted))
        self.group_has_columns=(entry['kind']=='strip' and 'pilar' in str(entry.get('hint','')).casefold())
        self.group_zero_vertical=not any(abs(r.FZ)>1.e-8 for n in self.ids
                                            for r in self.catalog.eligible[n])
        self.only_selected.set(True)
        self.query.set('')
        self.group_warning.set(f"{entry['name']}: {len(self.ids)} IDs confirmados no CSV. " +
            ('ATENÇÃO: existem pilares neste lote; não se pode calcular só com reações lineares. '
             'Faltam as ações nodais concentradas e o respetivo dimensionamento.' if self.group_has_columns else
             'ATENÇÃO: as reações verticais são nulas em todos os IDs e casos; '
             'confirme se os apoios estão carregados.' if self.group_zero_vertical else
             'A geometria e a aplicação das ações precisam de confirmação.'))
        self._render_ids()
        self.note.set('Lista carregada do cadastro. Reveja-a antes de continuar.')

    def _type_changed(self):
        # Preservar os IDs ao alternar tipologia; nunca eliminar silenciosamente nós.
        self._render_ids()

    def _render_ids(self):
        if not hasattr(self,'tree') or not self.tree.winfo_exists():return
        self.tree.delete(*self.tree.get_children())
        q=self.query.get().lower().strip()
        hints={n:p['hint'] for p in self.proposals for n in p['ids']}
        for e in self.project_foundations:
            for n in e.get('nodes',[]):
                hints[str(n)]=f"{e['name']} ({'núcleo' if e['kind']=='core' else 'corrida'}) · confirmar"
        eligible=self.catalog.eligible
        for id_ in sorted(eligible,key=id_sort):
            if q and q not in id_.lower():continue
            if self.only_selected.get() and id_ not in self.ids:continue
            c=self.coordinates.get(id_)
            coord=f"{float(c['x']):.2f}; {float(c['y']):.2f}" if c and 'x' in c and 'y' in c else '—'
            max_fz=max(abs(r.FZ) for r in eligible[id_])
            self.tree.insert('','end',iid=id_,values=('●' if id_ in self.ids else '',id_,
                             len(eligible[id_]),f'{max_fz:.2f}',hints.get(id_,'Sem classificação'),coord),
                             tags=('picked',) if id_ in self.ids else ())
        self.picked_label.configure(text=f'Selecionados ({len(self.ids)}): '+(', '.join(self.ids[:22]) if self.ids else 'nenhum')+
                                    (' …' if len(self.ids)>22 else ''))

    def _clicked(self,event):
        id_=self.tree.identify_row(event.y)
        if id_:
            if id_ in self.ids:self.ids.remove(id_)
            else:self.ids.append(id_)
            self._render_ids()

    def _clear_selected(self):
        self.ids=[]
        self.group_has_columns=False
        self.group_zero_vertical=False
        self.group_choice.set('Seleção manual (sem cadastro)')
        self.group_warning.set('')
        self.only_selected.set(False)
        self._render_ids()

    def _manual_add(self):
        raw=self.manual.get().strip()
        items=[v for v in re.split(r'[\s,;]+',raw) if v]
        bad=[v for v in items if v not in self.catalog.eligible]
        if bad:
            messagebox.showwarning('ID não disponível','IDs inválidos/incompletos: '+', '.join(bad[:15]),parent=self.window)
            return
        for item in items:
            if item not in self.ids:
                self.ids.append(item)
        self.manual.set('');self._render_ids()

    def _suggest(self):
        if self.foundation_choices:
            self.note.set('Escolha o nome da fundação no cadastro superior. Não existe identificação automática '
                          'segura dos núcleos apenas pelas reações.')
            return
        if self.kind.get()=='strip':
            # Sem planta, escolher o primeiro ID seria uma proposta enganadora.
            self.note.set('A tabela por metro não distingue uma parede isolada de um núcleo. '
                          'Selecione o ID da sapata corrida a partir da planta estrutural.')
        else:
            self.note.set('Agrupamento automático não aplicado: a proximidade não comprova quais as paredes '
                          'do núcleo. Carregue o cadastro do projeto ou escolha os IDs na planta.')
        self._render_ids()

    def _page_confirm(self):
        ids=list(self.ids)
        ttk.Label(self.area,text=f"{'Sapata corrida' if self.kind.get()=='strip' else 'Núcleo'} · "
                  f'{len(ids)} ID(s) · {len(self.catalog.all_cases)} combinações',
                  font=('Segoe UI',12,'bold')).grid(row=0,column=0,sticky='w',pady=(0,12))
        box=ttk.LabelFrame(self.area,text='Ações e combinações',padding=10)
        box.grid(row=1,column=0,sticky='ew')
        ttk.Label(box,text='Casos ELS:').grid(row=0,column=0,sticky='w',padx=(0,8))
        ttk.Entry(box,textvariable=self.els,width=28).grid(row=0,column=1,sticky='w')
        ttk.Label(box,text='Tipo de ELS:').grid(row=0,column=2,sticky='w',padx=(20,6))
        ttk.Combobox(box,textvariable=self.els_kind,values=('ELS_C','ELS_F','ELS_QP'),
                     state='readonly',width=9).grid(row=0,column=3,sticky='w')
        ttk.Label(box,text='Proposta a confirmar com a tabela original; restantes casos serão ELU.',
                  style='Sub.TLabel').grid(row=1,column=0,columnspan=4,sticky='w',pady=(6,8))
        ttk.Checkbutton(box,text='FZ positivo representa compressão',variable=self.compression).grid(
            row=2,column=0,columnspan=2,sticky='w')
        ttk.Checkbutton(box,text='Inverter FX/FY/MX/MY/MZ',variable=self.invert).grid(
            row=2,column=2,columnspan=2,sticky='w')
        if self.kind.get()=='core' or len(ids)>1:
            self._build_wall_editor()
        else:
            ttk.Label(self.area,text=f'ID {ids[0]} → tabela de reações por metro da sapata corrida.',
                font=('Segoe UI',11)).grid(row=2,column=0,sticky='w',pady=(20,5))
            ttk.Label(self.area,style='Sub.TLabel',wraplength=870,
                      text='O eixo e a espessura da parede e as dimensões B/L continuam editáveis '
                           'na aba Fundações. Confirme as unidades e a geometria antes do cálculo.').grid(
                      row=3,column=0,sticky='w')
        self._refresh_preview()

    def _build_wall_editor(self):
        wallbox=ttk.LabelFrame(self.area,text='2. Troços de parede — coordenadas em metros',padding=10)
        wallbox.grid(row=2,column=0,sticky='nsew',pady=(12,0));wallbox.columnconfigure(0,weight=1)
        wallbox.rowconfigure(1,weight=1)
        self.wallbox_status=tk.StringVar(value='')
        ttk.Label(wallbox,textvariable=self.wallbox_status,style='Sub.TLabel').grid(
            row=4,column=0,sticky='e',pady=(0,2))
        ttk.Label(wallbox,style='Sub.TLabel',wraplength=800,
            text='Cada ID representa uma ação por metro. Defina o segmento físico correspondente '
                 'para integrar forças e momentos totais. Pode escolher os nós extremos do CSV de coordenadas.').grid(
            row=0,column=0,sticky='w',pady=(0,8))
        inner=ttk.Frame(wallbox);inner.grid(row=1,column=0,sticky='nsew')
        inner.columnconfigure(0,weight=2);inner.columnconfigure(1,weight=3)
        cols=('id','status','details')
        self.wtree=ttk.Treeview(inner,columns=cols,show='headings',height=7,selectmode='browse')
        for name,label,width in zip(cols,('ID','Estado','Comprimento / Espessura'),(95,120,210)):
            self.wtree.heading(name,text=label);self.wtree.column(name,width=width,anchor='w')
        self.wtree.grid(row=0,column=0,sticky='nsew',padx=(0,12))
        scroll=ttk.Scrollbar(inner,orient='vertical',command=self.wtree.yview)
        scroll.grid(row=0,column=0,sticky='nse',padx=(0,12))
        self.wtree.configure(yscrollcommand=scroll.set)
        inputs=ttk.Frame(inner);inputs.grid(row=0,column=1,sticky='nsew')
        self.wfields={}
        for idx,(key,title) in enumerate((('x1','X1'),('y1','Y1'),('x2','X2'),('y2','Y2'),('t','Espessura'))):
            ttk.Label(inputs,text=title+' [m]').grid(row=0,column=idx,padx=4,sticky='w')
            v=tk.StringVar();self.wfields[key]=v
            ttk.Entry(inputs,textvariable=v,width=10).grid(row=1,column=idx,padx=4,sticky='ew',pady=3)
            inputs.columnconfigure(idx,weight=1)
        self.start_node=tk.StringVar(value='')
        self.end_node=tk.StringVar(value='')
        node_ids=sorted((n for n,c in self.coordinates.items() if 'x' in c and 'y' in c),key=id_sort)
        if node_ids:
            endpoints=ttk.Frame(inputs);endpoints.grid(row=2,column=0,columnspan=5,sticky='ew',pady=(7,2))
            ttk.Label(endpoints,text='De nó').pack(side='left')
            ttk.Combobox(endpoints,values=node_ids,textvariable=self.start_node,width=11).pack(side='left',padx=5)
            ttk.Label(endpoints,text='Até nó').pack(side='left',padx=(12,0))
            ttk.Combobox(endpoints,values=node_ids,textvariable=self.end_node,width=11).pack(side='left',padx=5)
            ttk.Button(endpoints,text='Usar coordenadas dos dois nós',command=self._coords_from_nodes).pack(side='left',padx=(12,0))
        ttk.Button(inputs,text='Guardar troço deste ID',command=self._save_wall).grid(
            row=5,column=0,columnspan=5,sticky='w',pady=(11,4))
        self.whelp=tk.StringVar(value='Selecione um identificador na tabela à esquerda.')
        ttk.Label(inputs,textvariable=self.whelp,style='Sub.TLabel',wraplength=390).grid(
            row=6,column=0,columnspan=5,sticky='w',pady=(3,10))
        if len(self.previous_walls)==len(self.ids):
            ttk.Button(inputs,text='Reutilizar paredes já desenhadas (por ordem)',
                       command=self._reuse_previous).grid(row=7,column=0,columnspan=5,sticky='w',pady=(5,3))
        self.wtree.bind('<<TreeviewSelect>>',self._load_wall)
        actions=ttk.Frame(wallbox);actions.grid(row=3,column=0,sticky='ew',pady=(10,0))
        ttk.Button(actions,text='Ver planta XY',command=self._open_wall_plan).pack(side='left',padx=(0,10))
        ttk.Button(actions,text='Exportar modelo de paredes (CSV)',command=self._export_wall_layout).pack(side='left',padx=(0,10))
        ttk.Button(actions,text='Importar paredes preenchidas (CSV)',command=self._import_wall_layout).pack(side='left')
        self._render_walls()
        if self.ids:self.wtree.selection_set(self.ids[0]);self._load_wall()
        self.note.set('Cada reação kN/m será integrada usando o comprimento real do troço associado ao ID.')

    def _coords_from_nodes(self):
        start=self.start_node.get().strip();end=self.end_node.get().strip()
        if start==end or start not in self.coordinates or end not in self.coordinates:
            messagebox.showwarning('Extremos','Selecione dois nós distintos com coordenadas disponíveis.',parent=self.window)
            return
        a,b=self.coordinates[start],self.coordinates[end]
        # As coordenadas do CSV são globais; a geometria de extended usa
        # eixos locais centrados na fundação. A origem é apenas proposta.
        selected=[self.coordinates[n] for n in self.ids if n in self.coordinates]
        if not selected:
            messagebox.showwarning('Origem local','Carregue a fundação do cadastro ou selecione nós com coordenadas.',parent=self.window)
            return
        origin_x=(min(float(p['x']) for p in selected)+max(float(p['x']) for p in selected))/2
        origin_y=(min(float(p['y']) for p in selected)+max(float(p['y']) for p in selected))/2
        for key,value in zip(('x1','y1','x2','y2'),
                             (float(a['x'])-origin_x,float(a['y'])-origin_y,
                              float(b['x'])-origin_x,float(b['y'])-origin_y)) :
            self.wfields[key].set(str(value))
        self.whelp.set(f'Coordenadas locais centradas na envolvente XY dos IDs (origem global {origin_x:.3f}; {origin_y:.3f}). Confirme o centro real da sapata e os limites da parede.')

    def _export_wall_layout(self):
        path=filedialog.asksaveasfilename(parent=self.window,defaultextension='.csv',
                       initialfile='PAREDES_POR_ID_MODELO.csv',
                       filetypes=[('CSV (ponto e vírgula)','*.csv')])
        if path:
            Path(path).write_text(wall_layout_template(self.ids,self.walls),encoding='utf-8-sig')
            self.whelp.set('Modelo guardado. Preencha X1, Y1, X2, Y2 e ESPESSURA em metros locais; '
                           'não utilize coordenadas globais sem transformação.')

    def _import_wall_layout(self):
        path=filedialog.askopenfilename(parent=self.window,title='Importar traçados das paredes',
                    filetypes=[('CSV (ponto e vírgula)','*.csv')])
        if not path:return
        try:
            imported=parse_wall_layout(Path(path).read_text(encoding='utf-8-sig'),self.ids)
        except (OSError,ValueError) as exc:
            messagebox.showerror('Paredes não importadas',str(exc),parent=self.window);return
        self.walls.update(imported)
        self._render_walls()
        if self.ids and self.ids[0] in self.walls:
            self.wtree.selection_set(self.ids[0]);self._load_wall()
        self.whelp.set(f'{len(imported)} troço(s) importados. Confirme a implantação e os comprimentos na planta XY.')
        self._refresh_preview()

    def _open_wall_plan(self):
        """Planta informativa: pontos da origem CSV, linhas só quando confirmadas."""
        dialog=tk.Toplevel(self.window)
        dialog.title('Planta dos nós e troços confirmados')
        dialog.geometry('760x590')
        body=ttk.Frame(dialog,padding=12);body.pack(fill='both',expand=True)
        ttk.Label(body,text='Nós CSV (círculos) · Troços guardados (linhas)',
                  font=('Segoe UI',12,'bold')).pack(anchor='w')
        ttk.Label(body,style='Sub.TLabel',wraplength=700,
                  text='Esquema XY para conferência visual. A proximidade entre nós não define paredes ou comprimentos tributários. '
                       'As linhas só representam os troços que guardou manualmente.').pack(anchor='w',pady=(4,8))
        canvas=tk.Canvas(body,bg='#f8fbfd',highlightthickness=1,highlightbackground='#ccd6e0')
        canvas.pack(fill='both',expand=True)
        pts=[(float(self.coordinates[n]['x']),float(self.coordinates[n]['y']),n)
             for n in self.ids if n in self.coordinates and 'x' in self.coordinates[n] and 'y' in self.coordinates[n]]
        origin_x=((min(x for x,y,n in pts)+max(x for x,y,n in pts))/2) if pts else 0.
        origin_y=((min(y for x,y,n in pts)+max(y for x,y,n in pts))/2) if pts else 0.
        local=[(x-origin_x,y-origin_y,n) for x,y,n in pts]
        walls=[w for n,w in self.walls.items() if n in self.ids]
        xx=[x for x,y,n in local]+[p for w in walls for p in (w.x1,w.x2)]+[0]
        yy=[y for x,y,n in local]+[p for w in walls for p in (w.y1,w.y2)]+[0]
        def paint(_ev=None):
            canvas.delete('all');w=max(300,canvas.winfo_width());h=max(300,canvas.winfo_height())
            span=max(max(xx)-min(xx),max(yy)-min(yy),0.1)
            scale=min((w-90)/(max(xx)-min(xx)+0.1),(h-90)/(max(yy)-min(yy)+0.1))
            cx=(min(xx)+max(xx))/2;cy=(min(yy)+max(yy))/2
            def xy(x,y):return w/2+(x-cx)*scale,h/2-(y-cy)*scale
            for item in walls:
                a,b=xy(item.x1,item.y1),xy(item.x2,item.y2)
                canvas.create_line(*a,*b,fill='#0f766e',width=4)
                canvas.create_text((a[0]+b[0])/2,(a[1]+b[1])/2-12,
                                   text=item.source_id,fill='#065f46',font=('Segoe UI',9,'bold'))
            for x,y,n in local:
                a,b=xy(x,y);canvas.create_oval(a-4,b-4,a+4,b+4,fill='#0b5cad',outline='')
                canvas.create_text(a+6,b-9,text=n,anchor='w',fill='#1c3659',font=('Segoe UI',9))
            if not walls:
                canvas.create_text(w/2,h-26,text='Nenhum troço físico confirmado',fill='#9a3412')
        canvas.bind('<Configure>',paint)
        paint()
        ttk.Button(body,text='Fechar',command=dialog.destroy).pack(anchor='e',pady=(10,0))

    def _reuse_previous(self):
        # Só com ação deliberada; a correspondência não é inferida dos números.
        if len(self.previous_walls)!=len(self.ids):return
        mapped={}
        for id_,wall in zip(self.ids,self.previous_walls):
            mapped[id_]=extended.WallSegment(wall.x1,wall.y1,wall.x2,wall.y2,wall.thickness,id_)
        self.walls.update(mapped)
        self._render_walls()
        if self.ids:self.wtree.selection_set(self.ids[0]);self._load_wall()
        self.whelp.set('Reutilização por ordem efetuada. CONFIRME a correspondência entre cada ID e troço.')

    def _render_walls(self):
        if not hasattr(self,'wtree') or not self.wtree.winfo_exists():return
        self.wtree.delete(*self.wtree.get_children())
        mapped=sum(n in self.walls for n in self.ids)
        wallbox=getattr(self,'wallbox_status',None)
        if wallbox is not None:wallbox.set(f'{mapped}/{len(self.ids)} troços definidos')
        for id_ in self.ids:
            wall=self.walls.get(id_)
            detail=(f'{math.hypot(wall.x2-wall.x1,wall.y2-wall.y1):.2f} m / {wall.thickness:g} m' if wall else '—')
            self.wtree.insert('','end',iid=id_,values=(id_,'Definido' if wall else 'Em falta',detail))

    def _load_wall(self, _evt=None):
        sel=self.wtree.selection()
        if not sel:return
        id_=sel[0];wall=self.walls.get(id_)
        vals=(wall.x1,wall.y1,wall.x2,wall.y2,wall.thickness) if wall else ('','','','','')
        for key,value in zip(('x1','y1','x2','y2','t'),vals):self.wfields[key].set(str(value))
        self.whelp.set(f'Editar troço associado ao ID {id_}. Os IDs não são associados por ordem automaticamente.')

    def _save_wall(self):
        sel=self.wtree.selection()
        if not sel:
            messagebox.showwarning('Troço','Selecione um ID da tabela.',parent=self.window);return
        id_=sel[0]
        try:
            w=validate_wall_values(tuple(self.wfields[k].get() for k in ('x1','y1','x2','y2','t')),id_)
        except ValueError as exc:
            messagebox.showerror('Geometria inválida',str(exc),parent=self.window);return
        self.walls[id_]=w
        self._render_walls()
        self.wtree.selection_set(id_)
        self.whelp.set(f'ID {id_}: troço guardado. Continue com os restantes IDs.')
        self._refresh_preview()

    def _refresh_preview(self):
        if hasattr(self,'preview') and self.preview.winfo_exists():self.preview.destroy()
        self.preview=ttk.Label(self.area,style='Sub.TLabel',wraplength=860,
             text=f'{len(self.ids)} ID(s) · {len(self.catalog.all_cases)} combinações no ficheiro · '
                  f'{len(self.catalog.skipped)} identificadores excluídos. '
                  'Os casos ELS, sinais e posições das paredes devem ser confirmados pelo projetista.')
        self.preview.grid(row=3 if self.kind.get()=='core' else 4,column=0,sticky='w',pady=(10,0))
        if self.kind.get()=='strip':
            self.note.set('Um ID: carga uniforme × L. Vários IDs: os segmentos físicos são obrigatórios; '
                          'o cálculo deixa de usar a hipótese de carga uniforme.')

    def _forward(self):
        if self.stage==0:
            if self.group_zero_vertical:
                messagebox.showwarning('Reações verticais nulas',
                    'Todos os IDs desta fundação têm FZ = 0 em todas as combinações. '
                    'Reveja a tabela exportada antes de dimensionar a sapata.',parent=self.window)
                return
            if self.group_has_columns:
                messagebox.showwarning('Reações incompletas',
                    'Esta sapata corrida tem pilares. As reações lineares não incluem necessariamente '
                    'as ações concentradas; a importação para cálculo ficará bloqueada até existir '
                    'uma associação explícita de ambas as tabelas. Consulte a auditoria do projeto.',
                    parent=self.window)
                return
            if self.kind.get()=='strip' and not self.ids:
                messagebox.showwarning('Selecionar ID','Selecione pelo menos um ID.',parent=self.window);return
            if self.kind.get()=='core' and len(self.ids)<2:
                messagebox.showwarning('Selecionar IDs','Núcleo: selecione pelo menos dois IDs.',parent=self.window);return
            self._show(1);return
        try:
            out=compile_import(self.catalog,self.kind.get(),self.ids,self.els.get(),
                               self.compression.get(),self.invert.get(),self.els_kind.get(),
                               {n:self.walls[n] for n in self.ids if n in self.walls}
                               if self.kind.get()=='core' or len(self.ids)>1 else None)
            selected_group=self.foundation_choices.get(self.group_choice.get())
            if (selected_group is not None and out.kind==selected_group['kind']
                and set(out.ids)==set(str(n) for n in selected_group['nodes'])):
                out.foundation_name=str(selected_group['name'])
            self.on_apply(out)
        except Exception as exc:
            messagebox.showerror('Importação não aplicada',str(exc),parent=self.window)
            return
        self.window.destroy()

    def _back(self):self._show(0)
