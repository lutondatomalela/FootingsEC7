"""Read-only result browser for R03C study exports. No calculation or approval.
All maps are maximum nodal envelopes on the named exported mesh set.
"""
import json
from pathlib import Path
import math
import tkinter as tk
from tkinter import ttk, font as tkfont
from shapely import from_wkt


FIELDS={
    'Implantação':(None,'m'),
    'Pressão ELS-CAR':('pressure_CAR_kPa','kPa'),
    'Pressão ELU':('pressure_ELU_kPa','kPa'),
    'Assentamento ELS-QP':('settlement_QP_mm','mm')
}
PALETTE=('#EAF1F5','#B4D3D7','#68ACB0','#367C96','#263B75','#8D3242')
STATUS={'screening_only':'Triagem longitudinal satisfeita',
        'not_demonstrated':'Triagem não demonstrada',
        'not_assessed_missing_cage':'Sem candidato de armadura',
        'not_assessed_missing_physical_load_patches':'Sem áreas de carga definidas'}


def load_result(path):
    d=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if d.get('design_eligible') is not False or d.get('da1_qualified') is not False:
        raise ValueError('Ficheiro não identificado como estudo R03C não qualificado.')
    from .r03c_memo import validate_maps
    validate_maps(d.get('visuals'))
    vis=d['visuals'];summary=d['summary']
    if not vis['pads'] or set(vis['pads'])!=set(summary['pads']):
        raise ValueError('Cobertura de fundações incompleta.')
    if set(vis['regions'])!=set(d['regions']):
        raise ValueError('Cobertura de regiões incompleta.')
    return d


def map_max(visuals,key):
    values=[float(v) for part in visuals['parts'] for v in part['fields'][key]]
    if not values or any(not math.isfinite(v) or v<0 for v in values):
        raise ValueError('Campo de mapa inválido.')
    return max(values)


def map_color(value,maximum):
    value=float(value)
    if not math.isfinite(value) or value<0 or not math.isfinite(maximum) or maximum<0 or value>maximum+1e-10:
        raise ValueError('Valor de mapa inválido.')
    return PALETTE[min(len(PALETTE)-1,int(value/max(maximum,1e-12)*len(PALETTE)))]


def governing_rows(data, region):
    """Reuse the report envelope. Older exports may lack the trace or the catalogue."""
    from .r03c_report_details import face_checks
    if not data.get('variant_catalogue') or not data.get('parameters'):
        return []
    checks = sorted(face_checks(data, region), key=lambda r: r['utilization'], reverse=True)
    return [(r['face'], r['check'], f"{100*r['utilization']:.2f} %", r['case'],
             r['tag'], r['mesh'], r['cut'], r['N'], r['M'], r['M_before'], r['M_shift'],
             r['V_shift'], r['B_width_m'], r['station_m'], r['lo_m'], r['hi_m'],
             r['offset_um'], r['value'], r['limit'], r['unit']) for r in checks]


def _fit_table(tree):
    """Measure each distinct visible string once, including translated headings."""
    if not isinstance(tree,tk.Misc):
        return
    style=ttk.Style(tree)
    def font(name, fallback):
        return tkfont.Font(root=tree,font=style.lookup(name,'font') or fallback)
    body=font('Treeview','TkDefaultFont')
    heading=font('Treeview.Heading','TkHeadingFont')
    cols=tree['columns']
    widths=[max(66,heading.measure(tree.heading(i,'text'))+22) for i in range(len(cols))]
    cache={}
    for iid in tree.get_children():
        for i,value in enumerate(tree.item(iid,'values')):
            if value not in cache:
                cache[value]=body.measure(value)+24
            widths[i]=max(widths[i],cache[value])
    for i,w in enumerate(widths):
        tree.column(i,width=w,minwidth=w,stretch=True)


class ResultsWindow:
    def __init__(self,parent,data):
        self.data=data;self.vis=data['visuals'];self.root=tk.Toplevel(parent)
        self.root.title('FootingsEC7 | Resultados R03C');self.root.geometry(f'{min(1080,max(760,self.root.winfo_screenwidth()-40))}x{min(700,max(500,self.root.winfo_screenheight()-96))}');self.root.minsize(760,500)
        base=ttk.Frame(self.root,padding=14);base.pack(fill='both',expand=True)
        ttk.Label(base,text=data.get('project_name') or 'Resultados R03C',font=('Segoe UI',18,'bold')).pack(anchor='w')
        ttk.Label(base,text='Estudo não qualificado para execução   ·   Malha do mapa: '+str(self.vis['mesh_label']),wraplength=730).pack(anchor='w',pady=(4,10))
        cards=ttk.Frame(base);cards.pack(fill='x',pady=(0,8))
        for i,(label,key) in enumerate(list(FIELDS.items())[1:]):
            k,unit=key;g=max((p[k] for p in data['summary']['pads'].values()),key=lambda r:r['value'])
            f=ttk.LabelFrame(cards,text=label,padding=8);f.grid(row=0,column=i,sticky='nsew',padx=(0,8));cards.columnconfigure(i,weight=1,uniform='indicators')
            ttk.Label(f,text=f"{g['value']:.2f} {unit}",font=('Segoe UI',16,'bold')).pack(anchor='w')
            ttk.Label(f,text=f"Limite {g.get('limit','—')} {unit}  ·  Caso {g.get('case','')}").pack(anchor='w')
        book=ttk.Notebook(base);book.pack(fill='both',expand=True)
        maps=ttk.Frame(book,padding=8);book.add(maps,text='Planta e mapas')
        line=ttk.Frame(maps);line.pack(fill='x');self.field=tk.StringVar(maps,value='Implantação')
        cb=ttk.Combobox(line,values=list(FIELDS),textvariable=self.field,state='readonly',width=28);cb.pack(side='left');cb.bind('<<ComboboxSelected>>',lambda _:self.redraw())
        self.legend=ttk.Label(line,text='');self.legend.pack(side='left',padx=12)
        self.canvas=tk.Canvas(maps,background='#FFFFFF',highlightthickness=1,highlightbackground='#CCD4D8')
        self.canvas.pack(fill='both',expand=True,pady=(8,0));self.canvas.bind('<Configure>',lambda _:self.redraw())
        self._table(book,'Fundações',('ID','B (m)','L (m)','h (m)','CAR (kPa)','ELU (kPa)','QP (mm)'),[(n,p['B'],p['L'],p['h'],*(data['summary']['pads'][n][k]['value'] for k,_ in list(FIELDS.values())[1:])) for n,p in self.vis['pads'].items()])
        regions=[]
        for n,r in data['regions'].items():
            util=max((x['utilization'] for x in r.get('governing_by_mesh',{}).values()),default=None)
            regions.append((n,r['parent'],r['h_m'],STATUS.get(r['status'],r['status']),r.get('selected') or '',f'{100*util:.2f} %' if util is not None else '—'))
        self._table(book,'Armaduras',('Região','Fundação','h (m)','Estado','Candidato','Util. máx.'),regions)
        self._checks(book)
        if data['summary'].get('beams'):
            self._beams(book)
        q=data['quantities'];self._table(book,'Medições',('Categoria','Escavação (m³)','Regularização (m³)','Betão (m³)','Cofragem (m²)'),[(n,*(q[k][j] for j in ('excavation_m3','blinding_m3','concrete_m3','formwork_m2'))) for k,n in [('pad','Sapatas'),('beam','Vigas'),('total','Total')]])
        scope=ttk.Frame(book,padding=12);book.add(scope,text='Âmbito')
        ttk.Label(scope,text=data['scope'],wraplength=680,justify='left').pack(anchor='w')
        for p in data['pending']:ttk.Label(scope,text='• '+p,wraplength=680).pack(anchor='w',pady=4)
        self.redraw()

    def _beams(self,book):
        from .r03c_beam_summary import overview,assessment,attempt_status
        summary=self.data['summary']
        checks=summary.get('beam_nm',{})
        frame=ttk.Frame(book,padding=8)
        book.add(frame,text='Vigas')
        frame.columnconfigure(0,weight=1)
        frame.rowconfigure(1,weight=3)
        frame.rowconfigure(4,weight=2)
        self.pending_beams=tk.BooleanVar(frame,value=False)
        header,*rows=overview(summary)
        self.beam_tree=tree=self._grid(frame,header,[],1)
        for i,width in enumerate((150,290,245,190,175,195,520)):
            tree.column(i,width=width,anchor='w')
        title=ttk.Label(frame,text='Pesquisa automática')
        title.grid(row=3,column=0,sticky='w',pady=6)
        self.attempt_tree=detail=self._grid(frame,('Tentativa','Disposição','Critérios não demonstrados','Observações'),[],4)
        for i,width in enumerate((85,265,215,650)):
            detail.column(i,width=width,anchor='w')
        def show(event=None):
            detail.delete(*detail.get_children())
            current=tree.selection()
            if not current:
                title.configure(text='Nenhuma viga corresponde ao filtro.' if self.pending_beams.get() else 'Sem vigas para apresentar')
                return
            name=rows[int(current[0])][0]
            search=checks.get(name,{}).get('search',{})
            attempts=search.get('attempts',[])
            text='1 tentativa registada' if len(attempts)==1 else f'{len(attempts)} tentativas registadas'
            title.configure(text=f'{name} | '+(text if attempts else 'Sem histórico de pesquisa conjunta'))
            for index,a in enumerate(attempts,1):
                notes=list(a.get('details',[]))
                if a.get('biaxial_skipped'):
                    notes.append('Flexão desviada omitida após rejeição em ELS')
                notes.append(attempt_status(checks[name],a))
                detail.insert('','end',values=(index,a['label'],', '.join(a['failures']),' / '.join(notes)))
            _fit_table(detail)
            detail.xview_moveto(0)
            detail.yview_moveto(0)
        def refresh():
            tree.delete(*tree.get_children())
            for i,row in enumerate(rows):
                if self.pending_beams.get() and assessment(checks.get(row[0]))=='sampled':
                    continue
                tree.insert('','end',iid=str(i),values=tuple('' if x is None else x for x in row))
            _fit_table(tree)
            if tree.get_children():
                tree.selection_set(tree.get_children()[0])
            show()
        tree.bind('<<TreeviewSelect>>',show)
        self.beam_filter=ttk.Checkbutton(frame,text='Só pendências e triagens sem verificação biaxial',
            variable=self.pending_beams,command=refresh)
        self.beam_filter.grid(row=0,column=0,sticky='w',pady=4)
        refresh()

    def _checks(self,book):
        frame=ttk.Frame(book,padding=8)
        book.add(frame,text='Verificações')
        frame.columnconfigure(0,weight=1)
        frame.rowconfigure(1,weight=1)
        line=ttk.Frame(frame)
        line.grid(row=0,column=0,sticky='ew',pady=(0,8))
        ttk.Label(line,text='Região').pack(side='left')
        names=list(self.data['regions'])
        self.region=ttk.Combobox(line,values=names,state='readonly',width=20)
        self.region.pack(side='left',padx=8)
        self.check_status=ttk.Label(line,wraplength=440)
        self.check_status.pack(side='left')
        columns=('Face','Verificação','Utilização','Caso','Variante','Malha','Secção',
                 'N (kN/m)','M (kNm/m)','M inicial (kNm/m)','ΔM (kNm/m)','V de ΔM (kN/m)',
                 'Largura B (m)','Posição (m)','Início (m)','Fim (m)','Desvio (µm)',
                 'Valor','Limite','Unidade')
        self.check_tree=self._grid(frame,columns,[],1)
        self.check_tree.column(1,width=210)
        self.region.bind('<<ComboboxSelected>>',self._refresh_checks)
        if names:
            self.region.current(0)
            self._refresh_checks()

    def _refresh_checks(self,event=None):
        tree=self.check_tree
        if tree.get_children():
            tree.delete(*tree.get_children())
        try:
            rows=governing_rows(self.data,self.region.get())
        except (ValueError,TypeError,KeyError,IndexError):
            self.check_status.configure(text='Dados de verificação inválidos ou incompletos.')
            return
        for row in rows:
            tree.insert('', 'end',values=tuple('—' if x is None else f'{x:.3f}' if isinstance(x,float) else x for x in row))
        _fit_table(tree)
        tree.xview_moveto(0)
        tree.yview_moveto(0)
        self.check_status.configure(text=(f'{len(rows)} verificações longitudinais por utilização decrescente'
                                          if rows else 'Sem verificações longitudinais disponíveis nesta região.'))

    def _table(self,book,title,columns,rows):
        f=ttk.Frame(book,padding=8);book.add(f,text=title);f.rowconfigure(0,weight=1);f.columnconfigure(0,weight=1)
        return self._grid(f,columns,rows,0)

    def _grid(self,f,columns,rows,grid_row):
        tree=ttk.Treeview(f,columns=tuple(range(len(columns))),show='headings',selectmode='browse')
        for i,n in enumerate(columns):tree.heading(i,text=n);tree.column(i,width=max(92,len(n)*8),stretch=True,anchor='w' if i==0 else 'center')
        for row in rows:tree.insert('', 'end',values=tuple('' if x is None else f'{x:.3f}' if isinstance(x,float) else x for x in row))
        _fit_table(tree)
        sy=ttk.Scrollbar(f,orient='vertical',command=tree.yview);sx=ttk.Scrollbar(f,orient='horizontal',command=tree.xview);tree.configure(yscrollcommand=sy.set,xscrollcommand=sx.set)
        tree.grid(row=grid_row,column=0,sticky='nsew');sy.grid(row=grid_row,column=1,sticky='ns');sx.grid(row=grid_row+1,column=0,sticky='ew')
        return tree

    def redraw(self):
        c=self.canvas;c.delete('all')
        width,height=max(c.winfo_width(),120),max(c.winfo_height(),120)
        pads={n:from_wkt(p['polygon_wkt']) for n,p in self.vis['pads'].items()};beams={n:from_wkt(p['polygon_wkt']) for n,p in self.vis['beams'].items()}
        gs=[*pads.values(),*beams.values()];bounds=[g.bounds for g in gs]
        x0=min(b[0] for b in bounds);y0=min(b[1] for b in bounds);x1=max(b[2] for b in bounds);y1=max(b[3] for b in bounds)
        scale=min((width-36)/max(x1-x0,1e-8),(height-64)/max(y1-y0,1e-8))
        ox=(width-(x1-x0)*scale)/2;oy=12+(height-64-(y1-y0)*scale)/2
        def pt(x,y):return ox+(x-x0)*scale,oy+(y1-y)*scale
        def poly(g,fill,outline,sw=1):
            if g.is_empty:return
            if g.geom_type!='Polygon':
                for p in g.geoms:poly(p,fill,outline,sw)
                return
            c.create_polygon(*[v for x,y in g.exterior.coords for v in pt(x,y)],fill=fill,outline=outline,width=sw)
        key,unit=FIELDS[self.field.get()]
        if key:
            vmax=map_max(self.vis,key)
            for part in self.vis['parts']:
                for face,value in zip(part['faces'],part['fields'][key]):
                    col=map_color(value,vmax);c.create_polygon(*[v for i in face for v in pt(*part['xy'][i])],fill=col,outline=col,width=.4)
            self.legend.configure(text=f'Máx. {vmax:.2f} {unit}  ·  Envolvente nodal, escala relativa')
            for i,col in enumerate(PALETTE):
                x=18+i*(width-36)/len(PALETTE);c.create_rectangle(x,height-34,x+(width-36)/len(PALETTE),height-24,fill=col,outline='')
            c.create_text(18,height-12,text='0',anchor='w');c.create_text(width-18,height-12,text=f'{vmax:.2f} {unit}',anchor='e')
        else:
            for g in pads.values():poly(g,'#E6EDF1','#253B4A')
            self.legend.configure(text='Planta física | contornos das vigas e fundações')
        for g in beams.values():poly(g,'','#8295A1')
        for g in pads.values():poly(g,'','#253B4A')
        for rows in self.vis['patches'].values():
            for w in rows:poly(from_wkt(w),'#78848B' if not key else '','#344754')
        used=[]
        for name,w in self.vis['regions'].items():
            q=from_wkt(w).representative_point();x,y=pt(q.x,q.y)
            if any(abs(x-i)<max(30,len(name)*5) and abs(y-j)<12 for i,j in used):continue
            used.append((x,y))
            label=c.create_text(x,y,text=name,fill='#172D3B',font=('Segoe UI',9,'bold'))
            if key:
                a,b,d,e=c.bbox(label)
                bg=c.create_rectangle(a-3,b-1,d+3,e+1,fill='#FFFFFF',outline='')
                c.tag_lower(bg,label)
