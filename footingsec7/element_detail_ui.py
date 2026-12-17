"""Table view for the selected physical element; no solver or new evidence."""
from tkinter import ttk
import tkinter as tk
import unicodedata
from .element_report import _str


def _search_key(value):
    return ''.join(c for c in unicodedata.normalize('NFKD', _str(value).casefold()) if not unicodedata.combining(c))


def filter_rows(rows, query):
    """View-only search; preserve order and original row objects.

    Terms must all occur in the same row, possibly in different cells. No
    mutation of the calculation or report scope, including rejected cases.
    """
    terms=_search_key(query).split()
    if not terms:return rows
    result=[]
    for row in rows:
        text=' '.join(_search_key(v) for v in row)
        if all(term in text for term in terms):result.append(row)
    return result


class ElementDetailWindow:
    PAGE_SIZE=250

    def __init__(self,parent,name,result_status,sections):
        self.sections=list(sections)
        self.page=0
        self.filtered_rows=None
        self.window=win=tk.Toplevel(parent)
        win.title('Resultados — '+name);win.geometry('1050x650');win.minsize(650,350);win.transient(parent)
        wrap=ttk.Frame(win,padding=10);wrap.pack(fill='both',expand=True)
        ttk.Label(wrap,text=name+' · Estado global: '+result_status,style='Title.TLabel').pack(anchor='w')
        ttk.Label(wrap,text='Resultados da análise existente. As comparações não equivalem a aprovação independente.',wraplength=620,style='Sub.TLabel').pack(anchor='w',pady=(3,8))
        nav=ttk.Frame(wrap);nav.pack(fill='x',pady=(0,8))
        ttk.Label(nav,text='Secção').pack(side='left')
        self.select=ttk.Combobox(nav,state='readonly',values=[label for label,_,_ in self.sections]);self.select.pack(side='left',fill='x',expand=True,padx=6)
        self.select.bind('<<ComboboxSelected>>',self._choose)
        search=ttk.Frame(wrap);search.pack(fill='x',pady=(0,8))
        ttk.Label(search,text='Filtrar nesta secção').pack(side='left')
        self.query=tk.StringVar(master=win)
        entry=ttk.Entry(search,textvariable=self.query);entry.pack(side='left',fill='x',expand=True,padx=6)
        entry.bind('<Return>',self._apply_filter);entry.bind('<Escape>',self._clear_filter)
        ttk.Button(search,text='Filtrar',command=self._apply_filter).pack(side='left')
        ttk.Button(search,text='Limpar',command=self._clear_filter).pack(side='left',padx=(4,0))
        table=ttk.Frame(wrap);table.pack(fill='both',expand=True)
        self.tree=tree=ttk.Treeview(table,show='headings',selectmode='browse')
        y=ttk.Scrollbar(table,orient='vertical',command=tree.yview);x=ttk.Scrollbar(table,orient='horizontal',command=tree.xview)
        tree.configure(yscrollcommand=y.set,xscrollcommand=x.set)
        tree.grid(row=0,column=0,sticky='nsew');y.grid(row=0,column=1,sticky='ns');x.grid(row=1,column=0,sticky='ew');table.rowconfigure(0,weight=1);table.columnconfigure(0,weight=1)
        bar=ttk.Frame(wrap);bar.pack(fill='x',pady=(8,0))
        self.prev=ttk.Button(bar,text='Anterior',command=lambda:self._move(-1));self.prev.pack(side='left')
        self.next=ttk.Button(bar,text='Seguinte',command=lambda:self._move(1));self.next.pack(side='left',padx=4)
        self.count=tk.StringVar(master=win);ttk.Label(bar,textvariable=self.count).pack(side='left',padx=6)
        ttk.Button(bar,text='Fechar',command=win.destroy).pack(side='right')
        if self.sections:self.select.current(0);self._render()
        else:self.prev.configure(state='disabled');self.next.configure(state='disabled');self.count.set('Sem resultados.')

    def _choose(self,event=None):
        self._clear_filter()

    def _apply_filter(self,event=None):
        index=self.select.current()
        if index<0:return
        self.filtered_rows=filter_rows(self.sections[index][2],self.query.get())
        self.page=0;self._render()

    def _clear_filter(self,event=None):
        self.query.set('');self.filtered_rows=None
        self.page=0;self._render()

    def _move(self,step):
        self.page+=step;self._render()

    def _render(self):
        index=self.select.current()
        if index<0:return
        _,headers,original=self.sections[index]
        rows=original if self.filtered_rows is None else self.filtered_rows
        total=len(rows);last=max(0,(total-1)//self.PAGE_SIZE);self.page=max(0,min(self.page,last))
        start=self.page*self.PAGE_SIZE;stop=min(total,start+self.PAGE_SIZE)
        tree=self.tree;tree.delete(*tree.get_children());columns=tuple(f'c{i}' for i in range(len(headers)));tree.configure(columns=columns)
        subset=rows[start:stop]
        for i,(col,label) in enumerate(zip(columns,headers)):
            lengths=[len(str(label)),*[len(_str(row[i])) for row in subset if len(row)>i]]
            width=min(600,max(92,max(lengths)*7+15));tree.heading(col,text=label);tree.column(col,width=width,minwidth=60,stretch=False)
        for row in subset:tree.insert('','end',values=tuple(_str(v) for v in row))
        tree.xview_moveto(0);tree.yview_moveto(0)
        self.prev.configure(state='normal' if self.page else 'disabled');self.next.configure(state='normal' if self.page<last else 'disabled')
        if self.filtered_rows is not None:
            self.count.set((f'{start+1}–{stop} de {total} resultados ({len(original)} linhas no total)' if total else f'Sem correspondências ({len(original)} linhas no total).'))
        else:
            self.count.set(f'{start+1}–{stop} de {total} linhas' if total else 'Sem dados nesta secção.')
