"""Optional R03C study interface. Separate solver process; no silent design approval."""
from datetime import datetime
import json,os,queue,subprocess,sys,threading,webbrowser
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox


class StudyWindow:
    def __init__(self,root,project_path=None):
        self.root=root;self.process=None;self.events=queue.Queue();self.cancelled=False;self.finished=None
        root.title('FootingsEC7 | Estudo R03C');root.geometry('940x600');root.minsize(720,460)
        self.values={k:tk.StringVar(root,value=v) for k,v in [('project',str(project_path or '')),('settings',''),('output','')]}
        self.status=tk.StringVar(root,value='Selecionar os ficheiros de entrada.')
        panel=ttk.Frame(root,padding=18);panel.pack(fill='both',expand=True);panel.columnconfigure(1,weight=1);panel.rowconfigure(7,weight=1)
        ttk.Label(panel,text='FootingsEC7 v3.0.1 | R03C',font=('Segoe UI',20,'bold')).grid(row=0,column=0,columnspan=3,sticky='w',pady=(0,8))
        ttk.Label(panel,text='Análise elástica, triagem resistente e memória de estudo. Não qualificado para execução.',wraplength=790).grid(row=1,column=0,columnspan=3,sticky='w',pady=(0,14))
        for row,key,label in [(2,'project','Projeto JSON'),(3,'settings','Configuração R03C JSON'),(4,'output','Nova pasta de resultados')]:
            ttk.Label(panel,text=label).grid(row=row,column=0,sticky='w',pady=5,padx=(0,10));ttk.Entry(panel,textvariable=self.values[key]).grid(row=row,column=1,sticky='ew',pady=5)
            ttk.Button(panel,text='Selecionar...',command=lambda k=key:self.choose(k)).grid(row=row,column=2,padx=(8,0),pady=5)
            if key=='settings':ttk.Button(panel,text='Criar / editar…',command=self.configure_study).grid(row=row,column=3,padx=(8,0),pady=5)
        bar=ttk.Frame(panel);bar.grid(row=5,column=0,columnspan=3,sticky='ew',pady=(14,8));self.run_button=ttk.Button(bar,text='Calcular e exportar',command=self.start);self.run_button.pack(side='left');self.cancel_button=ttk.Button(bar,text='Cancelar',command=self.cancel,state='disabled');self.cancel_button.pack(side='left',padx=8)
        ttk.Button(bar,text='Consultar resultados...',command=self.view_results).pack(side='right')
        self.progress=ttk.Progressbar(panel,mode='indeterminate');self.progress.grid(row=6,column=0,columnspan=3,sticky='ew',pady=6)
        self.log=tk.Text(panel,wrap='word',height=10,font=('Courier New',10),state='disabled');self.log.grid(row=7,column=0,columnspan=3,sticky='nsew')
        ttk.Label(panel,textvariable=self.status,wraplength=790).grid(row=8,column=0,columnspan=3,sticky='w',pady=8)
        files=ttk.Frame(panel);files.grid(row=9,column=0,columnspan=3,sticky='w');self.file_buttons=[]
        for title,name in [('Memória PDF','R03C_memoria_estudo.pdf'),('Síntese HTML','R03C_sintese.html'),('Resultados XLSX','R03C_resultados.xlsx'),('Resultados JSON','R03C_resultados.json')]:
            b=ttk.Button(files,text=title,state='disabled',command=lambda n=name:self.open_file(n));b.pack(side='left',padx=(0,6));self.file_buttons.append(b)
        root.protocol('WM_DELETE_WINDOW',self.close);root.bind('<Destroy>',self.destroyed,add='+')

    def choose(self,key):
        if key=='output':
            d=filedialog.askdirectory(parent=self.root,title='Pasta pai para o novo estudo')
            if d:self.values[key].set(str(Path(d)/datetime.now().strftime('R03C_%Y%m%d_%H%M%S')))
        else:
            p=filedialog.askopenfilename(parent=self.root,filetypes=[('JSON','*.json'),('Todos','*.*')]);
            if p:self.values[key].set(p)

    def configure_study(self):
        from .r03c_config_gui import ConfigWindow
        if self.process is not None:return
        try:
            p=Path(self.values['project'].get());project=json.loads(p.read_text(encoding='utf-8-sig'))
            initial=None
            if self.values['settings'].get():initial=json.loads(Path(self.values['settings'].get()).read_text(encoding='utf-8-sig'))
            ConfigWindow(self.root,project,initial,lambda path:self.values['settings'].set(path),project_path=p)
        except Exception as exc:messagebox.showerror('Configuração R03C',str(exc),parent=self.root)

    def append(self,line):
        self.log.configure(state='normal');self.log.insert('end',line+'\n');self.log.see('end');self.log.configure(state='disabled')

    def start(self):
        if self.process is not None:return
        try:
            p,s,o=[Path(self.values[k].get()).expanduser().resolve() for k in ('project','settings','output')]
            if not p.is_file() or not s.is_file() or p==s or o.exists():raise ValueError('Selecionar dois JSON distintos e uma pasta de resultados que ainda não exista.')
            for f in (p,s):
                if not isinstance(json.loads(f.read_text(encoding='utf-8-sig')),dict):raise ValueError('O ficheiro JSON deve conter um objeto.')
            exe=Path(sys.executable)
            if exe.name.lower()=='pythonw.exe':exe=exe.with_name('python.exe')
            entry=Path(__file__).resolve().parents[1]/'FootingsEC7.py';self.cancelled=False;self.finished=None;self.output=o
            for b in self.file_buttons:b.configure(state='disabled')
            self.process=subprocess.Popen([str(exe),'-u','-s','-B',str(entry),'--r03c-study',str(p),str(s),str(o),'--progress'],cwd=str(entry.parent),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace',env={**os.environ,'PYTHONIOENCODING':'utf-8'},creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        except Exception as exc:messagebox.showerror('Estudo R03C',str(exc),parent=self.root);return
        self.run_button.configure(state='disabled');self.cancel_button.configure(state='normal');self.progress.start(12);self.status.set('Cálculo em curso.');self.append('Início do estudo R03C')
        proc=self.process
        def reader():
            for line in proc.stdout:self.events.put(('line',line.rstrip()))
            self.events.put(('done',proc.wait()))
        threading.Thread(target=reader,daemon=True).start();self.root.after(100,self.poll)

    def poll(self):
        while True:
            try:kind,value=self.events.get_nowait()
            except queue.Empty:break
            if kind=='line':self.append(value);self.status.set(value[:200]);continue
            self.progress.stop();self.process=None;self.run_button.configure(state='normal');self.cancel_button.configure(state='disabled')
            if self.cancelled:self.status.set('Estudo cancelado; resultados não qualificados.');continue
            if value!=0:self.status.set(f'Falha no estudo (código {value}). Consultar registo.');continue
            required=('R03C_memoria_estudo.pdf','R03C_sintese.html','R03C_resultados.xlsx','R03C_resultados.json')
            try:
                r=json.loads((self.output/required[-1]).read_text(encoding='utf-8'));assert r.get('design_eligible') is False and all((self.output/f).is_file() for f in required)
            except Exception:self.status.set('Exportação incompleta ou inválida.');continue
            self.finished=self.output
            for b in self.file_buttons:b.configure(state='normal')
            self.status.set('Estudo exportado. Não constitui qualificação para execução.')
        if self.process is not None:self.root.after(100,self.poll)

    def cancel(self):
        if self.process is not None and messagebox.askyesno('Cancelar estudo','Interromper o cálculo? A pasta parcial, se existir, será conservada.',parent=self.root):
            self.cancelled=True;self.process.terminate()

    def close(self):
        if self.process is not None:
            if not messagebox.askyesno('Fechar estudo','Interromper o cálculo e fechar?',parent=self.root):return
            self.cancelled=True;self.process.terminate()
        self.root.destroy()

    def destroyed(self,event):
        if event.widget is self.root and self.process is not None:
            try:self.process.terminate()
            except OSError:pass

    def view_results(self):
        from .r03c_results_gui import ResultsWindow,load_result
        try:
            p=self.finished/'R03C_resultados.json' if self.finished is not None else filedialog.askopenfilename(parent=self.root,title='Resultados R03C',filetypes=[('JSON','*.json')])
            if p:ResultsWindow(self.root,load_result(p))
        except Exception as exc:messagebox.showerror('Resultados R03C',str(exc),parent=self.root)

    def open_file(self,name):
        if self.finished is not None:
            p=self.finished/name
            if p.is_file():webbrowser.open(p.as_uri())


def open_study_window(parent,project_path=None):
    return StudyWindow(tk.Toplevel(parent),project_path)


def main():
    root=tk.Tk();StudyWindow(root);root.mainloop();return 0
