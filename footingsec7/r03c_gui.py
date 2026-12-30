"""Optional R03C study interface. Separate solver process; no silent design approval."""
from datetime import datetime
from hashlib import sha256
from .data import VERSION
import json,os,queue,subprocess,sys,threading,webbrowser
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox


def _stop_tree(proc):
    """Only for the isolated process started by StudyWindow."""
    if proc.poll() is not None:
        return
    if os.name=='nt':
        tool=Path(os.environ['SystemRoot'])/'System32'/'taskkill.exe'
        result=subprocess.run([str(tool),'/PID',str(proc.pid),'/T','/F'],
            capture_output=True,timeout=5,creationflags=subprocess.CREATE_NO_WINDOW)
        if result.returncode and proc.poll() is None:
            raise OSError('O Windows não conseguiu terminar o grupo de cálculo.')
    else:
        import signal
        try:
            os.killpg(proc.pid,signal.SIGKILL)
        except ProcessLookupError:
            pass


def input_stamp(paths):
    """Identify both inputs and the destination, including in-place edits."""
    project,settings,destination=paths
    return (project,settings,destination,sha256(project.read_bytes()).digest(),
            sha256(settings.read_bytes()).digest())


class StudyWindow:
    def __init__(self,root,project_path=None):
        self.root=root;self.process=None;self.events=queue.Queue();self.cancelled=False;self.finished=None
        root.title('FootingsEC7 | Estudo R03C');root.geometry('940x600');root.minsize(720,460)
        self.values={k:tk.StringVar(root,value=v) for k,v in [('project',str(project_path or '')),('settings',''),('output','')]}
        self.status=tk.StringVar(root,value='Selecionar os ficheiros de entrada.')
        panel=ttk.Frame(root,padding=18);panel.pack(fill='both',expand=True);panel.columnconfigure(1,weight=1);panel.rowconfigure(7,weight=1)
        ttk.Label(panel,text=f'FootingsEC7 v{VERSION} | R03C',font=('Segoe UI',20,'bold')).grid(row=0,column=0,columnspan=3,sticky='w',pady=(0,8))
        ttk.Label(panel,text='Análise elástica, triagem resistente e memória de estudo. Não qualificado para execução.',wraplength=790).grid(row=1,column=0,columnspan=3,sticky='w',pady=(0,14))
        for row,key,label in [(2,'project','Projeto JSON'),(3,'settings','Configuração R03C JSON'),(4,'output','Nova pasta de resultados')]:
            ttk.Label(panel,text=label).grid(row=row,column=0,sticky='w',pady=5,padx=(0,10));ttk.Entry(panel,textvariable=self.values[key]).grid(row=row,column=1,sticky='ew',pady=5)
            ttk.Button(panel,text='Selecionar...',command=lambda k=key:self.choose(k)).grid(row=row,column=2,padx=(8,0),pady=5)
            if key=='settings':ttk.Button(panel,text='Criar / editar…',command=self.configure_study).grid(row=row,column=3,padx=(8,0),pady=5)
        bar=ttk.Frame(panel);bar.grid(row=5,column=0,columnspan=3,sticky='ew',pady=(14,8));self.run_button=ttk.Button(bar,text='Calcular e exportar',command=self.start);self.run_button.pack(side='left');self.cancel_button=ttk.Button(bar,text='Cancelar',command=self.cancel,state='disabled');self.cancel_button.pack(side='left',padx=8)
        ttk.Button(bar,text='Consultar resultados...',command=self.view_results).pack(side='right')
        self.review_button=ttk.Button(panel,text='Comparar malhas',command=lambda:self.start(review=True))
        self.review_button.grid(row=4,column=3,padx=(8,0))
        bar.grid_configure(columnspan=4)
        self.workers=tk.StringVar(root,value='JSON')
        ttk.Label(bar,text='Processos').pack(side='left',padx=(4,4))
        self.worker_box=ttk.Combobox(bar,textvariable=self.workers,width=6,state='readonly',
                                     values=('JSON','1','2','3','4'))
        self.worker_box.pack(side='left')
        self.progress=ttk.Progressbar(panel,mode='indeterminate');self.progress.grid(row=6,column=0,columnspan=4,sticky='ew',pady=6)
        self.log=tk.Text(panel,wrap='word',height=10,font=('Courier New',10),state='disabled');self.log.grid(row=7,column=0,columnspan=4,sticky='nsew')
        ttk.Label(panel,textvariable=self.status,wraplength=650).grid(row=8,column=0,columnspan=4,sticky='w',pady=8)
        files=ttk.Frame(panel);files.grid(row=9,column=0,columnspan=3,sticky='w');self.file_buttons=[]
        for title,name in [('Memória PDF','R03C_memoria_estudo.pdf'),('Síntese HTML','R03C_sintese.html'),('Resultados XLSX','R03C_resultados.xlsx'),('Resultados JSON','R03C_resultados.json')]:
            b=ttk.Button(files,text=title,state='disabled',command=lambda n=name:self.open_file(n));b.pack(side='left',padx=(0,6));self.file_buttons.append(b)
        self._stamp=None
        for variable in self.values.values():
            variable.trace_add('write',self._changed)
        root.bind('<FocusIn>',self._focus,add='+')
        root.protocol('WM_DELETE_WINDOW',self.close);root.bind('<Destroy>',self.destroyed,add='+')

    def _paths(self):
        return tuple(Path(self.values[k].get()).expanduser().resolve()
                     for k in ('project','settings','output'))

    def _changed(self,*_):
        if self.finished is not None:
            self.finished=None
            for b in self.file_buttons:
                b.configure(state='disabled')
            self.status.set('Dados alterados. Escolha uma nova pasta e repita o cálculo.')

    def _matches(self):
        try:
            return input_stamp(self._paths())==self._stamp
        except (OSError,ValueError,RuntimeError):
            return False

    def _focus(self,event):
        if event.widget is self.root and self.finished is not None and not self._matches():
            self._changed()

    def _current(self):
        if self.finished is not None and not self._matches():
            self._changed()
            return False
        return True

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

    def start(self,*,review=False):
        if self.process is not None:return
        try:
            p,s,o=self._paths()
            if not p.is_file() or not s.is_file() or p==s or (not review and o.exists()):raise ValueError('Selecionar dois JSON distintos e uma pasta de resultados que ainda não exista.')
            for f in (p,s):
                if not isinstance(json.loads(f.read_text(encoding='utf-8-sig')),dict):raise ValueError('O ficheiro JSON deve conter um objeto.')
            exe=Path(sys.executable)
            if exe.name.lower()=='pythonw.exe':exe=exe.with_name('python.exe')
            entry=Path(__file__).resolve().parents[1]/'FootingsEC7.py';self.cancelled=False
            if not review:
                self._stamp=input_stamp((p,s,o))
                self.finished=None
                self.output=o
            self.review=review
            if not review:
                for b in self.file_buttons:b.configure(state='disabled')
            workers=self.workers.get()
            flags=[] if workers=='JSON' else ['--workers',workers]
            args=['--review-grid'] if review else [str(o),'--progress',*flags]
            self.process=subprocess.Popen([str(exe),'-u','-s','-B',str(entry),'--r03c-study',str(p),str(s),*args],start_new_session=os.name!='nt',cwd=str(entry.parent),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace',env={**os.environ,'PYTHONIOENCODING':'utf-8'},creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        except Exception as exc:messagebox.showerror('Estudo R03C',str(exc),parent=self.root);return
        self.review_button.configure(state='disabled')
        self.worker_box.configure(state='disabled')
        self.run_button.configure(state='disabled');self.cancel_button.configure(state='normal');self.progress.start(12);self.status.set('Cálculo em curso.');self.append('Comparação de malhas' if review else 'Início do estudo R03C')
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
            self.review_button.configure(state='normal')
            self.worker_box.configure(state="readonly")
            self.progress.stop();self.process=None;self.run_button.configure(state='normal');self.cancel_button.configure(state='disabled')
            if self.cancelled:self.status.set('Estudo cancelado; resultados não qualificados.');continue
            if value!=0:self.status.set(f'Falha no estudo (código {value}). Consultar registo.');continue
            if self.review:
                self.status.set('Malhas comparadas. Consulte o registo. Configuração preservada.')
                continue
            required=('R03C_memoria_estudo.pdf','R03C_sintese.html','R03C_resultados.xlsx','R03C_resultados.json')
            try:
                r=json.loads((self.output/required[-1]).read_text(encoding='utf-8'));assert r.get('design_eligible') is False and all((self.output/f).is_file() for f in required)
            except Exception:self.status.set('Exportação incompleta ou inválida.');continue
            if not self._matches():
                self.status.set('Entradas ou destino alterados durante o cálculo. Repita o estudo numa nova pasta.')
                continue
            self.finished=self.output
            for b in self.file_buttons:b.configure(state='normal')
            self.status.set('Estudo exportado. Não constitui qualificação para execução.')
        if self.process is not None:self.root.after(100,self.poll)

    def stop_solver(self):
        try:
            _stop_tree(self.process)
        except (OSError,subprocess.SubprocessError) as exc:
            messagebox.showerror('Cancelar estudo',str(exc),parent=self.root)
            return False
        self.cancelled=True
        self.cancel_button.configure(state='disabled')
        self.status.set('A interromper o cálculo…')
        return True

    def cancel(self):
        if self.process is not None and messagebox.askyesno('Cancelar estudo','Interromper o cálculo? A pasta parcial, se existir, será conservada.',parent=self.root):
            if not self.stop_solver():return

    def close(self):
        if self.process is not None:
            if not messagebox.askyesno('Fechar estudo','Interromper o cálculo e fechar?',parent=self.root):return
            if not self.stop_solver():return
        self.root.destroy()

    def destroyed(self,event):
        if event.widget is self.root and self.process is not None:
            try:_stop_tree(self.process)
            except (OSError,subprocess.SubprocessError):pass

    def view_results(self):
        if not self._current():return
        from .r03c_results_gui import ResultsWindow,load_result
        try:
            p=self.finished/'R03C_resultados.json' if self.finished is not None else filedialog.askopenfilename(parent=self.root,title='Resultados R03C',filetypes=[('JSON','*.json')])
            if p:ResultsWindow(self.root,load_result(p))
        except Exception as exc:messagebox.showerror('Resultados R03C',str(exc),parent=self.root)

    def open_file(self,name):
        if self._current() and self.finished is not None:
            p=self.finished/name
            if p.is_file():webbrowser.open(p.as_uri())


def open_study_window(parent,project_path=None):
    return StudyWindow(tk.Toplevel(parent),project_path)


def main():
    root=tk.Tk();StudyWindow(root);root.mainloop();return 0
