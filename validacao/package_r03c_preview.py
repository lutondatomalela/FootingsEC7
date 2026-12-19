"""Build the R03C Windows distribution, without engine/dependency binaries.
Allowlist runtime code/assets only, never archive project directories or tests.
"""
import argparse,hashlib,json,re
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED

ROOT_FILES=('FootingsEC7.py','FootingsEC7.exe','Launcher.cs','Compilar_Launcher_Windows.ps1',
            'Instalar_FootingsEC7_Windows.bat','Instalar_OpenSeesPy_Windows.bat',
            'Iniciar_FootingsEC7_Windows.bat','Iniciar_R03C_Windows.bat',
            'Diagnosticar_OpenSeesPy_Windows.bat','Validar_Windows.ps1','install_public.ps1',
            'requirements-windows-public.lock','opensees-windows-lock.txt','README_R03C.txt','MANUAL_R03C.md','CHANGELOG.md')
EXAMPLES=('synthetic-project.json','synthetic-settings.json')
AUDIT=('validacao/qualify_windows.py',)


def collect(source):
    source=Path(source).resolve()
    files={}
    def add(rel,arc=None):
        p=source/rel
        if not p.is_file() or p.is_symlink() or not p.resolve().is_relative_to(source):
            raise ValueError('Missing or unsafe runtime file: '+str(rel))
        files[arc or str(rel).replace('\\','/')]=p.read_bytes()
    for r in ROOT_FILES+AUDIT:add(r)
    if not files['FootingsEC7.exe'].startswith(b'MZ'):raise ValueError('Native launcher missing')
    for p in sorted((source/'footingsec7').rglob('*')):
        if p.is_file() and p.suffix.lower() in ('.py','.ico','.png') and not any(part.startswith('.') or part=='__pycache__' for part in p.relative_to(source).parts):
            add(p.relative_to(source))
    for module in ('r03c_study.py','r03c_gui.py','r03c_memo.py','r03c_results_gui.py','r03c_project.py','r03c_contact.py'):
        if 'footingsec7/'+module not in files:raise ValueError('R03C runtime incomplete: '+module)
    for r in EXAMPLES:add(r,'examples/'+r)
    p=json.loads(files['examples/synthetic-project.json'].decode('utf-8-sig'))
    if p.get('project_name')!='Synthetic R03C' or len(p.get('foundation_registry',[]))!=1:
        raise ValueError('Only the synthetic regression example may be included')
    return files


def build_version(files):
    """Read the staged source, even if the build tool runs outside that tree."""
    versions=re.findall(r'^VERSION = "([0-9]+[.][0-9]+[.][0-9]+(?:-rc[0-9]+)?)"\s*$',
                        files['footingsec7/data.py'].decode('utf-8-sig'),re.M)
    if len(versions)!=1:
        raise ValueError('Missing or ambiguous source version')
    version=versions[0]
    for path in ('Launcher.cs','install_public.ps1','Iniciar_FootingsEC7_Windows.bat'):
        markers=re.findall(r'FootingsEC7 (\S+) base runtime ready',files[path].decode('utf-8-sig'))
        if markers!=[version]:
            raise ValueError('Runtime version mismatch in '+path)
    # The .NET Framework launcher embeds its readiness string as a UTF-16 literal.
    marker=f'FootingsEC7 {version} base runtime ready'.encode('utf-16le')
    if marker not in files['FootingsEC7.exe']:
        raise ValueError('Runtime version mismatch in FootingsEC7.exe')
    for path in ('README_R03C.txt','MANUAL_R03C.md'):
        if 'v'+version not in files[path].decode('utf-8-sig').splitlines()[0].split():
            raise ValueError('Documentation version mismatch in '+path)
    return version


def package(source,dest,commit):
    dest=Path(dest)
    if dest.exists():raise FileExistsError(dest)
    if len(commit)!=40 or any(c not in '0123456789abcdef' for c in commit):raise ValueError('Commit SHA required')
    files=collect(source)
    version=build_version(files)
    channel='R03C_V'+version.upper().replace('.','_').replace('-','_')
    files['BUILD.json']=json.dumps(dict(commit=commit,channel=channel,design_eligible=False,program_version=version,standalone=False,external_motor=True),indent=2).encode('utf-8')
    manifest=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in sorted(files.items()))
    files['SHA256SUMS.txt']=manifest.encode('utf-8')
    dest.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(dest,'x',ZIP_DEFLATED,compresslevel=9) as z:
        for k,v in sorted(files.items()):z.writestr(k,v)
    verify(dest)
    return dict(archive=dest.name,files=len(files),sha256=hashlib.sha256(dest.read_bytes()).hexdigest())


def verify(path):
    with ZipFile(path) as z:
        if z.testzip() is not None:raise ValueError('Corrupt archive')
        names=z.namelist()
        if len(set(names))!=len(names) or any(Path(n).is_absolute() or '..' in Path(n).parts or '\\' in n for n in names):raise ValueError('Unsafe archive names')
        entries=[l.split('  ',1) for l in z.read('SHA256SUMS.txt').decode().splitlines()]
        if {n for _,n in entries}!=set(names)-{'SHA256SUMS.txt'} or len(entries)!=len(names)-1:raise ValueError('Manifest coverage mismatch')
        for digest,n in entries:
            if hashlib.sha256(z.read(n)).hexdigest()!=digest:raise ValueError('Manifest mismatch: '+n)
        if any(n.lower().endswith(('.dll','.pyd','.whl','.npz','.csv','.xlsx','.pdf')) or n.startswith(('tests/','.venv/')) for n in names):raise ValueError('Unexpected data or dependency binary')
    return True


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--commit',required=True);a=p.parse_args()
    print(json.dumps(package(a.source,a.output,a.commit),indent=2))

if __name__=='__main__':main()
