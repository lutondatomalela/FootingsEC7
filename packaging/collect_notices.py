"""Collect exact build dependency metadata and shipped license texts for review."""
from pathlib import Path
import importlib.metadata as md
import sys
import shutil
import json

root = Path(sys.argv[1]) / 'third_party_notices'
root.mkdir(exist_ok=True)
inventory = []
for dist in sorted(md.distributions(), key=lambda d: d.metadata.get('Name','').lower()):
    name = dist.metadata.get('Name','')
    if not name: continue
    if name.lower().startswith('opensees'):
        raise RuntimeError('OpenSeesPy unexpectedly present in build environment')
    folder = root / (name+'-'+dist.version)
    folder.mkdir(exist_ok=True)
    copied = []
    for f in dist.files or []:
        parts = f.parts
        if not parts or any(x in ('.','..') for x in parts): continue
        if not (any(x.lower()=='licenses' for x in parts) or f.name.lower().startswith(('license','licence','copying','notice','copyright')) or f.name == 'METADATA'):
            continue
        source = Path(dist.locate_file(f))
        if not source.is_file(): continue
        dest = folder.joinpath(*parts)
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(source,dest)
        copied.append(str(f))
    inventory.append(dict(name=name,version=dist.version,license=dist.metadata.get('License-Expression') or dist.metadata.get('License'),files=copied,project_urls=dist.metadata.get_all('Project-URL') or []))
for candidate in (Path(sys.base_prefix)/'LICENSE.txt',Path(sys.base_prefix)/'LICENSE'):
    if candidate.is_file():
        shutil.copy2(candidate,root/'Python-LICENSE.txt')
        break
for candidate in (Path(sys.base_prefix)/'tcl').glob('*/license.terms'):
    dest=root/('TclTk-'+candidate.parent.name+'-license.terms')
    shutil.copy2(candidate,dest)
(root/'build-inventory.json').write_text(json.dumps(inventory,ensure_ascii=False,indent=2),encoding='utf-8')
