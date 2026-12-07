"""FootingsEC7: módulo workspace (v1.14.0)."""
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
from functools import lru_cache
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple
from types import SimpleNamespace
import numpy as np
from .data import tk, ttk, filedialog, messagebox, simpledialog

from .data import ProjectData

REVISION_KEY = "_footings_workspace"


def read_project_workspace(path: str) -> Tuple[ProjectData, Dict[str, Any]]:
    with open(path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    if not isinstance(raw, dict):
        raise ValueError("O ficheiro de projeto deve conter um objeto JSON.")
    project = ProjectData.from_dict(raw)
    metadata = raw.get(REVISION_KEY, {})
    if not isinstance(metadata, dict):
        metadata = {}
    history = metadata.get("history", [])
    if not isinstance(history, list):
        history = []
    return project, {"revision": int(metadata.get("revision", 1)),
                     "saved_at": str(metadata.get("saved_at", "")),
                     "label": str(metadata.get("label", "Projeto inicial")),
                     "history": [v for v in history if isinstance(v, dict)]}


def write_project_revision(path: str, project: ProjectData, label: str = "",
                           carry_history: Optional[Dict[str, Any]] = None,
                           force_revision: bool = False) -> Dict[str, Any]:
    """Guarda o estado atual e conserva cada estado anterior (sem perda de dados)."""
    target = Path(path)
    if target.is_dir():
        raise IsADirectoryError(str(target))
    now = datetime.now().isoformat(timespec="seconds")
    if target.exists():
        old_project, old_meta = read_project_workspace(str(target))
    elif carry_history:
        old_project, old_meta = None, copy.deepcopy(carry_history)
    else:
        old_project, old_meta = None, {"revision": 0, "history": []}
    new_data = project.to_dict()
    prev_data = old_project.to_dict() if old_project else None
    history = list(old_meta.get("history", []))
    if prev_data == new_data and target.exists() and not force_revision:
        # Guardar duas vezes sem alterações não cria revisões artificiais;
        # "Guardar revisão" cria uma revisão mesmo sem alteração geométrica.
        return old_meta
    if old_project is not None:
        history.append({"revision": int(old_meta.get("revision", 1)),
                        "saved_at": old_meta.get("saved_at", ""),
                        "label": old_meta.get("label", "Revisão anterior"),
                        "node": str(old_project.reaction_table.selected_node),
                        "project": prev_data})
    next_revision = max([int(old_meta.get("revision", 0))] +
                        [int(row.get("revision", 0)) for row in history]) + 1
    meta = {"revision": next_revision, "saved_at": now,
            "label": label.strip() or f"Nó {project.reaction_table.selected_node or 'manual'} — atualização",
            "history": history}
    content = dict(new_data)
    content[REVISION_KEY] = meta
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".footingsec7_", suffix=".tmp", dir=str(target.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(content, f, ensure_ascii=False, indent=2, allow_nan=False)
            f.write("\n")
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp_name, target)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
    return meta

# -----------------------------------------------------------------------------
# GUI
# -----------------------------------------------------------------------------


# -----------------------------------------------------------------------------
# Vigas de equilíbrio: equilíbrio plano com viga sem apoio no terreno.
# Modelo preliminar: NÃO equivale a verificação estrutural EC2 completa.
# -----------------------------------------------------------------------------

