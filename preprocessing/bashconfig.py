"""Lecture des affectations simples de config.sh depuis Python.

Évite de dupliquer les paramètres entre les scripts bash et les scripts Python.
Ne gère que les affectations littérales VAR=valeur, ce qui suffit ici.
"""

import re
from pathlib import Path

_ASSIGN = re.compile(r"^\s*([A-Z_][A-Z0-9_]*)=(.*)$")


def load(path):
    cfg = {}
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].rstrip()
        m = _ASSIGN.match(line)
        if m:
            cfg[m.group(1)] = m.group(2).strip().strip("\"'")
    return cfg


def resolve_path(value, project_root):
    return Path(str(value)
                .replace("${PROJECT_ROOT}", str(project_root))
                .replace("$PROJECT_ROOT", str(project_root)))
