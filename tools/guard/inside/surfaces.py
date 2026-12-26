"""Deep interfaces: messy or generated code sits behind a door, and nothing outside reaches past it.

.guard/surfaces.json lists the modules: {"name", "inside": [globs], "door": [files], "why"}. Code outside a module may import
its door and nothing else inside; an empty door means nobody outside may import it at all. In Python, using another file's
_private name counts too, unless both files sit in the same module. Reach-ins that were there first are listed in .guard/surfaces-known.json, which may
only shrink.
"""
from __future__ import annotations

import ast
import posixpath
import re
from pathlib import Path, PurePosixPath

from . import functions, repo

JS_IMPORT = re.compile(r"""(?:\bfrom\s*|\bimport\s*\(\s*|\bimport\s+|\brequire\s*\(\s*)(['"])(\.{1,2}/[^'"]+)\1""")


def _python(rel: str, text: str, by_name: dict[str, list[str]]):
    """(file imported, name used or None). A bare `import x` may be any x.py in the repo."""
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return
    here, bound = PurePosixPath(rel).parent, {}

    def find(dotted: str, level: int = 0) -> str | None:
        tail = dotted.replace(".", "/")
        if level:
            up = here
            for _ in range(level - 1):
                up = up.parent
            options = [str(up / tail)] if tail else []
        else:
            options = by_name.get(PurePosixPath(tail).name, [])
            options = [o for o in options if o == tail or o.endswith("/" + tail)]
            beside = [o for o in options if PurePosixPath(o).parent == here]
            # several files share the name: the folder this file puts on sys.path says which; if it doesn't, don't guess
            options = beside or (options if len(options) == 1 else
                                 [o for o in options if re.search(rf"['\"/]{re.escape(PurePosixPath(o).parent.name)}['\"/]", text)])
            if len(options) != 1:
                return None
        return next((f"{o}.py" for o in options if o in by_name.get(PurePosixPath(o).name, ())), None)

    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for a in n.names:
                f = find(a.name)
                if f:
                    bound[a.asname or a.name.split(".")[0]] = f
                    yield f, None
        elif isinstance(n, ast.ImportFrom):
            f = find(n.module or "", n.level) if n.module else None
            for a in n.names:
                sub = find(f"{n.module}.{a.name}" if n.module else a.name, n.level)
                if sub:
                    bound[a.asname or a.name] = sub
                    yield sub, None
                elif f:
                    yield f, a.name
    for n in ast.walk(tree):
        if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id in bound:
            yield bound[n.value.id], n.attr


def _javascript(rel: str, text: str):
    for m in JS_IMPORT.finditer(text):
        yield posixpath.normpath(posixpath.join(posixpath.dirname(rel), m[2].split("?")[0])), None


def reach_ins(root: Path) -> set[str]:
    modules = repo.config(root, "surfaces", {"modules": []})["modules"]
    names = functions.files(root)
    by_name: dict[str, list[str]] = {}
    for n in names:
        if n.endswith(".py"):
            stem = n[:-3]
            by_name.setdefault(PurePosixPath(stem).name, []).append(stem)
    out = set()
    for rel in names:
        text = repo.text_now(root, rel) or ""
        used = _python(rel, text, by_name) if rel.endswith(".py") else _javascript(rel, text)
        for target, name in used:
            if target == rel:
                continue
            for m in modules:
                if (repo.matches(target, m["inside"]) and not repo.matches(target, m["door"])
                        and not repo.matches(rel, m["inside"] + m["door"] + m.get("tests", []))):
                    out.add(f"{rel} -> {target} (behind {m['name']})")
            together = any(repo.matches(target, m["inside"]) and repo.matches(rel, m["inside"]) for m in modules)
            if (name and name.startswith("_") and not name.startswith("__") and not together
                    and not PurePosixPath(rel).name.startswith("test_")):
                out.add(f"{rel} -> {target} {name} (private)")
    return out


def _known(root: Path) -> set[str]:
    return set(repo.config(root, "surfaces-known", []))


def new_reach_ins(root: Path) -> list[str]:
    return [f"reaches past an interface: {r}" for r in sorted(reach_ins(root) - _known(root))]


def report(root: Path) -> list[str]:
    now, known = reach_ins(root), _known(root)
    return ([f"new: {r}" for r in sorted(now - known)]
            + [f"gone, take it out of {repo.CONFIG}/surfaces-known.json: {r}" for r in sorted(known - now)])
