"""Duplicate functions: every function becomes one vector, and a new one is looked up against all the others.

The vector is of the function with its own names, numbers and strings taken out, so a copy with new names lands in the same
place. The index offers the nearest few; a token by token comparison then decides, which keeps false alarms down.

.guard/dupes.json: {"leave_out": [globs], "accepted": [{"a": "file name", "b": "file name", "why"}]}. The index is kept in
the clone's .git folder and only files that changed are read again.
"""
from __future__ import annotations

import difflib
import os
import pickle
from dataclasses import dataclass
from pathlib import Path

from . import embed, functions, repo
from .embed import NotReady
from .functions import Function

AT_LEAST = 40   # tokens; smaller functions are alike by nature
NEAREST = 10
ALIKE = 0.8     # share of the token sequence in common
VERSION = 1     # of the index; bump when shape() or the model changes


@dataclass(frozen=True)
class Duplicate:
    new: Function
    old: Function
    alike: float

    def __str__(self):
        return f"{self.new} is {self.alike:.0%} the same as {self.old}"


def shape(f: Function) -> list[str]:
    """The function's tokens with its names numbered in order of appearance, and numbers and strings blanked."""
    names, out, todo = {}, [], [functions.tree(f.file, f.code)]
    while todo:
        n = todo.pop()
        if n.type in ("string", "template_string"):
            out.append("S")
        elif n.children:
            todo.extend(reversed(n.children))
        elif n.type == "identifier":
            out.append(f"v{names.setdefault(n.text, len(names))}")
        elif n.type in ("integer", "float", "number"):
            out.append("N")
        else:
            out.append(n.text.decode("utf-8", "replace"))
    return out


class Index:
    """Every function in the working tree, with its shape and vector."""

    def __init__(self, root: Path):
        import numpy as np
        store = repo.git(root, "rev-parse", "--path-format=absolute", "--git-path", "guard-index.pickle")
        path = Path(store.strip())
        try:
            version, files = pickle.loads(path.read_bytes())  # our own file, inside .git
            files = files if version == VERSION else {}
        except (OSError, ValueError, EOFError, pickle.UnpicklingError):
            files = {}
        leave_out = repo.config(root, "dupes", {}).get("leave_out", [])
        now, stale = {}, []
        for rel in functions.files(root, leave_out=leave_out):
            s = (root / rel).stat()
            stamp = (s.st_size, s.st_mtime_ns)
            if rel in files and files[rel][0] == stamp:
                now[rel] = files[rel]
            else:
                found = functions.of_text(rel, repo.text_now(root, rel) or "", AT_LEAST)
                stale.append((rel, stamp, found, [shape(f) for f in found]))
        rows = embed.vectors([" ".join(s) for *_, shapes in stale for s in shapes])
        at = 0
        for rel, stamp, found, shapes in stale:
            now[rel] = (stamp, found, shapes, rows[at:at + len(found)])
            at += len(found)
        if stale or len(now) != len(files):
            part = path.with_suffix(f".{os.getpid()}")
            part.write_bytes(pickle.dumps((VERSION, now)))
            part.replace(path)
        self.functions = [f for v in now.values() for f in v[1]]
        self.shapes = [s for v in now.values() for s in v[2]]
        self.vectors = np.concatenate([v[3] for v in now.values()]) if now else rows

    def closest(self, i: int) -> Duplicate | None:
        """The best real match for function i, or None."""
        import numpy as np
        me, best = self.functions[i], None
        near, taken = np.argsort(-(self.vectors @ self.vectors[i])), 0
        for j in near:
            other = self.functions[j]
            if j == i or me.holds(other) or other.holds(me):
                continue
            taken += 1
            if taken > NEAREST:
                break
            m = difflib.SequenceMatcher(None, self.shapes[i], self.shapes[j], autojunk=False)
            if m.real_quick_ratio() >= ALIKE and m.quick_ratio() >= ALIKE:
                alike = m.ratio()
                if alike >= ALIKE and (best is None or alike > best.alike):
                    best = Duplicate(me, other, alike)
        return best


def _accepted(root: Path) -> set[frozenset]:
    return {frozenset((p["a"], p["b"])) for p in repo.config(root, "dupes", {}).get("accepted", [])}


def _of(root: Path, files: set[str], since: str | None) -> list[Duplicate]:
    index, accepted, out, seen = Index(root), _accepted(root), [], set()
    before: dict[str, set[str]] = {}
    for i, f in enumerate(index.functions):
        if f.file not in files:
            continue
        if since is not None:
            if f.file not in before:
                old = repo.text_at(root, since, f.file)
                before[f.file] = {g.code for g in functions.of_text(f.file, old, AT_LEAST)} if old else set()
            if f.code in before[f.file]:
                continue
        d = index.closest(i)
        if d is None:
            continue
        pair = frozenset((f"{d.new.file} {d.new.name}", f"{d.old.file} {d.old.name}"))
        spot = frozenset((str(d.new), str(d.old)))
        if pair not in accepted and spot not in seen:
            seen.add(spot)
            out.append(d)
    return sorted(out, key=lambda d: (-d.alike, d.new.file, d.new.line))


def of_file(root: Path, rel: str) -> list[Duplicate]:
    """Duplicates among the functions this file has that main's version does not."""
    if Path(rel).suffix not in functions.SUFFIXES:
        return []
    try:
        return _of(root, {rel}, repo.base(root))
    except functions.NoParser as e:
        raise NotReady(str(e)) from e


def of_branch(root: Path, since: str | None = None) -> list[Duplicate]:
    since = since or repo.base(root)
    return _of(root, repo.changed(root, since), since)


def everywhere(root: Path) -> list[Duplicate]:
    return _of(root, set(functions.files(root)), None)
