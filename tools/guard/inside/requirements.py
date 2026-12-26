"""Critical requirements: a short list each repo must always meet, each with a command that fails when it is broken.

.guard/requirements.json: {"requirements": [{"id", "must", "paths": [globs], "check": command, "break": {"file", "find",
"replace"}, "timeout"?}]}. `paths` are the files that can break it, so a push only runs what it could have broken. `break`
is a planted violation: --prove applies it to a copy and the check has to fail, so no requirement rests on a dead check.
"""
from __future__ import annotations

import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import repo, scratch


def _holds(root: Path, r: dict, prove: bool) -> str | None:
    limit = r.get("timeout", 300)
    if not prove:
        ok, out = scratch.run(r["check"], root, limit)
        missing = re.search(r"No module named '?([\w.]+)", out)
        if not ok and missing:
            return (f"{r['id']} could not be checked: this Python ({sys.executable}) has no {missing[1]}. Install the repo's packages "
                    f"in it, or name one that has them in SPARC_PYTHON")
        return None if ok else f"{r['id']} is broken: {r['must']}\n    " + "\n    ".join(out.splitlines()[-8:])
    b = r["break"]
    with scratch.copy(root) as tree:
        ok, out = scratch.run(r["check"], tree, limit)
        if not ok:
            return f"{r['id']}: the check fails on an untouched copy\n    " + "\n    ".join(out.splitlines()[-8:])
        text = repo.text_now(tree, b["file"]) or ""
        if b["find"] not in text and b["find"]:
            return f"{r['id']}: the planted violation no longer fits {b['file']}"
        scratch.put(tree, b["file"], text.replace(b["find"], b["replace"], 1) if b["find"] else text + b["replace"])
        ok, _ = scratch.run(r["check"], tree, limit)
    return f"{r['id']}: the check still passes with a planted violation in {b['file']}" if ok else None


def failures(root: Path, only: list[str] | None = None, prove: bool = False, touched_only: bool = False) -> list[str]:
    wanted = repo.config(root, "requirements", {"requirements": []})["requirements"]
    if only:
        wanted = [r for r in wanted if r["id"] in only]
        if len(wanted) != len(set(only)):
            return [f"no such requirement among {only}"]
    if touched_only:
        touched = repo.changed(root, repo.base(root))
        wanted = [r for r in wanted if any(repo.matches(f, r["paths"]) for f in touched)]
    with ThreadPoolExecutor(max(1, min(4, (os.cpu_count() or 2) - 1))) as pool:
        found = list(pool.map(lambda r: _holds(root, r, prove), wanted))
    print(f"requirements: {'proved' if prove else 'checked'} {', '.join(r['id'] for r in wanted) or 'none, nothing they cover changed'}")
    return [f for f in found if f]
