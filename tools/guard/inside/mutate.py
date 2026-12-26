"""Mutation testing: plant one small error at a time in the code and see whether the tests notice.

.guard/mutate.json: {"targets": [{"name", "file", "functions"?: [names], "tests": command, "at_least": share caught}]}.
A planted error the tests miss is either a hole in the tests or a change that makes no difference; read each one.
"""
from __future__ import annotations

import os
import random
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import functions, repo, scratch

SWAP = {"+": "-", "-": "+", "*": "/", "/": "*", "<": "<=", "<=": "<", ">": ">=", ">=": ">", "==": "!=", "!=": "==",
        "===": "!==", "!==": "===", "&&": "||", "||": "&&", "and": "or", "or": "and", "+=": "-=", "-=": "+=",
        "true": "false", "false": "true", "True": "False", "False": "True"}
OPERATOR_OF = {"binary_expression", "binary_operator", "comparison_operator", "boolean_operator", "augmented_assignment",
               "augmented_assignment_expression"}


def errors(rel: str, text: str, only: list[str] | None = None) -> list[tuple[int, int, str]]:
    """(start, end, new text) in bytes for each error that can be planted."""
    out = []

    def visit(node, inside: bool):
        if node.type in functions.FUNCTIONS and functions.name_of(node) in (only or ()):
            inside = True
        if inside and node.type not in functions.NOISE and not functions.docstring(node):
            word = node.text.decode() if not node.children else ""
            if word in SWAP and (node.type in ("true", "false") or node.parent.type in OPERATOR_OF):
                out.append((node.start_byte, node.end_byte, SWAP[word]))
            elif node.type in ("number", "integer", "float") and re.fullmatch(r"[\d.]+(e-?\d+)?", word):
                out.append((node.start_byte, node.end_byte, f"({word} + 1)" if float(word) < 1e-3 else f"({word} * 1.5)"
                            if "." in word else str(int(float(word)) + 1)))
            elif node.type == "if_statement":
                c = node.child_by_field_name("condition")
                bare = c.text.decode()
                out.append((c.start_byte, c.end_byte, f"(!{bare})" if functions.SUFFIXES[Path(rel).suffix] == "javascript"
                            else f"(not ({bare}))"))
        for c in node.children:
            visit(c, inside)

    visit(functions.tree(rel, text), not only)
    return sorted(set(out))


def run(root: Path, name: str | None, limit: int, seed: int) -> int:
    targets = [t for t in repo.config(root, "mutate", {"targets": []})["targets"] if name in (None, t["name"])]
    if not targets:
        print(f"no mutation target {name or ''} in {repo.CONFIG}/mutate.json")
        return 1
    return max(_one(root, t, limit, seed) for t in targets)


def _one(root: Path, t: dict, limit: int, seed: int) -> int:
    rel, source = t["file"], (root / t["file"]).read_bytes()
    all_of_them = errors(rel, source.decode(), t.get("functions"))
    picked = sorted(random.Random(seed).sample(all_of_them, min(limit, len(all_of_them))))
    workers = max(1, min(4, (os.cpu_count() or 2) - 1))

    def share(mine):
        missed = []
        with scratch.copy(root) as tree:
            for start, end, new in mine:
                scratch.put(tree, rel, (source[:start] + new.encode() + source[end:]).decode())
                passed, _ = scratch.run(t["tests"], tree, allowed)
                if passed:
                    missed.append((start, end, new))
        return missed

    with scratch.copy(root) as tree:
        t0 = time.monotonic()
        ok, out = scratch.run(t["tests"], tree, 900)
        allowed = 10 + 5 * (time.monotonic() - t0)
    if not ok:
        print(f"{t['name']}: the tests fail before anything is planted\n{out[-2000:]}")
        return 1
    with ThreadPoolExecutor(workers) as pool:
        missed = sorted(m for part in pool.map(share, [picked[i::workers] for i in range(workers)]) for m in part)
    caught = 1 - len(missed) / max(1, len(picked))
    print(f"{t['name']}: planted {len(picked)} of {len(all_of_them)} possible errors in {rel}, tests caught {caught:.0%} "
          f"(needs {t['at_least']:.0%})")
    lines = source.decode().splitlines()
    for start, end, new in missed:
        n = source[:start].count(b"\n")
        print(f"  missed {rel}:{n + 1}  {source[start:end].decode()} -> {new}   in: {lines[n].strip()[:110]}")
    return 0 if caught >= t["at_least"] else 1
