"""Splits source files into functions. One parser (tree-sitter) reads every language the repos use."""
from __future__ import annotations

import functools
from dataclasses import dataclass
from pathlib import Path

from . import repo

SUFFIXES = {".py": "python", ".js": "javascript", ".mjs": "javascript", ".cjs": "javascript"}
FUNCTIONS = {"function_definition", "function_declaration", "generator_function_declaration", "method_definition",
             "arrow_function", "function_expression"}
NOISE = {"comment", "hash_bang_line"}
SKIP = ["**/vendor/**", "vendor/**", "**/node_modules/**", "**/dist/**", "dist/**", "**/*.min.js"]


class NoParser(Exception):
    pass


@dataclass(frozen=True)
class Function:
    file: str
    name: str
    line: int
    end: int
    code: str  # without comments and docstrings, so a copy with new comments still matches
    tokens: int

    def __str__(self):
        return f"{self.file}:{self.line} {self.name}"

    def holds(self, other: "Function") -> bool:
        return self.file == other.file and self.line <= other.line and other.end <= self.end


@functools.lru_cache(maxsize=None)
def parser(language: str):
    try:
        import tree_sitter
        import tree_sitter_javascript
        import tree_sitter_python
    except ImportError as e:
        raise NoParser(f"{e.name} is not installed (python tools/guard/guard.py install)") from e
    module = {"python": tree_sitter_python, "javascript": tree_sitter_javascript}[language]
    return tree_sitter.Parser(tree_sitter.Language(module.language()))


def tree(rel: str, text: str):
    return parser(SUFFIXES[Path(rel).suffix]).parse(text.encode()).root_node


def walk(node):
    todo = [node]
    while todo:
        n = todo.pop()
        yield n
        todo.extend(reversed(n.children))


def name_of(node) -> str:
    own = node.child_by_field_name("name")
    if own is None and node.parent is not None:
        # const f = () => ..., { f: () => ... }, x.f = function ...
        own = next(filter(None, (node.parent.child_by_field_name(k) for k in ("name", "key", "left"))), None)
    return own.text.decode() if own is not None else ""


def docstring(node) -> bool:
    return (node.type == "string" and node.parent.type == "expression_statement"
            or node.type == "expression_statement" and node.child_count == 1 and node.children[0].type == "string")


def of_text(rel: str, text: str, at_least: int = 0) -> list[Function]:
    """Every named function in a file with at least so many tokens."""
    out = []
    for node in walk(tree(rel, text)):
        name = name_of(node) if node.type in FUNCTIONS else ""
        if not name:
            continue
        source, start = node.text, node.start_byte
        keep, last, tokens = [], 0, 0
        todo = [node]
        while todo:
            n = todo.pop()
            if n.type in NOISE or docstring(n):
                keep.append(source[last:n.start_byte - start])
                last = n.end_byte - start
            elif n.children and n.type not in ("string", "template_string"):
                todo.extend(reversed(n.children))
            else:
                tokens += 1
        if tokens >= at_least:
            code = (b"".join(keep) + source[last:]).decode("utf-8", "replace")
            code = "\n".join(line.rstrip() for line in code.splitlines() if line.strip())
            out.append(Function(rel, name, node.start_point[0] + 1, node.end_point[0] + 1, code, tokens))
    return out


def files(root: Path, only: list[str] | None = None, leave_out: list[str] | None = None) -> list[str]:
    """Source files git knows or would add, within `only` and outside `leave_out`."""
    return sorted(n for n in repo.files(root) if Path(n).suffix in SUFFIXES and (root / n).is_file()
                  and not repo.matches(n, SKIP + (leave_out or [])) and (not only or repo.matches(n, only)))
