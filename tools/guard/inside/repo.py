"""What the guard needs from git and the disk: which repo a path is in, what the base version of a file was, what changed."""
from __future__ import annotations

import functools
import json
import re
import subprocess
from pathlib import Path

CONFIG = ".guard"


def git(root: Path, *args: str) -> str | None:
    """git's output, or None when git fails (no such ref, not a repo)."""
    r = subprocess.run(["git", "-C", str(root), *args], capture_output=True)
    return r.stdout.decode("utf-8", "replace") if r.returncode == 0 else None


def root_of(path: str | Path) -> Path | None:
    """The repo a path is in, or None. The path need not exist yet."""
    p = Path(path).resolve()
    for d in (p, *p.parents):
        if (d / ".git").exists():
            return d
    return None


def guarded(root: Path | None) -> bool:
    return bool(root and (root / CONFIG).is_dir())


def main(root: Path) -> str | None:
    """The branch everything merges into. `"main"` in .guard/fence/rules.json names it where it is not called main."""
    named = config(root, "fence/rules", {}).get("main")
    return next((r for r in ([f"origin/{named}"] if named else ["origin/main", "main"]) if git(root, "rev-parse", "-q", "--verify", r)), None)


def base(root: Path) -> str:
    """The commit this work started from: where the branch left main. Work already on main counts as settled."""
    return (git(root, "merge-base", "HEAD", main(root) or "HEAD") or "HEAD").strip()


def text_at(root: Path, commit: str, rel: str) -> str | None:
    return git(root, "show", f"{commit}:{rel}")


def text_now(root: Path, rel: str) -> str | None:
    p = root / rel
    return p.read_bytes().decode("utf-8", "replace") if p.is_file() else None


def files(root: Path) -> set[str]:
    """Every file git tracks or would, or every file on disk in a copy that has no git."""
    if (root / ".git").exists():
        return names(git(root, "ls-files", "-co", "--exclude-standard", "-z"))
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def names(out: str | None) -> set[str]:
    return {n for n in (out or "").split("\0") if n}


def changed(root: Path, since: str, staged: bool = False) -> set[str]:
    """Files that differ from `since`: in the index only (staged), else on disk, untracked files included."""
    if staged:
        return names(git(root, "diff", "--cached", "--no-renames", "--name-only", "-z", since))
    return (names(git(root, "diff", "--no-renames", "--name-only", "-z", since))
            | names(git(root, "ls-files", "--others", "--exclude-standard", "-z")))


@functools.lru_cache(maxsize=None)
def _glob(pattern: str) -> re.Pattern:
    """`**` crosses folders, `*` does not; matched against the whole path, ignoring case (THE-COW is Windows)."""
    out = "".join({"**/": "(?:.*/)?", "**": ".*", "*": "[^/]*", "?": "[^/]"}.get(t) or re.escape(t)
                  for t in re.split(r"(\*\*/|\*\*|\*|\?)", pattern) if t)
    return re.compile(out + r"\Z", re.I)


def matches(rel: str, patterns: list[str]) -> bool:
    return any(_glob(p).match(rel) for p in patterns)


def config(root: Path, name: str, default):
    """`.guard/<name>.json`, or the default when the repo has none. A broken file raises ValueError naming it."""
    p = root / CONFIG / f"{name}.json"
    if not p.is_file():
        return default
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except ValueError as e:
        raise ValueError(f"{p}: {e}") from e
