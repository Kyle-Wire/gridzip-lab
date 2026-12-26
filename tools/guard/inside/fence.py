"""The fence: files agents may not change, listed in .guard/fence/*.json.

A rule is {"id", "paths": [globs], "mode", "why", "until"?}. Modes:
  deny    the file cannot be created, changed or deleted
  freeze  a file already on main cannot be changed or deleted; new files are fine
  append  a file already on main can only grow: every line it had must still be there, in order. It may move to another
          folder under the same name (experiments/proposed to completed) if it keeps its lines
  local   the file may exist and change on this machine, but git may never carry it
`until` (YYYY-MM-DD) is the first day the rule no longer holds. Rule files are themselves frozen (BUILT_IN), so an agent can
add a rule and never loosen one.

Kyle opens a gap for one session by starting it with SPARC_FENCE_UNLOCK="<glob>@<last day>[,...]" in its environment. The
hook reads its own environment, which a command run by the agent cannot change.
"""
from __future__ import annotations

import datetime as dt
import json
import os
import re
import shlex
from pathlib import Path

from . import repo

UNLOCK = "SPARC_FENCE_UNLOCK"
MODES = ("deny", "freeze", "append", "local")
BUILT_IN = [
    {"id": "fence-rules", "paths": [".guard/fence/*.json"], "mode": "freeze",
     "why": "a new rule goes in a new file; only Kyle loosens one"},
    {"id": "fence-code", "paths": ["tools/guard/guard.py", "tools/guard/hook.sh", "tools/guard/inside/fence.py",
                                   "tools/guard/inside/repo.py", ".claude/settings.json"], "mode": "freeze",
     "why": "the fence itself; only Kyle changes it"},
    {"id": "secrets", "paths": ["private/**", "**/.env", "**/*.env", "**/*.pem", "**/id_rsa", "**/id_ed25519", "**/.cdsapirc", "**/credentials.json"],
     "mode": "local", "why": "keys and private addresses never go to GitHub"},
    {"id": "fence-bypass", "paths": [".claude/settings.local.json"], "mode": "deny", "why": "it could switch the hooks off"},
]
# Commands that change the files they name. git checkout and restore are left to the audit: they also undo a bad change.
WRITERS = {"rm", "mv", "cp", "tee", "truncate", "dd", "install", "ln", "patch", "unlink", "rmdir", "shred", "touch", "rsync"}
COPIERS = {"cp", "rsync", "install", "ln"}
GIT_WRITERS = {"rm", "mv"}
BYPASS = [(re.compile(UNLOCK), f"{UNLOCK} is Kyle's to set"),
          (re.compile(r"\bgit\b[^|;&\n]*\s(commit|push|merge)\b[^|;&\n]*\s--no-verify\b"), "--no-verify skips the fence"),
          (re.compile(r"\bgit\b[^|;&\n]*\scommit\b[^|;&\n]*\s-[a-zA-Z]*n[a-zA-Z]*(\s|$)"), "commit -n skips the fence"),
          (re.compile(r"core\.hooksPath", re.I), "moving git's hooks skips the fence")]


class Broken(Exception):
    """The fence rules cannot be read, so nothing can be shown to be allowed."""


def rules(root: Path, today: dt.date | None = None) -> list[dict]:
    today = today or dt.date.today()
    found = list(BUILT_IN)
    for p in sorted((root / repo.CONFIG / "fence").glob("*.json")):
        try:
            for r in json.loads(p.read_text(encoding="utf-8"))["rules"]:
                if r["mode"] not in MODES or not r["id"] or not r["why"] or not isinstance(r["paths"], list):
                    raise ValueError(f"rule {r['id']!r} needs id, why, a list of paths and a mode out of {MODES}")
                if "until" not in r or today < dt.date.fromisoformat(r["until"]):
                    found.append(r)
        except (ValueError, KeyError, TypeError) as e:
            raise Broken(f"{p}: {e!r}") from e
    return found


def unlocked(rel: str, today: dt.date | None = None) -> bool:
    today = today or dt.date.today()
    for gap in filter(None, os.environ.get(UNLOCK, "").split(",")):
        glob, _, last = gap.strip().rpartition("@")
        try:
            if glob and today <= dt.date.fromisoformat(last) and repo.matches(rel, [glob]):
                return True
        except ValueError:
            continue
    return False


def _only_grew(old: str, new: str) -> bool:
    lines = iter(new.splitlines())
    return all(any(line == n for n in lines) for line in old.splitlines())


def refuse(root: Path, rel: str, old: str | None, new: str | None, active: list[dict] | None = None) -> str | None:
    """Why this change is not allowed, or None. old = the text on main, new = the text wanted; None = no file."""
    if old == new or unlocked(rel):
        return None
    for r in active if active is not None else [r for r in rules(root) if r["mode"] != "local"]:  # local is for the audit
        if not repo.matches(rel, r["paths"]):
            continue
        if r["mode"] == "local" and new is None:
            continue
        if r["mode"] in ("deny", "local") or (old is not None and (
                r["mode"] == "freeze" or new is None or not _only_grew(old, new))):
            how = {"deny": "may not be changed", "local": "may not be committed", "freeze": "is on main and frozen", "append": "may only have lines added"}
            return f"{rel} {how[r['mode']]} (fence rule {r['id']}: {r['why']})"
    return None


def audit(root: Path, staged: bool = False) -> list[str]:
    """Every fenced change in the work so far, however it was made."""
    since, active = repo.base(root), rules(root)
    out, files = [], repo.changed(root, since, staged)

    def now(rel):
        return repo.git(root, "show", f":{rel}") if staged else repo.text_now(root, rel)

    for rel in sorted(files):
        if not any(repo.matches(rel, r["paths"]) for r in active):
            continue
        new = now(rel)
        old = repo.text_at(root, since, rel)
        if new is None and old is not None:
            same = [f for f in files if Path(f).name == Path(rel).name and f != rel]
            moved = any(t is not None and _only_grew(old, t) for t in map(now, same))
            why = refuse(root, rel, old, None, [r for r in active if not moved or r["mode"] != "append"])
        else:
            why = refuse(root, rel, old, new, active)
        if why and new != repo.text_at(root, repo.main(root) or since, rel):  # main's own newer version, arriving by a merge
            out.append(why)
    return out


def _after(tool: str, args: dict, now: str | None) -> str | None:
    """The file's text once an edit tool has run."""
    if tool == "Write":
        return args.get("content", "")
    if tool == "NotebookEdit":
        return (now or "") + "\0"  # changed, and not by adding lines
    for e in args.get("edits") or [args]:
        now = (now or "").replace(e.get("old_string", ""), e.get("new_string", ""), -1 if e.get("replace_all") else 1)
    return now


def before_edit(tool: str, args: dict, cwd: str) -> str | None:
    name = args.get("file_path") or args.get("notebook_path")
    if not name:
        return None
    path = (Path(cwd) / name).resolve()
    root = repo.root_of(path)
    if not repo.guarded(root):
        return None
    rel = path.relative_to(root).as_posix()
    try:
        return refuse(root, rel, repo.text_at(root, repo.base(root), rel), _after(tool, args, repo.text_now(root, rel)))
    except Broken as e:
        return f"the fence rules cannot be read, so no edit is let through: {e}"


def _words(command: str) -> list[list[str]]:
    """The command split into simple commands, each a list of words. Unparseable text falls back to plain splitting."""
    try:
        lex = shlex.shlex(command.replace("\n", " ; "), posix=True, punctuation_chars=";&|()<>")
        lex.whitespace_split = True
        words = list(lex)
    except ValueError:
        words = command.split()
    out: list[list[str]] = [[]]
    for w in words:
        if w and set(w) <= set(";&|()"):
            out.append([])
        else:
            out[-1].append(w)
    return [c for c in out if c]


def _written(command: str, cwd: Path):
    """(folder, path, how) for every file a command plainly names as one it writes, following cd and git -C.

    how: "adds" to its end, "moves" it away, or "writes" over it."""
    for words in _words(command):
        if words[0] == "cd" and len(words) > 1:
            cwd = (cwd / os.path.expanduser(words[1])).resolve()
            continue
        for a, b in zip(words, words[1:]):
            if a and set(a) <= {">"}:
                yield cwd, b, "adds" if a == ">>" else "writes"
        prog, here, rest = Path(words[0]).name, cwd, words[1:]
        if prog == "git":
            while rest[:1] == ["-C"] and len(rest) > 1:
                here, rest = (here / rest[1]).resolve(), rest[2:]
            if not rest or rest[0] not in GIT_WRITERS:
                continue
            prog, rest = rest[0], rest[1:]
        elif prog in ("sed", "perl"):
            if not any(re.match(r"-[a-zA-Z]*i", w) for w in rest):
                continue
        elif prog not in WRITERS:
            continue
        # copies only write their last word, and into it when it is a folder; the others touch everything they name
        names = [w for w in rest if not w.startswith("-") and not set(w) <= {"<", ">"}]
        into = names[-1] if len(names) > 1 and prog in COPIERS | {"mv"} and (here / os.path.expanduser(names[-1])).is_dir() else None
        if into:
            yield from ((here, f"{into}/{Path(w).name}", "writes") for w in names[:-1])
        for w in names[len(names) if into else -1:] if prog in COPIERS else names[:-1] if into else names:
            how = "adds" if prog == "tee" and "-a" in rest else "moves" if prog == "mv" and w != names[-1] else "writes"
            yield here, w, how


def before_command(command: str, cwd: str) -> str | None:
    """Refuse what can be read off a command before it runs. after_command catches the rest from git."""
    touched = repos_in(command, cwd)
    if not touched:
        return None
    # Heredoc bodies and quoted messages are data, not commands: a note that mentions a flag is not a bypass
    bare = re.sub(r"<<-?\s*(['\"]?)(\w+)\1.*?\n\s*\2(?=\n|$)", " ", command, flags=re.S)
    code = re.sub(r"'[^']*'|\"(?:\\.|[^\"\\])*\"", lambda m: m[0] if UNLOCK in m[0] else "''", bare)
    for pattern, why in BYPASS:
        if pattern.search(code):
            return why
    try:
        for here, name, how in _written(bare, Path(cwd)):
            path = (here / os.path.expanduser(name)).resolve()
            root = repo.root_of(path)
            if not repo.guarded(root) or path == root:
                continue
            rel = path.relative_to(root).as_posix()
            inside = [rel] if not path.is_dir() else sorted(repo.names(repo.git(root, "ls-files", "-z", "--", rel)))
            # a moved append file is judged afterwards, by whether it kept its lines
            active = [r for r in rules(root) if r["mode"] not in (("local", "append") if how == "moves" else ("local",))]
            for f in (f for f in inside if any(repo.matches(f, r["paths"]) for r in active)):
                old = repo.text_at(root, repo.base(root), f)
                why = refuse(root, f, old, f"{old or ''}\n\0" if how == "adds" else "\0", active)
                if why:
                    return why
        if re.search(r"\bgit\b[^|;&\n]*\s(commit|push)\b", code):
            for root in touched:
                bad = audit(root)
                if bad:
                    return "not committed or pushed: " + "; ".join(bad)
    except Broken as e:
        return f"the fence rules cannot be read, so nothing is let through: {e}"
    return None


def repos_in(command: str, cwd: str) -> list[Path]:
    """The guarded repos a command could touch: every folder it runs in, and every existing path it names."""
    here = Path(cwd)
    seen = {repo.root_of(here)}
    for words in _words(command):
        if words[0] == "cd" and len(words) > 1:
            here = (here / os.path.expanduser(words[1])).resolve()
            seen.add(repo.root_of(here))
        for w in words[1:]:
            try:
                p = here / os.path.expanduser(w)
                if len(w) < 1024 and p.exists():
                    seen.add(repo.root_of(p))
            except (OSError, ValueError):
                continue
    return sorted(r for r in seen if repo.guarded(r))


def after_command(command: str, cwd: str) -> list[str]:
    out = []
    for root in repos_in(command, cwd):
        try:
            out += [f"{root.name}: {w}" for w in audit(root)]
        except Broken as e:
            out.append(str(e))
    return out
