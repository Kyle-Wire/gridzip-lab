"""The guard: clean engineering rules that code enforces. This file is its whole interface; see README.md.

    python tools/guard/guard.py fence                 every fenced change in this branch
    python tools/guard/guard.py dupes [--all]         functions this branch adds that closely match existing ones
    python tools/guard/guard.py surfaces              code that reaches past a module's interface
    python tools/guard/guard.py fuzz [target] [--seconds N]   mutate seeds until a property breaks; keep what breaks it
    python tools/guard/guard.py mutate [target]       plant small errors in the code; list the ones the tests miss
    python tools/guard/guard.py require [--prove]     check every critical requirement; --prove also checks each check
    python tools/guard/guard.py check                 fence, surfaces and requirements for the files this branch changed
    python tools/guard/guard.py copy <repo>           put this guard and its Claude hooks into another repo
    python tools/guard/guard.py install               git hooks for this clone, and what the duplicate check needs

`hook claude` and `hook git` are what .claude/settings.json and git call. Exit 0 = clean, 1 = something was found.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from inside import fence, repo  # noqa: E402  (the rest load when used: hooks must stay quick)

ROOT = Path(__file__).resolve().parents[2]
GIT_HOOK = """#!/bin/sh
# Installed by tools/guard/guard.py install. Branches from before the guard have no hook.sh and pass.
g="$(git rev-parse --show-toplevel)/tools/guard/hook.sh"
[ -f "$g" ] || exit 0
exec sh "$g" hook git {name}
"""


def show(problems: list[str], clean: str) -> int:
    print("\n".join(problems) if problems else clean)
    return 1 if problems else 0


def hook_claude() -> int:
    """One Claude Code hook event on stdin. Exit 2 stops a tool that has not run, or reports back on one that has."""
    event = json.load(sys.stdin)
    tool, args = event.get("tool_name", ""), event.get("tool_input") or {}
    cwd, when = event.get("cwd") or ".", event.get("hook_event_name")
    if when == "SessionStart":
        install_git_hooks()
        return 0
    shell = tool in ("Bash", "PowerShell")
    if when == "PreToolUse":
        why = fence.before_command(args.get("command", ""), cwd) if shell else fence.before_edit(tool, args, cwd)
        if why:
            print(f"Fence: {why}. If the task needs it, stop and ask Kyle; don't look for another way in.", file=sys.stderr)
            return 2
    elif when == "PostToolUse" and shell:
        bad = fence.after_command(args.get("command", ""), cwd)
        if bad:
            print("Fence: this command left fenced files changed. Put each back as it was where your branch left "
                  "main (delete it if it is new), then ask Kyle if the task needs it.\n"
                  + "\n".join(bad), file=sys.stderr)
            return 2
    elif when == "PostToolUse":
        note = duplicate_note(args.get("file_path"), cwd)
        if note:
            print(json.dumps({"hookSpecificOutput": {"hookEventName": "PostToolUse", "additionalContext": note}}))
    return 0


def duplicate_note(name: str | None, cwd: str) -> str | None:
    """A warning, never a block: what in this file closely matches a function that already exists."""
    root = repo.root_of(Path(cwd) / name) if name else None
    if not repo.guarded(root):
        return None
    from inside import dupes
    try:
        found = dupes.of_file(root, (Path(cwd) / name).resolve().relative_to(root).as_posix())
    except dupes.NotReady as e:
        return f"Duplicate check did not run: {e}"
    return "\n".join(["Possible duplicates (reuse the existing function if it does the same job; say why if not):",
                      *map(str, found)]) if found else None


def install_git_hooks() -> None:
    where = repo.git(ROOT, "rev-parse", "--path-format=absolute", "--git-path", "hooks")
    if not where:
        return
    for name in ("pre-commit", "pre-push"):
        p = Path(where.strip()) / name
        if p.exists() and "tools/guard" not in p.read_text(encoding="utf-8", errors="replace"):
            print(f"guard: {p} is someone else's hook, left alone", file=sys.stderr)
            continue
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(GIT_HOOK.format(name=name), encoding="utf-8", newline="\n")
        p.chmod(0o755)


def copy_to(other: Path) -> int:
    """The other repo keeps its own .guard rules; only the tool and the hook settings are replaced."""
    if not (other / ".git").exists() or other.resolve() == ROOT:
        print(f"guard: {other} is not another repo", file=sys.stderr)
        return 1
    shutil.copytree(ROOT / "tools" / "guard", other / "tools" / "guard", dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__"))
    mine, theirs = ROOT / ".claude" / "settings.json", other / ".claude" / "settings.json"
    if theirs.exists() and theirs.read_bytes() != mine.read_bytes():
        print(f"guard: {theirs} differs, so add the hooks from {mine} to it by hand", file=sys.stderr)
        return 1
    theirs.parent.mkdir(exist_ok=True)
    shutil.copyfile(mine, theirs)
    (other / repo.CONFIG / "fence").mkdir(parents=True, exist_ok=True)
    print(f"guard: copied; its rules go in {other / repo.CONFIG}")
    return 0


def check() -> int:
    from inside import requirements, surfaces
    problems = fence.audit(ROOT) + surfaces.new_reach_ins(ROOT) + requirements.failures(ROOT, touched_only=True)
    return show(problems, "guard: clean")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="do", required=True)
    for name in ("fence", "surfaces", "check", "install"):
        sub.add_parser(name)
    sub.add_parser("dupes").add_argument("--all", action="store_true", help="every close pair in the repo, not only new ones")
    p = sub.add_parser("fuzz")
    p.add_argument("target", nargs="?")
    p.add_argument("--seconds", type=float, default=60)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--replay", action="store_true", help="only re-run the seeds and the saved failures")
    p = sub.add_parser("mutate")
    p.add_argument("target", nargs="?")
    p.add_argument("--limit", type=int, default=60)
    p.add_argument("--seed", type=int, default=0)
    p = sub.add_parser("require")
    p.add_argument("--prove", action="store_true")
    p.add_argument("ids", nargs="*")
    sub.add_parser("copy").add_argument("repo", type=Path)
    p = sub.add_parser("hook")
    p.add_argument("caller", choices=("claude", "git"))
    p.add_argument("event", nargs="?")
    a = ap.parse_args()

    if a.do == "hook":
        if a.caller == "claude":
            return hook_claude()
        return show(fence.audit(ROOT, staged=True), "") if a.event == "pre-commit" else check()
    if a.do == "fence":
        return show(fence.audit(ROOT), "fence: clean")
    if a.do == "check":
        return check()
    if a.do == "copy":
        return copy_to(a.repo)
    if a.do == "install":
        install_git_hooks()
        from inside import embed
        return embed.install()
    if a.do == "surfaces":
        from inside import surfaces
        return show(surfaces.report(ROOT), "surfaces: clean")
    if a.do == "dupes":
        from inside import dupes
        found = dupes.everywhere(ROOT) if a.all else dupes.of_branch(ROOT)
        return show([str(d) for d in found], "dupes: clean")
    if a.do == "fuzz":
        from inside import fuzz
        return fuzz.run(ROOT, a.target, 0 if a.replay else a.seconds, a.seed)
    if a.do == "mutate":
        from inside import mutate
        return mutate.run(ROOT, a.target, a.limit, a.seed)
    from inside import requirements
    return show(requirements.failures(ROOT, only=a.ids, prove=a.prove), "requirements: all hold")


if __name__ == "__main__":
    sys.exit(main())
