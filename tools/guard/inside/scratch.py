"""Throwaway copies of a repo to break things in, and running a command in one."""
from __future__ import annotations

import contextlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from . import repo

LINKED = ("node_modules", ".venv")  # installed packages: shared, never written


def command(words: list[str]) -> list[str]:
    """`python` in a config means the Python running the guard, whatever it is called on this machine."""
    return [sys.executable if words[0] in ("python", "python3") else words[0], *words[1:]]


def run(words: list[str], cwd: Path, timeout: float) -> tuple[bool, str]:
    # the copy's own code comes first, or an installed (pip -e) package would be tested in its place
    path = os.pathsep.join(filter(None, [str(cwd / "src"), str(cwd), os.environ.get("PYTHONPATH")]))
    # git sets GIT_DIR and the like for its hooks; left in, a test that makes its own repo would commit to this one
    outer = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env = {**outer, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONPATH": path}
    try:
        r = subprocess.run(command(words), cwd=cwd, capture_output=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return False, f"no answer in {timeout:.0f} s"
    except OSError as e:
        return False, str(e)
    return r.returncode == 0, (r.stdout + r.stderr).decode("utf-8", "replace").strip()


@contextlib.contextmanager
def copy(root: Path):
    """The working tree as it is now. Files are hard links, so change one only through `put`."""
    tmp = Path(tempfile.mkdtemp(prefix=".guard-", dir=root.parent))
    try:
        for rel in repo.files(root):
            src, dst = root / rel, tmp / rel
            if src.is_file():
                dst.parent.mkdir(parents=True, exist_ok=True)
                try:
                    os.link(src, dst)
                except OSError:
                    shutil.copy2(src, dst)
        for name in LINKED:
            if (root / name).is_dir():
                (tmp / name).symlink_to(root / name, target_is_directory=True)
        yield tmp
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def put(tree: Path, rel: str, text: str) -> None:
    """Write a file in a copy without touching the original it is linked to."""
    p = tree / rel
    p.unlink(missing_ok=True)
    p.write_bytes(text.encode())
