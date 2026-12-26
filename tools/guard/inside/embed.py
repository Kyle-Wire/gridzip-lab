"""Turns text into vectors with a small code embedding model that runs on this machine. Nothing leaves it.

potion-code-16M-v2 (Minish Lab, MIT licence): one 256-number vector per token, averaged. Picked on our own code on
26 Dec 2026 against bge-small and jina-embeddings-v2-base-code; tools/guard/README.md has the numbers.
"""
from __future__ import annotations

import functools
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

MODEL = "minishlab/potion-code-16M-v2"
REVISION = "e9d2a44ca6a05ac6685f3b23709ea57eb7352d5b"
FILES = {"model.safetensors": "75cf7a6c2171b230ad19b1e7d8e0b1aee86da5a02af8e7cacedd9921d227623c",
         "tokenizer.json": "107bbdcbad4bff1d299b7a4c3a2fb17c52890688b7dd0e4c9deab79d3c4f3d45"}
PACKAGES = ["numpy", "tokenizers==1.0.1", "tree_sitter==0.27.0", "tree_sitter_python==0.25.0", "tree_sitter_javascript==0.25.0"]


class NotReady(Exception):
    """What the duplicate check needs is not on this machine."""


def folder() -> Path:
    return Path(os.environ.get("SPARC_GUARD_MODEL") or Path.home() / ".cache" / "sparc-guard" / MODEL.split("/")[1])


@functools.lru_cache(maxsize=1)
def _model():
    fix = "run: python tools/guard/guard.py install"
    try:
        import numpy as np
        from tokenizers import Tokenizer
    except ImportError as e:
        raise NotReady(f"{e.name} is not installed; {fix}") from e
    if not all((folder() / f).is_file() for f in FILES):
        raise NotReady(f"the embedding model is not on this machine; {fix}")
    with open(folder() / "model.safetensors", "rb") as f:
        size = int.from_bytes(f.read(8), "little")
        about = json.loads(f.read(size))["embeddings"]
    table = np.memmap(folder() / "model.safetensors", dtype="<f2", mode="r", offset=8 + size + about["data_offsets"][0],
                      shape=tuple(about["shape"]))
    tokenizer = Tokenizer.from_file(str(folder() / "tokenizer.json"))
    tokenizer.truncation = tokenizer.padding = None
    return np, table, tokenizer.compile()


def vectors(texts: list[str]):
    """One unit vector per text, as rows."""
    np, table, tokenizer = _model()
    out = np.zeros((len(texts), table.shape[1]), np.float32)
    for i, e in enumerate(tokenizer.encode_batch(texts, add_special_tokens=False)):
        if len(e.ids):
            out[i] = table[np.asarray(e.ids)].astype(np.float32).mean(0)
    return out / np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-9)


def install() -> int:
    """Packages from PyPI, and the model at a fixed version, checked against its hashes."""
    if subprocess.run([sys.executable, "-m", "pip", "install", "-q", *PACKAGES]).returncode:
        print("guard: pip could not install the packages; inside a virtual environment it can", file=sys.stderr)
        return 1
    folder().mkdir(parents=True, exist_ok=True)
    for name, want in FILES.items():
        p = folder() / name
        if p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest() == want:
            continue
        with urllib.request.urlopen(f"https://huggingface.co/{MODEL}/resolve/{REVISION}/{name}", timeout=120) as r:
            data = r.read()
        if hashlib.sha256(data).hexdigest() != want:
            print(f"guard: {name} is not the file this was tested with; not kept", file=sys.stderr)
            return 1
        part = p.with_suffix(f".{os.getpid()}")
        part.write_bytes(data)
        part.replace(p)
    print(f"guard: ready, model in {folder()}")
    return 0
