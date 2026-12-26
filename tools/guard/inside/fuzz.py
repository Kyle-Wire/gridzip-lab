"""Property tests by mutation: start from seeds, change them at random, and keep any case that breaks a property.

.guard/fuzz.json: {"targets": [{"name", "command", "corpus", "timeout"?}]}. The command starts a worker that reads one JSON
case per line and answers one JSON line:
  {"broke": null}                   every property held
  {"broke": "mass: 3 % lost"}       the property, a colon, what happened
  {"skip": "why"}                   not a valid case
and may add "reach": [labels], the parts of the code the case got to. A case that reaches somewhere new joins the pool.

corpus/seeds/*.json are cases written by hand. corpus/found/*.json are the bugs: {"case", "broke", "found", "open"}, as small
as the shrinker could make them. Every later run replays them first. While "open" is true the bug is known and does not fail
the run; once it is fixed the run says so, "open" becomes false, and from then on the case may never break again.
"""
from __future__ import annotations

import copy
import datetime as dt
import hashlib
import json
import math
import os
import queue
import random
import subprocess
import threading
import time
from pathlib import Path

from . import repo, scratch

SHRINK_TRIES = 400


class Worker:
    """One target process. It is restarted after a crash or a hang, and both count as broken properties."""

    def __init__(self, root: Path, target: dict):
        self.root, self.words, self.timeout, self.p = root, scratch.command(target["command"]), target.get("timeout", 30), None

    def _start(self) -> None:
        self.p = subprocess.Popen(self.words, cwd=self.root, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, encoding="utf-8")
        self.lines: queue.Queue = queue.Queue()
        threading.Thread(target=self._read, args=(self.p, self.lines), daemon=True).start()

    @staticmethod
    def _read(p, lines) -> None:
        for line in p.stdout:
            lines.put(line)
        lines.put(None)

    def ask(self, case) -> dict:
        if self.p is None or self.p.poll() is not None:
            self._start()
        try:
            self.p.stdin.write(json.dumps(case) + "\n")
            self.p.stdin.flush()
            line = self.lines.get(timeout=self.timeout)
        except queue.Empty:
            self.close()
            return {"broke": f"hang: no answer in {self.timeout} s"}
        except OSError:
            line = None
        if line is None:
            self.close()
            return {"broke": "crash: the worker died"}
        return json.loads(line)

    def close(self) -> None:
        if self.p is not None:
            self.p.kill()
            self.p.wait()
            self.p = None


def spots(value, path=()):
    """Every place in a JSON value, as a path of keys."""
    yield path
    items = value.items() if isinstance(value, dict) else enumerate(value) if isinstance(value, list) else ()
    for k, v in items:
        yield from spots(v, (*path, k))


def at(value, path):
    for k in path:
        value = value[k]
    return value


def put(value, path, new):
    """A copy of the value with one place replaced."""
    if not path:
        return copy.deepcopy(new)
    value = copy.deepcopy(value)
    at(value, path[:-1])[path[-1]] = copy.deepcopy(new)
    return value


def _number(rng: random.Random, x):
    if isinstance(x, int):
        return rng.choice([x + 1, x - 1, x * 2, x // 2, 0, 1, -x, x + rng.randint(-10, 10),
                           int(x * 10 ** rng.uniform(0, 3))])
    return rng.choice([x * rng.uniform(0, 2), x * 10 ** rng.uniform(-3, 3), x + rng.gauss(0, abs(x) or 1), -x, 0.0,
                       math.nextafter(x, math.inf), round(x, 1)])


def mutate(rng: random.Random, case, pool: list):
    """One to four random changes: nudge a number, flip a switch, repeat or drop a list item, or borrow from another case."""
    for _ in range(rng.choice([1, 1, 2, 4])):
        path = rng.choice(list(spots(case)))
        old = at(case, path)
        if path and rng.random() < 0.2:
            try:
                case = put(case, path, at(rng.choice(pool), path))
                continue
            except (KeyError, IndexError, TypeError):
                pass
        if isinstance(old, bool):
            case = put(case, path, not old)
        elif isinstance(old, (int, float)):
            case = put(case, path, _number(rng, old))
        elif isinstance(old, list) and old:
            new, i = list(old), rng.randrange(len(old))
            new[i:i + 1] = rng.choice([[], [old[i], old[i]]])
            case = put(case, path, new)
    return case


def _simpler(case):
    """Smaller versions of a case, biggest cuts first."""
    for path in spots(case):
        v = at(case, path)
        if isinstance(v, list):
            for i in range(len(v)):
                yield put(case, path, v[:i] + v[i + 1:])
    for path in spots(case):
        v = at(case, path)
        if v is True:
            yield put(case, path, False)
        elif isinstance(v, (int, float)) and not isinstance(v, bool):
            for small in (type(v)(0), type(v)(1), float(f"{v:.1g}") if isinstance(v, float) else v // 2):
                if abs(small) < abs(v) or len(repr(small)) < len(repr(v)):
                    yield put(case, path, small)


def shrink(case, still_breaks):
    tries, going = 0, True
    while going:
        going = False
        for smaller in _simpler(case):
            tries += 1
            if tries > SHRINK_TRIES:
                return case
            if still_breaks(smaller):
                case, going = smaller, True
                break
    return case


def _property(broke: str) -> str:
    return broke.split(":")[0]


def _load(folder: Path) -> list[tuple[Path, dict]]:
    return [(p, json.loads(p.read_text(encoding="utf-8"))) for p in sorted(folder.glob("*.json"))]


def replay(root: Path, target: dict, worker: Worker) -> list[str]:
    """Problems with the seeds and the saved bugs."""
    corpus, out = root / target["corpus"], []
    for p, case in _load(corpus / "seeds"):
        r = worker.ask(case)
        if r.get("broke") or "skip" in r:
            out.append(f"{target['name']}: seed {p.name}: {r.get('broke') or 'skipped, ' + r['skip']}")
    for p, saved in _load(corpus / "found"):
        r = worker.ask(saved["case"])
        if r.get("broke") and not saved["open"]:
            out.append(f"{target['name']}: an old bug is back, {p.name}: {r['broke']}")
        elif r.get("broke"):
            print(f"  known open bug {p.name}: {r['broke']}")
        elif saved["open"]:
            out.append(f"{target['name']}: {p.name} no longer breaks; set \"open\": false in it so it can never come back")
    return out


def _hunt(root: Path, target: dict, until: float, seed: int, pool: list, state: dict, lock: threading.Lock) -> None:
    rng, worker = random.Random(seed), Worker(root, target)
    while time.monotonic() < until:
        with lock:
            case = mutate(rng, rng.choice(pool), pool)
        r = worker.ask(case)
        with lock:
            state["skipped" if "skip" in r else "ran"] += 1
            new = set(r.get("reach", ())) - state["reach"]
            if new and not r.get("broke"):
                state["reach"] |= new
                pool.append(case)
            broke = r.get("broke")
            if not broke or _property(broke) in state["broken"]:
                continue
            state["broken"].add(_property(broke))
        small = shrink(case, lambda c: _property(worker.ask(c).get("broke") or "") == _property(broke))
        with lock:
            state["found"].append((small, worker.ask(small)["broke"]))
    worker.close()


def run(root: Path, name: str | None, seconds: float, seed: int) -> int:
    targets = [t for t in repo.config(root, "fuzz", {"targets": []})["targets"] if name in (None, t["name"])]
    if not targets:
        print(f"no fuzz target {name or ''} in {repo.CONFIG}/fuzz.json")
        return 1
    problems = []
    for t in targets:
        worker = Worker(root, t)
        bad = replay(root, t, worker)
        worker.close()
        problems += bad
        saved = _load(root / t["corpus"] / "found")
        print(f"{t['name']}: replayed the seeds and {len(saved)} saved bugs")
        if bad or not seconds:
            continue
        pool = [c for _, c in _load(root / t["corpus"] / "seeds")] + [s["case"] for _, s in saved if not s["open"]]
        # one saved bug per property: an open one is not hunted again
        state = {"ran": 0, "skipped": 0, "reach": set(), "found": [],
                 "broken": {_property(s["broke"]) for _, s in saved if s["open"]}}
        lock, until = threading.Lock(), time.monotonic() + seconds
        hunters = [threading.Thread(target=_hunt, args=(root, t, until, seed * 1000 + i, pool, state, lock))
                   for i in range(max(1, min(4, (os.cpu_count() or 2) - 1)))]
        for h in hunters:
            h.start()
        for h in hunters:
            h.join()
        print(f"{t['name']}: {state['ran']} cases ran, {state['skipped']} were not valid, {len(pool)} in the pool")
        for case, broke in state["found"]:
            text = json.dumps(case, sort_keys=True)
            p = root / t["corpus"] / "found" / f"{_property(broke).replace(' ', '-')}-{hashlib.sha256(text.encode()).hexdigest()[:8]}.json"
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps({"broke": broke, "found": dt.date.today().isoformat(), "open": True, "case": case},
                                    indent=1) + "\n", encoding="utf-8")
            problems.append(f"{t['name']}: {broke} (saved as {p.relative_to(root).as_posix()})")
    print("\n".join(problems) if problems else "fuzz: every property held")
    return 1 if problems else 0
