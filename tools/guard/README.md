# The guard: engineering rules that code enforces

Kyle, 26 Dec 2026: five rules. This folder enforces them the same way in every repo. `guard.py` is the only file anyone
calls; what is in `inside/` can change without telling anyone. This repo holds the original; other repos get a copy with
`python tools/guard/guard.py copy <repo>`.

| Rule | Command | What it does | Stops you? |
|---|---|---|---|
| 1. No duplicate functions | `dupes` | Turns every function into one vector and looks a new one up against all the others | No, it warns |
| 2. Fence | `fence` | Refuses changes to the files listed in `.guard/fence/*.json` | Yes |
| 3. Deep interfaces | `surfaces` | Lists code that reaches past a module's door | Yes, at push, if it is new |
| 4. Fuzzing and mutation tests | `fuzz`, `mutate` | Looks for a case that breaks a property, and for errors the tests would miss | By hand, and in the requirements |
| 5. Critical requirements | `require` | Runs the check behind each must-follow rule | Yes, at push, for the files you touched |

**First thing in a new clone:** `python tools/guard/guard.py install` (git hooks, five Python packages, a 32 MB model). Without
the packages and the model everything but `dupes` and `mutate` still works, and `dupes` says that it did not run.

## When it runs

- **Claude Code** (`.claude/settings.json`): before an edit or a command, the fence. After a command, the fence again, read from
  git, so it does not matter how the file was changed. After an edit, the duplicate check on that file.
- **git**: before a commit, the fence. Before a push, `check` (fence, interfaces, and the requirements your files can break).

The checks at push run in the first Python 3 on the path, or in `SPARC_PYTHON`. It needs the repo's own packages. When one is
missing, the push stops and names it.

## The files in `.guard/`

- `fence/*.json`: rules, each with `mode` `deny` (never), `freeze` (once on main, never), `append` (only add lines; it may move
  to another folder) or `local` (may exist here, never in git), and a `why`. `until` ends a rule on a date. An agent can add a rule in a new file. It cannot
  change one that is on main.
  `"main"` in `fence/rules.json` names the branch everything merges into, where it is not `main` (FireSim).
- `requirements.json`: each has a `check` command, the `paths` that can break it, and a planted `break`. `require --prove` applies
  the break to a copy and the check has to fail. Run it when you add or change a requirement.
- `surfaces.json`: modules, their insides and their doors. `surfaces-known.json`: reach-ins from before the rule. It may only shrink.
- `fuzz.json`, `mutate.json`: targets. A bug the fuzzer finds is saved in the target's `found/` folder and replayed in every run
  from then on. Set `open` to false when it is fixed; then it may never come back.
- `dupes.json`: folders to leave out, and pairs that were looked at and are fine.

## For Kyle: opening the fence

Start the session with `SPARC_FENCE_UNLOCK="<file or pattern>@<last day>"` in its environment, for example
`docs/standards/*@2027-01-15`. An agent's command that names this variable is refused.

## What it cannot catch

- **A session opened above the repos.** Claude Code reads `.claude/settings.json` from the folder it is started in. A cloud session
  that starts in the parent of several repos did not load these hooks (seen 26 Dec 2026). There, only the git hooks work, and only
  after `install`. The hooks have been tested by feeding them the events Claude Code sends, not inside a live session.
- **Someone set on getting round it.** A script can call `git commit --no-verify`, or edit `.git/hooks`. This stops mistakes and
  shortcuts, not an attack. What does get through still shows in the pull request, where `guard.py fence` lists it.
- **Files git ignores**, other than ones an edit tool names. A command can change those unseen.
- **`import` paths worked out while running.** `surfaces` reads the text only. When two files share a name and nothing says which is
  meant, it does not guess.
- **The same idea written another way.** `dupes` finds copies, renamed or lightly edited. It does not find two different methods for
  one job.

## Why this embedding model

Each vector is of a function with its own names, numbers and strings taken out, so a renamed copy lands in the same place. The ten
nearest are then compared token by token, and 80 % in common counts as a copy. Measured on 26 Dec 2026 on this repo's and
FloodSim's functions:

| Raw code, 300 functions of this repo | Finds a renamed copy first | Finds a renamed and edited copy first | Time each |
|---|---|---|---|
| **potion-code-16M-v2** (MIT) | 91 % | 81 % | 0.1 ms |
| jina-embeddings-v2-base-code | 73 % | 57 % | 114 ms |
| bge-small-en-v1.5 | 69 % | 43 % | 71 ms |

With names taken out and every function in the index (200 planted copies in each repo), a renamed copy is among the ten nearest 99 %
of the time here and 98 % in FloodSim, and a renamed and edited one 92 % and 91 %. On real work from 19 to 26 Dec it flagged 52 of 592
new or changed functions here and 241 of 1,613 in FloodSim. All 28 that were read were real copies, mostly between one-off
experiment scripts, so expect it to be right and often not worth acting on there.
