#!/bin/sh
# Finds a Python 3 (SPARC_PYTHON first, if set) and hands it the guard. Used by .claude/settings.json and by git's hooks, on Linux, WSL and Git Bash.
here=$(dirname "$0")
for py in "${SPARC_PYTHON:-python3}" python3 python; do
  if "$py" -c 'import sys; sys.exit(sys.version_info < (3, 10))' >/dev/null 2>&1; then
    exec "$py" "$here/guard.py" "$@"
  fi
done
echo "guard: no Python 3.10 or newer found, so the fence and the duplicate check are NOT running" >&2
exit 1
