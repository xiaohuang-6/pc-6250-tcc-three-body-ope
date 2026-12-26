#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

python3 -B scripts/verify_all.py
echo "---"
python3 -B scripts/tamper_suite.py
echo "---"
PYC_COUNT="$(python3 -B -c "import pathlib; print(sum(1 for p in pathlib.Path('.').rglob('*') if p.name == '__pycache__' or p.suffix in ('.pyc', '.pyo')))")"
echo "PYC_COUNT=${PYC_COUNT}"
if [ "$PYC_COUNT" != "0" ]; then
  echo "ERROR: bytecode artifacts detected" >&2
  exit 1
fi
LEAK_HITS="$(python3 -B -c "
import pathlib, re
pat = re.compile('|'.join(['/'+'pscratch/', '/'+'global/', 'xhu'+'ang6', 'log'+'in0[0-9]', 'perl'+'mutter', 'gh'+'o_', 'github_'+'pat_']), re.I)
hits = 0
for p in sorted(pathlib.Path('.').rglob('*')):
    if '.git' in p.parts or not p.is_file():
        continue
    try:
        txt = p.read_text(encoding='utf-8')
    except UnicodeDecodeError:
        continue
    if pat.search(txt):
        print('LEAK:', p)
        hits += 1
print(hits)
" | tail -n 1)"
echo "LEAK_HITS=${LEAK_HITS}"
if [ "$LEAK_HITS" != "0" ]; then
  echo "ERROR: sensitive path/token leak detected" >&2
  exit 1
fi
echo "VERIFY_SH_OK"
