#!/bin/bash
# Run all checks; stop at the first failure.  About 10 minutes by default.
#   FULL=1 adds: the field formula up to q = 32 (1 min), the 7776-member subfamily
#   classification at order 153 (3 min on 8 workers), 2000 random members at order 153
#   (6 min), 5 random members at order 1225 (about 12 min) and the 2425-vertex clique count.
# PY selects the interpreter (needs numpy and python-igraph; the original package
# verifiers in construct/ need only the standard library).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
FULL=${FULL:-0}
WORKERS=${WORKERS:-8}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

echo "== checksums"
sha256sum -c --quiet SHA256SUMS
for d in first736 packet triples1225 quadric351; do (cd construct/$d && sha256sum -c --quiet SHA256SUMS); done

echo "== original verifiers reproduce their recorded outputs"
(cd construct/first736 && $PY -I -B verify.py | diff - checks.txt)
(cd construct/packet && $PY -I -S -B verify.py | diff - checks.txt)
for d in triples1225 quadric351; do
  (cd construct/$d && $PY -S -B verify.py | diff - checks.txt && $PY -S -B distinguish.py | diff - groups.txt)
done
echo "ok"

run() {  # run a verify/ script, record its output in verify/<name>.out
  local name=$1; shift
  echo "== $name $*"
  $PY -B "verify/$name.py" "$@" | tee "verify/$name.out"
}
run files
run rebuild 3 4 5
run bounds
run rigidity153
run quadric351 10
run cliques $([ "$FULL" = 1 ] && echo all)
if [ "$FULL" = 1 ]; then
  run gh_formula 32
  run family153 "$WORKERS"
  run random_members 2000
  run gq_family 5
else
  run gh_formula 17
  run random_members 200
  run gq_family 2
fi
echo "ALL CHECKS PASS"
