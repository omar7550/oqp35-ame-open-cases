#!/usr/bin/env bash
set -euo pipefail

echo "[1/4] Verifying SHA-256 CHECKSUMS..."
sha256sum -c CHECKSUMS

echo "[2/4] Replaying all baselines, graph states, coupled families, and exact rational Shadow-LP proofs (Python + C1 + C2)..."
uv run --python 3.12 python -O -W error scripts/oqp35_ame_certify.py --replay --threads 3

echo "[3/4] Verifying deterministic note render..."
uv run --python 3.12 python -O -W error scripts/render_oqp35_ame_note.py --check

echo "[4/4] Running full pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_oqp35_ame.py

echo "ALL VERIFICATION GATES PASSED."
