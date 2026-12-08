#!/usr/bin/env bash
set -euo pipefail

echo "[1/6] Verifying SHA-256 CHECKSUMS..."
sha256sum -c CHECKSUMS

echo "[2/6] Replaying Phase 1 baselines, graph states, coupled families, and exact rational Shadow-LP proofs (Python + C1 + C2)..."
uv run --python 3.12 python -O -W error scripts/oqp35_ame_certify.py --replay --threads 3

echo "[3/6] Verifying Phase 1, Phase 2 & Phase 3 deterministic note checks..."
uv run --python 3.12 python -O -W error scripts/render_oqp35_ame_note.py --check
uv run --python 3.12 python -O -W error scripts/render_oqp35_ame_phase2_note.py --check
uv run --python 3.12 python -O -W error scripts/render_oqp35_ame_phase3_note.py --check

echo "[4/6] Running Phase 1 full pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_oqp35_ame.py

echo "[5/6] Running Phase 2 full AG provenance + dual-engine replay and tamper-resistance pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_oqp35_ame_phase2.py

echo "[6/6] Running Phase 3 full obstruction theorems, AME(16,8) near-MDS witness, and dual-C1/C2 no-go pytest suite..."
uv run --python 3.12 pytest -v -W error tests/test_oqp35_ame_phase3.py

echo "ALL VERIFICATION GATES PASSED."
