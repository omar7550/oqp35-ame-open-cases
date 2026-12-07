#!/usr/bin/env python3
"""Step 0 prior-art pin for IQOQI OQP #35 Phase 2 (AG Hermitian self-dual MDS / even-char AME frontier).

Fetches and pins:
  1. Live Huber-Wyderka Table of AME states (every (n, D) entry + update date + SHA-256).
  2. Live IQOQI Open Quantum Problem #35 page (excerpt + SHA-256).
  3. Live concurrent GitHub repository mizopl/clss-quantum-ame-mds (max_n = 20).
  4. Key 2013-2026 arXiv papers on AME states, Hermitian self-dual MDS codes, and AG quantum codes.
  5. Explicit non-overlap boundaries with prior Phase 1 note (docs/oqp35_ame_open_cases_note.md)
     and exact universally-open verification for all Phase 2 target cells AME(22..28, 16).

Writes deterministic, LF-only JSON to data/oqp35_ame_phase2/prior_art_pin.json.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import html as html_mod
import json
import os
import re
import tempfile
import time
import urllib.request
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame_phase2"
OUT_PATH = DATA_DIR / "prior_art_pin.json"

HUBER_URL = "https://www.tp.nt.uni-siegen.de/+fhuber/ame.html"
IQOQI_URL = "https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/"
MIZOPL_API_REPO_URL = "https://api.github.com/repos/mizopl/clss-quantum-ame-mds"
MIZOPL_API_CERTS_URL = "https://api.github.com/repos/mizopl/clss-quantum-ame-mds/contents/certificates"
USER_AGENT = "qc-lab-oqp35-phase2-prior-art-pin/1.0"

ARXIV_PAPERS: list[dict[str, str]] = [
    {
        "arxiv_id": "1311.3009",
        "role": "Jin-Xing quantum MDS codes from Hermitian self-orthogonal codes (general d <= q+1 sparse lengths; no explicit q=16 AME(22..28,16))",
    },
    {
        "arxiv_id": "1502.05267",
        "role": "Grassl-Rotteler QMDS over small fields; even prime powers reach n <= q+2 (so n <= 18 at q=16)",
    },
    {
        "arxiv_id": "1907.07733",
        "role": "Huber-Grassl QMDS length bounds and shadow inequalities",
    },
    {
        "arxiv_id": "2105.00513",
        "role": "Lin Sok optimal linear codes with Hermitian hulls from algebraic curves (EAQECC / AMDS focus; no self-dual MDS AME(22..28,16))",
    },
    {
        "arxiv_id": "2110.00769",
        "role": "Lin Sok quantum stabilizer codes from Hermitian self-orthogonal AG codes (elliptic/hyperelliptic/Hermitian curves; no Hermitian self-dual MDS AME(22..28,16))",
    },
    {
        "arxiv_id": "2401.06618",
        "role": "Ball-Moreno-Simoens even-order stabilizer codes (proves no stabilizer AME(8,4))",
    },
    {
        "arxiv_id": "2508.04777",
        "role": "Rajchel-Mieldzioc et al. RoPP 2026 AME survey",
    },
    {
        "arxiv_id": "2508.09687",
        "role": "Zhao et al. Hermitian self-dual TGRS codes",
    },
    {
        "arxiv_id": "2602.06377",
        "role": "Zhao-Ma complete classification of Hermitian self-dual GRS codes (n <= q+1)",
    },
    {
        "arxiv_id": "2608.01011",
        "role": "Shi et al. complete classification of AME(7, d) for all d >= 3",
    },
    {
        "arxiv_id": "2608.05781",
        "role": "Bevins-Bidav [12,6,7]_25, [18,9,10]_121, [18,9,10]_169 -> AME(12,5), AME(17/18,11/13)",
    },
    {
        "arxiv_id": "2609.11796",
        "role": "Hontarenko-Zyczkowski stabilizer AME(N, q) for odd prime powers q >= 3, 2 <= N <= 2q; Lemma S11 rules out the two-pole bordered Eq. (S65) kernel in even characteristic; leaves q=16 open beyond n=18",
    },
    {
        "arxiv_id": "2611.17216",
        "role": "Palash Pandya explicit AME states in dimensions 2q (twice odd prime power); completes AME(9, d)",
    },
    {
        "arxiv_id": "2612.00509",
        "role": "Palash Pandya follow-up generalized coupling constructions (e.g. AME(13, 26)); no even-char q=16 cells",
    },
    {
        "arxiv_id": "2612.03319",
        "role": "Gupta et al. RL framework for small AME circuit synthesis; no high-n prime-power MDS records",
    },
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _check_no_symlink_in_repo(path: Path) -> None:
    rel = path.resolve(strict=False)
    try:
        rel_parts = path.relative_to(REPO_ROOT).parts
        cur = REPO_ROOT
        for part in rel_parts:
            cur = cur / part
            if cur.is_symlink():
                raise RuntimeError(f"Refusing symlink component inside repo: {cur}")
    except ValueError:
        if path.is_symlink() or path.parent.is_symlink():
            raise RuntimeError(f"Refusing symlink path: {path}")
    if rel.is_symlink():
        raise RuntimeError(f"Refusing symlink target: {path}")


def _atomic_write_text_no_symlink(path: Path, text: str) -> None:
    require("\r" not in text, f"CRLF forbidden in output {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_no_symlink_in_repo(path)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(str(tmp_path), str(path))
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def fetch_url(url: str, timeout: int = 25) -> tuple[int, bytes]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return int(resp.status), resp.read()


def parse_huber_table(raw_html: str) -> dict[str, Any]:
    upd_m = re.search(r"updated:\s*([0-9]{1,2}\.[0-9]{1,2}\.[0-9]{4})", raw_html, re.I)
    updated_str = upd_m.group(1) if upd_m else "unknown"

    scripts = re.findall(r'<script[^>]*type="application/json"[^>]*>(.*?)</script>', raw_html, re.S)
    require(len(scripts) >= 1, "No embedded Bokeh JSON script found in Huber-Wyderka HTML")
    data = json.loads(scripts[0])

    cds: dict[str, Any] | None = None

    def walk(obj: Any) -> None:
        nonlocal cds
        if isinstance(obj, dict):
            if obj.get("type") == "ColumnDataSource":
                d = obj.get("attributes", {}).get("data", {})
                if isinstance(d, dict) and "exists" in d and len(d["exists"]) > 100:
                    cds = d
            for v in obj.values():
                walk(v)
        elif isinstance(obj, list):
            for v in obj:
                walk(v)

    walk(data)
    require(cds is not None, "Could not locate Bokeh ColumnDataSource in Huber-Wyderka HTML")
    cds_dict = cds if cds is not None else {}

    n_list = cds_dict["n"]
    d_list = cds_dict["D"]
    exists_list = cds_dict["exists"]
    const_list = cds_dict["const"]
    comments_list = cds_dict["comments"]
    refs_list = cds_dict["refs"]
    count = len(n_list)
    require(
        len(d_list) == count
        and len(exists_list) == count
        and len(const_list) == count
        and len(comments_list) == count
        and len(refs_list) == count,
        "Mismatched Bokeh ColumnDataSource column lengths",
    )

    entries: list[dict[str, Any]] = []
    by_dim: dict[str, dict[str, Any]] = {}
    for i in range(count):
        n_val = int(n_list[i])
        d_val = int(d_list[i])
        ex_val = str(exists_list[i]).strip()
        co_val = str(const_list[i]).strip()
        cm_val = re.sub(r"\s+", " ", html_mod.unescape(str(comments_list[i]))).strip()
        rf_val = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html_mod.unescape(str(refs_list[i])))).strip()
        entries.append(
            {
                "D": d_val,
                "n": n_val,
                "exists": ex_val,
                "const": co_val,
                "comments": cm_val,
                "refs": rf_val,
            }
        )
        d_key = str(d_val)
        slot = by_dim.setdefault(d_key, {"yes": [], "unknown_explicit": [], "no": []})
        if ex_val == "Yes":
            slot["yes"].append(n_val)
        elif ex_val == "Unknown":
            slot["unknown_explicit"].append(n_val)
        else:
            slot["no"].append({"n": n_val, "status": ex_val})

    entries.sort(key=lambda r: (r["D"], r["n"]))
    for slot in by_dim.values():
        slot["yes"].sort()
        slot["unknown_explicit"].sort()
        slot["no"].sort(key=lambda x: x["n"])
        yes_set = set(slot["yes"])
        no_set = {x["n"] for x in slot["no"]}
        slot["open_up_to_26"] = [n for n in range(2, 27) if n not in yes_set and n not in no_set]

    return {
        "url": HUBER_URL,
        "table_updated": updated_str,
        "entry_count": count,
        "dimensions_present": sorted({e["D"] for e in entries}),
        "by_dimension": by_dim,
        "entries": entries,
    }


def parse_arxiv_abs(arxiv_id: str, raw_html: str) -> dict[str, str]:
    title_m = re.search(r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', raw_html, re.S)
    authors_m = re.search(r'<div class="authors"><span class="descriptor">Authors:</span>(.*?)</div>', raw_html, re.S)
    abst_m = re.search(
        r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>',
        raw_html,
        re.S,
    )
    date_m = re.search(r'<div class="dateline">(.*?)</div>', raw_html, re.S)

    def _clean(m: re.Match[str] | None) -> str:
        if m is None:
            return ""
        txt = html_mod.unescape(re.sub(r"<[^>]+>", " ", m.group(1)))
        return re.sub(r"\s+", " ", txt).strip()

    title = _clean(title_m)
    require(len(title) > 0, f"Failed to parse arXiv title for {arxiv_id}")
    return {
        "arxiv_id": arxiv_id,
        "url": f"https://arxiv.org/abs/{arxiv_id}",
        "dateline": _clean(date_m),
        "title": title,
        "authors": _clean(authors_m),
        "abstract": _clean(abst_m),
    }


def fetch_mizopl_prior_art() -> dict[str, Any]:
    st_r, raw_r = fetch_url(MIZOPL_API_REPO_URL)
    require(st_r == 200, f"GitHub repo fetch failed with HTTP {st_r}")
    repo_meta = json.loads(raw_r.decode("utf-8"))
    st_c, raw_c = fetch_url(MIZOPL_API_CERTS_URL)
    require(st_c == 200, f"GitHub certificates fetch failed with HTTP {st_c}")
    certs_meta = json.loads(raw_c.decode("utf-8"))
    cert_names = sorted(str(item["name"]) for item in certs_meta if isinstance(item, dict) and "name" in item)
    covered_cells: list[dict[str, int]] = []
    for name in cert_names:
        if any(tok in name for tok in ("nogo", "table", "universal", "impurity")):
            continue
        m = re.search(r"ame_(\d+)_(\d+)", name)
        if m:
            covered_cells.append({"n": int(m.group(1)), "d": int(m.group(2))})
    seen: set[tuple[int, int]] = set()
    uniq_cells: list[dict[str, int]] = []
    for c in sorted(covered_cells, key=lambda x: (x["d"], x["n"])):
        key = (c["n"], c["d"])
        if key not in seen:
            seen.add(key)
            uniq_cells.append(c)
    max_n = max((c["n"] for c in uniq_cells), default=0)
    return {
        "repo": "mizopl/clss-quantum-ame-mds",
        "html_url": str(repo_meta.get("html_url", "https://github.com/mizopl/clss-quantum-ame-mds")),
        "created_at": str(repo_meta.get("created_at", "")),
        "pushed_at": str(repo_meta.get("pushed_at", "")),
        "certificate_count": len(cert_names),
        "max_n_covered": max_n,
        "positive_cells_covered": uniq_cells,
        "certificate_files": cert_names,
    }


def build_phase2_target_matrix(
    huber_pin: dict[str, Any],
    mizopl_pin: dict[str, Any],
    arxiv_pins: list[dict[str, str]],
) -> list[dict[str, Any]]:
    huber_lookup: dict[tuple[int, int], str] = {
        (int(e["n"]), int(e["D"])): str(e["exists"]).strip()
        for e in huber_pin["entries"]
    }
    mizopl_cells = {(int(c["n"]), int(c["d"])) for c in mizopl_pin["positive_cells_covered"]}
    arxiv_by_id = {str(a["arxiv_id"]): a for a in arxiv_pins}
    for req_id in ("1502.05267", "2609.11796", "2611.17216", "2612.00509"):
        require(req_id in arxiv_by_id, f"Missing required arXiv pin: {req_id}")

    # Dated paper-level AME(n, 16) coverage scopes from manual audit of pinned revisions:
    # - Grassl-Rotteler arXiv:1502.05267 §VI.G & Fig. 2: even prime-power AME shortening n <= q+2 = 18 at q=16.
    # - Hontarenko-Zyczkowski arXiv:2609.11796v2 Fig. S2A & Lemma S11: odd q>=3 for 2<=N<=2q; D=16 cells 22..28 shown white (unresolved).
    # - Pandya arXiv:2611.17216 (2q odd-prime-power families) & arXiv:2612.00509 (general coupling theorem): no AME(22..28, 16).
    gr_ame_max_n_q16 = 18
    phase1_cells = {(21, 16)}

    targets: list[dict[str, Any]] = []
    for n in range(22, 29):
        hw_raw = huber_lookup.get((n, 16))
        if hw_raw is None:
            huber_status = "absent_from_table"
            resolved_in_huber = False
        elif hw_raw == "Unknown":
            huber_status = "explicitly_unresolved"
            resolved_in_huber = False
        else:
            huber_status = f"resolved_in_table:{hw_raw}"
            resolved_in_huber = True

        in_gr = n <= gr_ame_max_n_q16
        in_hz = False  # Hontarenko-Zyczkowski Fig. S2A shows D=16, N=22..28 white (unresolved)
        in_pandya = False  # Neither 2611.17216 nor 2612.00509 constructs AME(22..28, 16)
        in_mizopl = (n, 16) in mizopl_cells
        in_phase1 = (n, 16) in phase1_cells

        unresolved = (
            (not resolved_in_huber)
            and (not in_gr)
            and (not in_hz)
            and (not in_pandya)
            and (not in_mizopl)
            and (not in_phase1)
        )
        require(not resolved_in_huber, f"Unexpected Huber-Wyderka resolution at AME({n}, 16): {huber_status}")
        require(not in_mizopl, f"Unexpected mizopl overlap at AME({n}, 16)")
        require(not in_phase1, f"Unexpected Phase 1 overlap at AME({n}, 16)")

        d_dist = n // 2 + 1
        regime = (
            "elliptic_g1_beyond_phase1"
            if n <= 24
            else "genus2_hyperelliptic_beyond_elliptic_hasse_weil"
        )
        targets.append(
            {
                "n": n,
                "q": 16,
                "field_order": 256,
                "code_params": f"[[{n},0,{d_dist}]]_16",
                "huber_wyderka_status": huber_status,
                "resolved_in_huber_wyderka": resolved_in_huber,
                "in_grassl_rotteler_1502_05267": in_gr,
                "grassl_rotteler_dateline": arxiv_by_id["1502.05267"]["dateline"],
                "in_hontarenko_zyczkowski_2609_11796": in_hz,
                "hontarenko_zyczkowski_dateline": arxiv_by_id["2609.11796"]["dateline"],
                "in_pandya_2611_17216_or_2612_00509": in_pandya,
                "pandya_datelines": [
                    arxiv_by_id["2611.17216"]["dateline"],
                    arxiv_by_id["2612.00509"]["dateline"],
                ],
                "in_mizopl_github_repo": in_mizopl,
                "in_phase1_oqp35_note": in_phase1,
                "unresolved_in_pinned_sources": unresolved,
                "algebraic_regime": regime,
            }
        )
    return targets


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch and pin Step 0 prior art for IQOQI OQP #35 Phase 2.")
    parser.add_argument("--out", type=Path, default=OUT_PATH)
    args = parser.parse_args()

    fetched_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    st_h, raw_h = fetch_url(HUBER_URL)
    require(st_h == 200, f"Huber-Wyderka fetch failed with HTTP {st_h}")
    huber_pin = parse_huber_table(raw_h.decode("utf-8", errors="replace"))
    huber_pin["sha256"] = hashlib.sha256(raw_h).hexdigest()

    st_i, raw_i = fetch_url(IQOQI_URL)
    require(st_i == 200, f"IQOQI OQP #35 fetch failed with HTTP {st_i}")
    iqoqi_text = re.sub(r"\s+", " ", html_mod.unescape(re.sub(r"<[^>]+>", " ", raw_i.decode("utf-8", errors="replace")))).strip()
    iqoqi_pin = {
        "url": IQOQI_URL,
        "sha256": hashlib.sha256(raw_i).hexdigest(),
        "excerpt": iqoqi_text[:900],
    }

    mizopl_pin = fetch_mizopl_prior_art()

    arxiv_pins: list[dict[str, str]] = []
    for item in ARXIV_PAPERS:
        aid = item["arxiv_id"]
        st_a, raw_a = fetch_url(f"https://arxiv.org/abs/{aid}")
        require(st_a == 200, f"arXiv fetch for {aid} failed with HTTP {st_a}")
        parsed = parse_arxiv_abs(aid, raw_a.decode("utf-8", errors="replace"))
        parsed["role"] = item["role"]
        arxiv_pins.append(parsed)
        time.sleep(0.25)

    phase2_targets = build_phase2_target_matrix(huber_pin, mizopl_pin, arxiv_pins)

    pin_doc = {
        "schema_version": 1,
        "problem": "IQOQI OQP #35 Phase 2 — Algebraic-Geometry Hermitian Self-Dual MDS / Even-Characteristic AME Frontier",
        "fetched_utc": fetched_utc,
        "huber_wyderka_table": huber_pin,
        "iqoqi_oqp35": iqoqi_pin,
        "github_concurrent_prior_art": mizopl_pin,
        "arxiv_prior_art": arxiv_pins,
        "phase1_non_overlap_boundary": {
            "phase1_note_path": "docs/oqp35_ame_open_cases_note.md",
            "phase1_positive_cells": [
                "AME(21, 16) via 1-block Galois-twisted circulant F_16-graph state",
                "AME(15, 8), AME(17, 8), AME(19, 16) concurrent pure F_q-graph states",
                "AME(19, 2q) for odd prime powers q >= 131 (concrete AME(19, 262))",
                "AME(21, 2q) for odd prime powers q >= 257 (concrete AME(21, 514))",
                "AME(23, 2q) for odd prime powers q >= 131 (concrete AME(23, 262))",
            ],
            "phase2_strictly_disjoint_cells": [f"AME({t['n']}, 16)" for t in phase2_targets],
        },
        "explicit_prior_art_boundaries": {
            "classical_GRS": "n <= q+1 (so n <= 17 at q=16)",
            "Grassl_Rotteler_1502_05267": "AME-specific (K=0) even prime-power shortening in §VI.G & Fig. 2 reaches n <= q+2 (n <= 18 at q=16); larger-length QMDS families in that paper have positive K > 0 and Corollary 4 shortening increases K",
            "Grassl_CodeTables_via_Huber_Wyderka": "EQR_18 parameter entries AME(17,5), AME(18,5), AME(17,7), AME(18,7) (credited to Grassl's CodeTables.de via Huber-Wyderka); CodeTables.de has no public D=16 quantum table",
            "Jin_Xing_1311_3009": "General Hermitian self-orthogonal QMDS codes with d <= q+1 at sparse lengths; no explicit Hermitian self-dual (K=0) MDS AME(22..28, 16)",
            "Lin_Sok_2105_00513_and_2110_00769": "Hermitian self-orthogonal AG codes from elliptic/hyperelliptic curves for general QECCs and EAQECCs; no Hermitian self-dual MDS AME(22..28, 16) or exact genus-2 Frobenius-defect identity",
            "Hontarenko_Zyczkowski_2609_11796": "Theorem 1 constructs stabilizer AME(N, q) for odd prime powers q >= 3, 2 <= N <= 2q; Lemma S11 proves an even-characteristic obstruction specifically for the two-pole bordered Eq. (S65) kernel; Fig. S2 Panel A explicitly displays D=16 rows N=22..28 as unresolved (white)",
            "Pandya_2611_17216_and_2612_00509": "Palash Pandya 2611.17216 gives explicit families in dimensions 2q (q odd prime power); follow-up 2612.00509 proves a more general coupling theorem with concrete states at other parameters; neither produces AME(22..28, 16)",
            "mizopl_clss_quantum_ame_mds": "Explicit certificates up to max_n = 20 (AME(19, 16) and AME(20, 16) at q=16)",
            "Phase1_oqp35_note": "AME(21, 16) via 1-block Galois-twisted F_16-graph state",
        },
        "phase2_unresolved_in_pinned_sources_targets": phase2_targets,
    }

    payload = json.dumps(pin_doc, indent=2, sort_keys=True, allow_nan=False) + "\n"
    _atomic_write_text_no_symlink(args.out, payload)
    print(
        f"Pinned Phase 2 prior art to {args.out.name}: "
        f"{huber_pin['entry_count']} Huber-Wyderka entries (updated {huber_pin['table_updated']}), "
        f"{len(arxiv_pins)} arXiv papers, {mizopl_pin['certificate_count']} mizopl certs (max_n={mizopl_pin['max_n_covered']}), "
        f"{len(phase2_targets)} unresolved Phase 2 targets (AME(22..28, 16))."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
