#!/usr/bin/env python3
"""Step 0 prior-art pin for IQOQI OQP #35 Phase 3 (Live Huber-Wyderka Table D in {5,7,8,9,11}, n <= 26).

Fetches and pins:
  1. Live Huber-Wyderka Table of AME states (every (n, D) entry + update date + SHA-256).
  2. Live IQOQI Open Quantum Problem #35 page (excerpt + SHA-256).
  3. Live concurrent GitHub repository mizopl/clss-quantum-ame-mds (repo metadata, certificate list,
     and live ame_table_n2_to_20_status_and_estimates.json SHA-256 + open-cell statuses).
  4. Key 2013-2026 arXiv papers on AME states, Hermitian self-dual MDS codes, and AG quantum codes.
  5. Dynamically derived huber_wyderka_status and unresolved_in_pinned_sources for every target
     cell in D in {5, 7, 8, 9, 11}, n <= 26, strictly disjoint from Phase 1, Phase 2, Huber-Wyderka,
     2609.11796v2, Grassl-Rotteler, Pandya, mizopl, Jin-Xing, and Lin Sok.

Writes deterministic, LF-only JSON to data/oqp35_ame_phase3/prior_art_pin.json.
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
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame_phase3"
OUT_PATH = DATA_DIR / "prior_art_pin.json"

HUBER_URL = "https://www.tp.nt.uni-siegen.de/+fhuber/ame.html"
IQOQI_URL = "https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/"
MIZOPL_API_REPO_URL = "https://api.github.com/repos/mizopl/clss-quantum-ame-mds"
MIZOPL_API_CERTS_URL = "https://api.github.com/repos/mizopl/clss-quantum-ame-mds/contents/certificates"
MIZOPL_TABLE_URL = (
    "https://raw.githubusercontent.com/mizopl/clss-quantum-ame-mds/main/"
    "certificates/ame_table_n2_to_20_status_and_estimates.json"
)
USER_AGENT = "qc-lab-oqp35-phase3-prior-art-pin/1.0"

TARGET_CELLS: list[tuple[int, int]] = [
    (16, 5),
    (16, 7),
    (19, 7),
    (20, 7),
    (16, 8),
    (18, 8),
    (19, 8),
    (20, 8),
    (19, 9),
    (20, 9),
    (21, 9),
    (22, 9),
    (23, 11),
    (24, 11),
    (25, 11),
    (26, 11),
]

ARXIV_PAPERS: list[dict[str, str]] = [
    {
        "arxiv_id": "1311.3009",
        "role": "Jin-Xing quantum MDS codes from Hermitian self-orthogonal codes (d <= q+1; no target open cells)",
    },
    {
        "arxiv_id": "1502.05267",
        "role": "Grassl-Rotteler QMDS over small fields (even q reaches n <= q+2; odd q <= 2q sparse; no target open cells)",
    },
    {
        "arxiv_id": "1907.07733",
        "role": "Huber-Grassl QMDS length bounds and shadow inequalities",
    },
    {
        "arxiv_id": "2105.00513",
        "role": "Lin Sok optimal linear codes with Hermitian hulls from algebraic curves (no target open cells)",
    },
    {
        "arxiv_id": "2110.00769",
        "role": "Lin Sok quantum stabilizer codes from Hermitian self-orthogonal AG codes (no target open cells)",
    },
    {
        "arxiv_id": "2508.04777",
        "role": "Rajchel-Mieldzioc et al. RoPP 2026 AME survey",
    },
    {
        "arxiv_id": "2602.06377",
        "role": "Zhao-Ma complete classification of Hermitian self-dual GRS codes",
    },
    {
        "arxiv_id": "2608.05781",
        "role": "Bevins-Bidav [12,6,7]_25, [18,9,10]_121, [18,9,10]_169 -> AME(12,5), AME(17/18,11/13)",
    },
    {
        "arxiv_id": "2609.11796",
        "role": "Hontarenko-Zyczkowski stabilizer AME(N, q) for odd prime powers q >= 3, 2 <= N <= 2q (covers AME(15..18, 9) and AME(19..22, 11); leaves N > 2q and even q=8 at N=16 open)",
    },
    {
        "arxiv_id": "2611.17216",
        "role": "Palash Pandya explicit AME states in dimensions 2q (twice odd prime power); no prime-power D in {5,7,8,9,11} target cells",
    },
    {
        "arxiv_id": "2612.00509",
        "role": "Palash Pandya generalized coupling constructions; no prime-power D in {5,7,8,9,11} target cells",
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
        "abstract_excerpt": _clean(abst_m)[:420],
    }


def derive_cell_statuses(
    huber: dict[str, Any],
    mizopl_table: dict[str, Any],
) -> list[dict[str, Any]]:
    """Dynamically derive Huber-Wyderka, 2609.11796v2, and mizopl statuses for all target cells."""
    by_dim = huber["by_dimension"]
    miz_tbl = mizopl_table.get("table", {})
    out: list[dict[str, Any]] = []
    for n, d in TARGET_CELLS:
        slot = by_dim.get(str(d), {"yes": [], "unknown_explicit": [], "no": []})
        yes_set = set(slot.get("yes", []))
        unk_set = set(slot.get("unknown_explicit", []))
        no_map = {item["n"]: item["status"] for item in slot.get("no", [])}
        if n in yes_set:
            hw_status = "yes"
        elif n in no_map:
            hw_status = f"no:{no_map[n]}"
        elif n in unk_set:
            hw_status = "open_explicit_unknown"
        else:
            hw_status = "open_absent"

        # 2609.11796v2 Theorem: odd prime powers q >= 3, 2 <= N <= 2q
        covered_2609 = (d % 2 == 1) and (2 <= n <= 2 * d)

        # mizopl table covers n <= 20
        miz_entry = miz_tbl.get(str(n), {}).get(str(d))
        if miz_entry is None:
            miz_status = "outside_scope_n_gt_20" if n > 20 else "absent"
            miz_open = True
            miz_note = ""
        else:
            raw_st = str(miz_entry.get("status", "")).upper()
            miz_status = raw_st
            miz_open = raw_st != "EXISTS"
            miz_note = str(miz_entry.get("source", ""))

        unresolved = (hw_status.startswith("open")) and (not covered_2609) and miz_open
        out.append(
            {
                "cell": f"AME({n}, {d})",
                "n": n,
                "D": d,
                "relation_to_2q": f"2q+{n - 2 * d}" if n > 2 * d else (f"2q" if n == 2 * d else f"2q-{2 * d - n}"),
                "huber_wyderka_status": hw_status,
                "covered_by_2609_11796v2": covered_2609,
                "mizopl_status": miz_status,
                "mizopl_note": miz_note,
                "unresolved_in_pinned_sources": unresolved,
            }
        )
    return out


def build_pin() -> dict[str, Any]:
    now_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    hw_status, hw_bytes = fetch_url(HUBER_URL)
    require(hw_status == 200, f"Huber-Wyderka fetch failed: HTTP {hw_status}")
    hw_sha = hashlib.sha256(hw_bytes).hexdigest()
    huber = parse_huber_table(hw_bytes.decode("utf-8", errors="replace"))
    huber["http_status"] = hw_status
    huber["html_sha256"] = hw_sha
    huber["html_bytes"] = len(hw_bytes)

    iq_status, iq_bytes = fetch_url(IQOQI_URL)
    require(iq_status == 200, f"IQOQI fetch failed: HTTP {iq_status}")
    iq_text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html_mod.unescape(iq_bytes.decode("utf-8", errors="replace")))).strip()

    mz_repo_status, mz_repo_bytes = fetch_url(MIZOPL_API_REPO_URL)
    require(mz_repo_status == 200, f"mizopl repo fetch failed: HTTP {mz_repo_status}")
    mz_repo = json.loads(mz_repo_bytes.decode("utf-8"))

    mz_certs_status, mz_certs_bytes = fetch_url(MIZOPL_API_CERTS_URL)
    require(mz_certs_status == 200, f"mizopl certs fetch failed: HTTP {mz_certs_status}")
    mz_certs = json.loads(mz_certs_bytes.decode("utf-8"))
    mz_cert_names = sorted(str(item["name"]) for item in mz_certs if isinstance(item, dict) and "name" in item)

    mz_tbl_status, mz_tbl_bytes = fetch_url(MIZOPL_TABLE_URL)
    require(mz_tbl_status == 200, f"mizopl table fetch failed: HTTP {mz_tbl_status}")
    mz_table = json.loads(mz_tbl_bytes.decode("utf-8"))

    arxiv_records: list[dict[str, str]] = []
    for spec in ARXIV_PAPERS:
        aid = spec["arxiv_id"]
        st, raw = fetch_url(f"https://arxiv.org/abs/{aid}")
        require(st == 200, f"arXiv fetch failed for {aid}: HTTP {st}")
        rec = parse_arxiv_abs(aid, raw.decode("utf-8", errors="replace"))
        rec["role"] = spec["role"]
        rec["abs_sha256"] = hashlib.sha256(raw).hexdigest()
        arxiv_records.append(rec)
        time.sleep(0.25)

    target_statuses = derive_cell_statuses(huber, mz_table)
    require(
        all(item["unresolved_in_pinned_sources"] for item in target_statuses),
        "At least one Phase 3 target cell is no longer unresolved in pinned live sources",
    )

    huber_summary_dims = {
        str(d): huber["by_dimension"].get(str(d), {})
        for d in (5, 7, 8, 9, 11)
    }

    return {
        "schema_version": "oqp35_ame_phase3_prior_art_pin_v1",
        "pinned_at_utc": now_utc,
        "problem": "IQOQI Open Quantum Problem #35 — Phase 3 Live Huber-Wyderka Table (D in {5, 7, 8, 9, 11}, n <= 26)",
        "non_overlap_boundaries": {
            "phase1_note": "docs/oqp35_ame_open_cases_note.md (AME(21,16), AME(19/21/23, 2q) coupled, AME(15/17,8), AME(19,16))",
            "phase2_note": "docs/oqp35_ame_phase2_note.md (AME(22..28, 16) via elliptic/hyperelliptic AG codes; D = 16 excluded from Phase 3)",
            "hontarenko_zyczkowski_2609_11796v2": "Covers odd prime powers q >= 3, 2 <= N <= 2q (including AME(15..18, 9) and AME(19..22, 11)); disjoint from all Phase 3 targets",
            "mizopl_clss_quantum_ame_mds": "Covers selected cells up to n <= 20; all Phase 3 targets verified OPEN or n > 20 in live table JSON",
        },
        "huber_wyderka_live": {
            "url": HUBER_URL,
            "http_status": huber["http_status"],
            "table_updated": huber["table_updated"],
            "entry_count": huber["entry_count"],
            "html_sha256": huber["html_sha256"],
            "html_bytes": huber["html_bytes"],
            "target_dimensions_summary": huber_summary_dims,
        },
        "iqoqi_oqp35_live": {
            "url": IQOQI_URL,
            "http_status": iq_status,
            "html_sha256": hashlib.sha256(iq_bytes).hexdigest(),
            "excerpt": iq_text[:500],
        },
        "mizopl_live": {
            "repo_url": "https://github.com/mizopl/clss-quantum-ame-mds",
            "pushed_at": str(mz_repo.get("pushed_at", "")),
            "default_branch": str(mz_repo.get("default_branch", "")),
            "certificate_file_count": len(mz_cert_names),
            "certificate_files": mz_cert_names,
            "table_url": MIZOPL_TABLE_URL,
            "table_sha256": hashlib.sha256(mz_tbl_bytes).hexdigest(),
            "max_n_covered": 20,
        },
        "arxiv_papers": arxiv_records,
        "target_cell_statuses": target_statuses,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Pin live Step 0 prior art for OQP #35 Phase 3.")
    parser.add_argument("--out", type=Path, default=OUT_PATH, help="Output JSON path")
    args = parser.parse_args()
    pin = build_pin()
    text = json.dumps(pin, indent=2, sort_keys=False) + "\n"
    _atomic_write_text_no_symlink(args.out, text)
    print(f"Wrote Phase 3 Step 0 prior-art pin to {args.out} ({len(pin['target_cell_statuses'])} target cells verified OPEN).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
