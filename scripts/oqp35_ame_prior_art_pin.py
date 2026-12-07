#!/usr/bin/env python3
"""Step 0 prior-art pin for IQOQI OQP #35 / Huber-Wyderka AME(n, d) open cases.

Fetches and pins:
  1. Live Huber-Wyderka Table of AME states (every (n, D) entry + update date).
  2. Live IQOQI Open Quantum Problem #35 page.
  3. Key 2015-2026 arXiv papers on AME states and Hermitian self-dual MDS codes.
  4. Filtered list of genuinely open prime-power (n, q) target cells after
     excluding every entry solved in Huber-Wyderka OR any 2024-2026 paper.

Writes deterministic, LF-only JSON to data/oqp35_ame/prior_art_pin.json.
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
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame"
OUT_PATH = DATA_DIR / "prior_art_pin.json"

HUBER_URL = "https://www.tp.nt.uni-siegen.de/+fhuber/ame.html"
IQOQI_URL = "https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/"
MIZOPL_API_REPO_URL = "https://api.github.com/repos/mizopl/clss-quantum-ame-mds"
MIZOPL_API_CERTS_URL = "https://api.github.com/repos/mizopl/clss-quantum-ame-mds/contents/certificates"
USER_AGENT = "oqp35-ame-prior-art-pin/1.0"

ARXIV_PAPERS: list[dict[str, str]] = [
    {
        "arxiv_id": "1502.05267",
        "role": "Grassl-Rotteler QMDS over small fields (shortening from q^2+1 / q^2+2)",
    },
    {
        "arxiv_id": "1907.07733",
        "role": "Huber-Grassl QMDS length bounds and shadow inequalities",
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
        "role": "Hontarenko-Zyczkowski stabilizer AME(N, q) for ALL odd prime powers q >= 3, 2 <= N <= 2q; explicitly leaves even char q=2^r >= 8 (e.g. AME(16,8)) open",
    },
    {
        "arxiv_id": "2611.17216",
        "role": "Pandya explicit AME states in dimensions 2q (twice odd prime power); completes AME(9, d)",
    },
    {
        "arxiv_id": "2612.00509",
        "role": "Pandya follow-up generalized coupling constructions (e.g. AME(13, 26)); no positive Tier-1 cells",
    },
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _atomic_write_text_no_symlink(path: Path, text: str) -> None:
    require("\r" not in text, f"CRLF forbidden in output {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    for anc in (path.parent, path):
        if anc.is_symlink():
            raise RuntimeError(f"Refusing to write through symlink: {anc}")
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
    assert_free_cds = cds if cds is not None else {}

    n_list = assert_free_cds["n"]
    d_list = assert_free_cds["D"]
    exists_list = assert_free_cds["exists"]
    const_list = assert_free_cds["const"]
    comments_list = assert_free_cds["comments"]
    refs_list = assert_free_cds["refs"]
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
        slot = by_dim.setdefault(
            d_key,
            {"yes": [], "unknown_explicit": [], "no": []},
        )
        if ex_val == "Yes":
            slot["yes"].append(n_val)
        elif ex_val == "Unknown":
            slot["unknown_explicit"].append(n_val)
        else:
            slot["no"].append({"n": n_val, "status": ex_val})

    entries.sort(key=lambda r: (r["D"], r["n"]))
    for d_key, slot in by_dim.items():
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
    """Fetch and pin concurrent GitHub certificate repository mizopl/clss-quantum-ame-mds."""
    st_r, raw_r = fetch_url(MIZOPL_API_REPO_URL)
    require(st_r == 200, f"GitHub repo fetch failed with HTTP {st_r}")
    repo_meta = json.loads(raw_r.decode("utf-8"))
    st_c, raw_c = fetch_url(MIZOPL_API_CERTS_URL)
    require(st_c == 200, f"GitHub certificates fetch failed with HTTP {st_c}")
    certs_meta = json.loads(raw_c.decode("utf-8"))
    cert_names = sorted(str(item["name"]) for item in certs_meta if isinstance(item, dict) and "name" in item)
    # Extract concrete positive (n, d) certificates present in mizopl (excluding nogo/table/universal files)
    covered_cells: list[dict[str, int]] = []
    for name in cert_names:
        if "nogo" in name or "table" in name or "universal" in name or "impurity" in name:
            continue
        m = re.match(r"^ame_(\d+)_(\d+)_", name)
        if m:
            covered_cells.append({"n": int(m.group(1)), "d": int(m.group(2))})
    covered_cells.sort(key=lambda c: (c["d"], c["n"]))
    return {
        "repo": "mizopl/clss-quantum-ame-mds",
        "html_url": str(repo_meta.get("html_url", "https://github.com/mizopl/clss-quantum-ame-mds")),
        "created_at": str(repo_meta.get("created_at", "")),
        "pushed_at": str(repo_meta.get("pushed_at", "")),
        "certificate_count": len(cert_names),
        "max_n_covered": max((c["n"] for c in covered_cells), default=0),
        "certificate_files": cert_names,
        "positive_cells_covered": covered_cells,
        "scope_note": (
            "Independent GitHub certificate repository covering selected cells up to n <= 20 "
            "(including AME(15,8), AME(17,8), AME(19,16), AME(20,16)); leaves all n >= 21 open."
        ),
    }


def compute_genuinely_open_prime_power_targets(
    huber: dict[str, Any],
    mizopl: dict[str, Any],
) -> list[dict[str, Any]]:
    """Filter prime-power (n, q) cells against Huber-Wyderka, 2015-2026 arXiv papers, and mizopl."""
    by_dim = huber["by_dimension"]
    mizopl_set = {(c["n"], c["d"]) for c in mizopl.get("positive_cells_covered", [])}

    # Papers' proved cells NOT yet reflected in Huber-Wyderka:
    # - Classical GRS Hermitian self-dual MDS: all even n <= q (hence all AME(n, q) for n <= q).
    # - arXiv:1502.05267 (Grassl-Rotteler, dimension16.pdf): q = 16 up to n = 18.
    # - arXiv:2609.11796 (Hontarenko-Zyczkowski, Nov 2026): ALL odd prime powers q >= 3, 2 <= N <= 2q;
    #   AME_table_extended.pdf Panel A lists d = 16, N = 19..34 as open.
    # - arXiv:2608.05781 (Bevins-Bidav, Aug 2026): (12,5), (17,11), (18,11), (17,13), (18,13).
    # - arXiv:2608.01011 (Shi et al., Aug 2026): ALL (7, d) for d >= 3.
    # - arXiv:2611.17216 (Pandya, Nov 2026): ALL (9, d) for d >= 3 and explicit (N, 2q) thresholds.
    # Stabilizer nonexistence exclusions:
    # - arXiv:2401.06618 (Ball-Moreno-Simoens): no stabilizer AME(8, 4).
    # - Danielsen (2012): no stabilizer AME(11, 3).
    stabilizer_excluded = {(8, 4), (11, 3)}

    prime_powers = [4, 5, 7, 8, 9, 11, 16]
    targets: list[dict[str, Any]] = []
    for q in prime_powers:
        d_info = by_dim.get(str(q), {"yes": [], "no": []})
        yes_set = set(d_info["yes"])
        no_set = {item["n"] for item in d_info["no"]}
        if q == 16:
            # Grassl-Rotteler 1502.05267 (dimension16.pdf) proves n <= 18
            yes_set.update(range(2, 19))
        is_odd = (q % 2) == 1
        max_n = min(26, q * q + 1)
        for n in range(2, max_n + 1):
            if n <= q:
                # Classical GRS Hermitian self-dual codes cover all n <= q
                continue
            if n in yes_set or n in no_set:
                continue
            if is_odd and n <= 2 * q:
                continue
            if n == 7 and q >= 3:
                continue
            if n == 9 and q >= 3:
                continue
            if (n, q) in stabilizer_excluded:
                continue
            is_even_n = (n % 2) == 0
            k = n // 2
            in_mizopl = (n, q) in mizopl_set
            targets.append(
                {
                    "n": n,
                    "q": q,
                    "field_order": q * q,
                    "even_parent_n": n if is_even_n else n + 1,
                    "code_params": f"[{n},{k},{k + 1}]_{q * q}" if is_even_n else f"[[{n},0,{k + 1}]]_{q}",
                    "huber_status": "Open (not in Yes or No)" if q <= 11 else "Beyond Huber-Wyderka table (D <= 11); open in 2609.11796 Panel A",
                    "covered_by_2609_11796": False,
                    "in_mizopl_github_repo": in_mizopl,
                    "universally_open_all_sources": not in_mizopl,
                    "priority_tier": (
                        "tier1_universally_open_even_char"
                        if (q in (8, 16) and not in_mizopl and n <= 24)
                        else (
                            "tier1b_huber_arxiv_open_concurrent_github"
                            if (q in (8, 16) and in_mizopl)
                            else (
                                "tier2_odd_beyond_2q_or_gap"
                                if (q in (5, 7, 9, 11) and not in_mizopl and n <= 24)
                                else "tier3_other_open"
                            )
                        )
                    ),
                }
            )
    return targets


def main() -> int:
    parser = argparse.ArgumentParser(description="Pin Step 0 prior art for IQOQI OQP #35 AME open cases.")
    parser.add_argument("--output", type=Path, default=OUT_PATH, help="Output JSON path.")
    parser.add_argument("--delay", type=float, default=1.5, help="Polite delay (seconds) between arXiv fetches.")
    parser.add_argument(
        "--reuse-arxiv",
        action="store_true",
        help="Reuse previously pinned arXiv metadata from existing output JSON if all IDs match.",
    )
    args = parser.parse_args()

    fetched_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    huber_status, huber_bytes = fetch_url(HUBER_URL)
    require(huber_status == 200, f"Huber-Wyderka fetch failed with HTTP {huber_status}")
    huber_sha256 = hashlib.sha256(huber_bytes).hexdigest()
    huber_parsed = parse_huber_table(huber_bytes.decode("utf-8", errors="replace"))
    huber_parsed["sha256"] = huber_sha256

    iqoqi_status, iqoqi_bytes = fetch_url(IQOQI_URL)
    require(iqoqi_status == 200, f"IQOQI OQP #35 fetch failed with HTTP {iqoqi_status}")
    iqoqi_sha256 = hashlib.sha256(iqoqi_bytes).hexdigest()
    iqoqi_text = re.sub(r"<script.*?</script>", " ", iqoqi_bytes.decode("utf-8", errors="replace"), flags=re.S)
    iqoqi_text = re.sub(r"<style.*?</style>", " ", iqoqi_text, flags=re.S)
    iqoqi_text = re.sub(r"\s+", " ", html_mod.unescape(re.sub(r"<[^>]+>", " ", iqoqi_text))).strip()

    mizopl_info = fetch_mizopl_prior_art()

    papers_out: list[dict[str, str]] = []
    if args.reuse_arxiv and args.output.exists():
        prev = json.loads(args.output.read_text(encoding="utf-8"))
        prev_by_id = {p["arxiv_id"]: p for p in prev.get("arxiv_prior_art", [])}
        if all(spec["arxiv_id"] in prev_by_id for spec in ARXIV_PAPERS):
            for spec in ARXIV_PAPERS:
                item = dict(prev_by_id[spec["arxiv_id"]])
                item["role"] = spec["role"]
                papers_out.append(item)

    if not papers_out:
        for idx, spec in enumerate(ARXIV_PAPERS):
            if idx > 0 and args.delay > 0:
                time.sleep(args.delay)
            aid = spec["arxiv_id"]
            st, body = fetch_url(f"https://arxiv.org/abs/{aid}")
            require(st == 200, f"arXiv:{aid} fetch failed with HTTP {st}")
            parsed = parse_arxiv_abs(aid, body.decode("utf-8", errors="replace"))
            parsed["role"] = spec["role"]
            parsed["html_sha256"] = hashlib.sha256(body).hexdigest()
            papers_out.append(parsed)

    open_targets = compute_genuinely_open_prime_power_targets(huber_parsed, mizopl_info)

    pin = {
        "schema_version": 2,
        "problem": "IQOQI OQP #35 — Existence of Absolutely Maximally Entangled (AME(n, d)) pure states",
        "fetched_utc": fetched_utc,
        "iqoqi_oqp35": {
            "url": IQOQI_URL,
            "sha256": iqoqi_sha256,
            "excerpt": iqoqi_text[:900],
        },
        "huber_wyderka_table": huber_parsed,
        "arxiv_prior_art": papers_out,
        "github_concurrent_prior_art": mizopl_info,
        "explicit_exclusions_beyond_huber_table": {
            "classical_GRS": {
                "scope": "Hermitian self-dual GRS codes exist for all even n <= q, proving AME(n, q) for all n <= q.",
            },
            "arXiv:1502.05267": {
                "scope": "Grassl-Rotteler dimension16.pdf establishes AME(n, 16) up to n = 18.",
                "max_n_q16": 18,
            },
            "arXiv:2609.11796": {
                "scope": "Theorem 1 covers ALL odd prime powers q >= 3 and ALL 2 <= N <= 2q (including q = 9 at N = 15, 16, 17, 18, shown positive in Panel A and Table S3); Panel A of AME_table_extended.pdf leaves d = 8 (N >= 15) and d = 16 (N >= 19) open.",
                "newly_excluded_from_huber_open_list": [
                    {"n": 15, "q": 9},
                    {"n": 16, "q": 9},
                    {"n": 17, "q": 9},
                    {"n": 18, "q": 9},
                ],
                "lemma_s11_even_char_quote": (
                    "Lemma S11 (restricted to the two-pole bordered kernel of Eq. S65): for q_tilde = 2^r >= 8, "
                    "the analogous kernel with two conjugate simple poles and a constant border admits no choice "
                    "of parameters satisfying A A^dagger = -I. Existence of AME(2*q_tilde, q_tilde) through other "
                    "constructions is a separate open question."
                ),
            },
            "arXiv:2611.17216": {
                "scope": "Explicit AME(N, 2q) for odd prime power q via qubit-qudit branch coupling",
                "explicit_q_thresholds": {
                    "9": 5,
                    "11": 5,
                    "13": 17,
                    "15": 9,
                    "17": 67,
                    "19": 131072,
                    "21": 524288,
                    "23": 2097152,
                },
                "general_odd_N_formula": "Sufficient threshold q >= max(N, 2^(N-2)) (Corollary II.2; a sufficient existence bound, not an openness declaration below it)",
                "candidate_new_windows_below_cor_II2": {
                    "N=19": "Odd prime powers 131 <= q < 131072 (sufficient bound improved from Corollary II.2 q >= 131072; Appendix B.2 already verifies the length-18 rank-12 weight-10 HSO input)",
                    "N=21": "Odd prime powers 257 <= q < 524288 (sufficient bound improved from Corollary II.2 q >= 524288 via non-GF(4)-linear additive isotropic extension)",
                    "N=23": "Odd prime powers 131 <= q < 2097152 (sufficient bound improved from Corollary II.2 q >= 2097152; short corollary of 7-coordinate shortened Hermitian self-dual EQR_30 = [30,15,12]_4)",
                },
            },
            "arXiv:2612.00509": {
                "scope": "Generalized coupling constructions (including AME(13, 26) and large dimensions at N = 13); no positive listing of AME(21, 16), AME(19, 262), AME(21, 514), or AME(23, 262).",
            },
            "github:mizopl/clss-quantum-ame-mds": {
                "scope": "32 certificates covering selected cells up to n <= 20 (including AME(15,8), AME(17,8), AME(19,16), AME(20,16)); strictly leaves all n >= 21 open.",
                "max_n_covered": mizopl_info["max_n_covered"],
            },
            "arXiv:2401.06618": {
                "scope": "No stabilizer AME(8, 4) ([[8, 0, 5]]_4) exists",
                "excluded_stabilizer_cells": [{"n": 8, "q": 4}],
            },
            "Danielsen2012": {
                "scope": "No stabilizer AME(11, 3) exists",
                "excluded_stabilizer_cells": [{"n": 11, "q": 3}],
            },
        },
        "genuinely_open_prime_power_targets": open_targets,
    }

    payload = json.dumps(pin, indent=2, sort_keys=True) + "\n"
    _atomic_write_text_no_symlink(args.output, payload)
    print(f"Wrote {args.output} ({len(payload)} bytes)")
    print(f"Huber-Wyderka updated: {huber_parsed['table_updated']}, entries: {huber_parsed['entry_count']}")
    print(
        f"Pinned {len(papers_out)} arXiv papers + mizopl ({mizopl_info['certificate_count']} files, "
        f"max_n={mizopl_info['max_n_covered']}); filtered {len(open_targets)} prime-power open cells."
    )
    for tier in (
        "tier1_universally_open_even_char",
        "tier1b_huber_arxiv_open_concurrent_github",
        "tier2_odd_beyond_2q_or_gap",
    ):
        cells = [(t["n"], t["q"]) for t in open_targets if t["priority_tier"] == tier]
        print(f"  {tier}: {cells}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
