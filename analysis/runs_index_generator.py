#!/usr/bin/env python3
"""Generate runs/INDEX.md from the JSON run records in runs/.

Why: a hand-maintained index drifts from the files it describes. The records are
the source of truth; the table is a view of them.

Usage:
    python3 analysis/runs_index_generator.py                # writes runs/INDEX.md
    python3 analysis/runs_index_generator.py --stdout       # print, do not write
    python3 analysis/runs_index_generator.py --runs-dir runs --out runs/INDEX.md

Reproducible column
-------------------
Default is `false`: a record only earns `true` if the run can be re-executed from
this repository today. That is not derivable from the JSON alone, so it is an
explicit list below. Add a run_id to REPRODUCIBLE when you have actually rerun it
from a clean checkout and matched the recorded numbers.

`record.missing` is rendered into the Notes column so the reason travels with the
row instead of living only in the JSON. An empty Notes cell means that record
carries no missing-note at all, not that nothing is missing.

A date prefixed with `~` is the date the file entered the repo, used only when the
record carries no date of its own. A bare `-` means neither is available.
"""

import argparse
import json
import os
import re
import subprocess
import sys

# run_ids verified reproducible from a clean checkout. Keep the evidence in the
# record itself (the argv plus a committed script) and say what you ran.
REPRODUCIBLE = {
    "2026-12-21-gate-a1-centroid-check",
}

DATE_RE = re.compile(r"^(\d{4}-\d{2}-\d{2})")


def _git_date(path):
    """Date the record first entered the repo, for records that carry no date."""
    try:
        r = subprocess.run(["git", "log", "--diff-filter=A", "--follow",
                            "--format=%ad", "--date=short", "--", path],
                           capture_output=True, text=True, timeout=20)
        if r.returncode == 0:
            lines = [l.strip() for l in r.stdout.splitlines() if l.strip()]
            if lines:
                return lines[-1]
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def _date(rec, path):
    for key in ("started_at", "recorded_at"):
        v = rec.get(key)
        if isinstance(v, str) and len(v) >= 10 and DATE_RE.match(v):
            return v[:10]
    m = DATE_RE.match(os.path.basename(path))
    if m:
        return m.group(1)
    d = _git_date(path)
    # The commit date is when the file entered the repo, not when the run
    # happened. Mark it approximate rather than passing it off as a run date.
    return f"~{d}" if d else "-"


def _name(rec, path):
    for key in ("run_id", "label", "name"):
        v = rec.get(key)
        if isinstance(v, str) and v.strip():
            return v.strip()
    return os.path.splitext(os.path.basename(path))[0]


def _fmt(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return f"{v:.6g}"
    if isinstance(v, int):
        return str(v)
    s = str(v).replace("\n", " ").replace("|", "/").strip()
    return s if len(s) <= 60 else s[:57] + "..."


def _produced(rec):
    """Three most useful scalars the record carries."""
    num = rec.get("numbers")
    if isinstance(num, dict) and num:
        return ", ".join(f"{k}={_fmt(v)}" for k, v in list(num.items())[:3])
    for key in ("status", "gate", "void_reason"):
        if key in rec and isinstance(rec[key], (str, int, float, bool)):
            return _fmt(rec[key])
    scalars = [(k, v) for k, v in rec.items()
               if isinstance(v, (str, int, float, bool))
               and k not in {"run_id", "name", "label", "kind", "cwd", "status",
                             "git_commit", "started_at", "finished_at",
                             "recorded_at", "source"}]
    if scalars:
        return ", ".join(f"{k}={_fmt(v)}" for k, v in scalars[:3])
    return "-"


def _missing(rec):
    r = rec.get("record")
    if isinstance(r, dict):
        m = r.get("missing")
        if isinstance(m, str) and m.strip():
            return m.replace("\n", " ").replace("|", "/").strip()
    return ""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs-dir", default="runs")
    ap.add_argument("--out", default=os.path.join("runs", "INDEX.md"))
    ap.add_argument("--stdout", action="store_true")
    args = ap.parse_args(argv)

    if not os.path.isdir(args.runs_dir):
        print(f"error: {args.runs_dir} is not a directory", file=sys.stderr)
        return 2

    rows, skipped = [], []
    for fn in sorted(os.listdir(args.runs_dir)):
        if not fn.endswith(".json"):
            continue
        path = os.path.join(args.runs_dir, fn)
        try:
            with open(path, encoding="utf-8") as fh:
                rec = json.load(fh)
        except (json.JSONDecodeError, OSError) as exc:
            skipped.append((path, str(exc)))
            continue
        if not isinstance(rec, dict):
            skipped.append((path, "not a JSON object"))
            continue
        rows.append({
            "date": _date(rec, path),
            "name": _name(rec, path),
            "file": fn,
            "produced": _produced(rec),
            "repro": "true" if _name(rec, path) in REPRODUCIBLE else "false",
            "missing": _missing(rec),
        })

    rows.sort(key=lambda r: (r["date"], r["name"]))

    out = ["# Run Records Index", "",
           f"Generated from the JSON records in `runs/` by "
           f"`analysis/{os.path.basename(__file__)}`. Do not edit by hand; rerun "
           f"the generator after adding a record.", "",
           f"{len(rows)} records. `Reproducible` is `true` only where the run has "
           "been re-executed from a clean checkout and matched; the reasons a "
           "record cannot be rerun are in Notes.", "",
           "| Date | Name | What it produced | Reproducible | Notes |",
           "| :--- | :--- | :--- | :--- | :--- |"]
    for r in rows:
        out.append(
            f"| {r['date']} | [{r['name']}]({r['file']}) | {r['produced']} | "
            f"{r['repro']} | {r['missing']} |"
        )
    text = "\n".join(out) + "\n"

    if args.stdout:
        sys.stdout.write(text)
    else:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"wrote {args.out}: {len(rows)} records "
              f"({sum(1 for r in rows if r['repro'] == 'true')} reproducible)")

    for path, why in skipped:
        print(f"warning: skipped {path}: {why}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
