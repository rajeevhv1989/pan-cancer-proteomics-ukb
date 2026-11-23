#!/usr/bin/env python3
"""
Compare current outputs/results/ and outputs/figures/ against the baseline snapshot.

Usage:
    python scripts/compare_results.py [--baseline outputs/baseline_20260818]

Produces:
    outputs/comparison_report_YYYYMMDD.md   — human-readable diff summary
    outputs/comparison_report_YYYYMMDD.csv  — machine-readable per-file diffs
"""

import argparse
import hashlib
import os
import sys
from pathlib import Path
from datetime import date

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent


def md5(path: Path) -> str:
    h = hashlib.md5()
    h.update(path.read_bytes())
    return h.hexdigest()


def compare_csv(baseline: Path, current: Path) -> dict:
    """Numerically compare two CSV files. Returns a diff summary dict."""
    result = {"file": current.name, "status": "ok", "details": ""}
    try:
        df_b = pd.read_csv(baseline)
        df_c = pd.read_csv(current)
    except Exception as e:
        result["status"] = "read_error"
        result["details"] = str(e)
        return result

    # Shape check
    if df_b.shape != df_c.shape:
        result["status"] = "shape_changed"
        result["details"] = f"baseline {df_b.shape} → current {df_c.shape}"
        return result

    # Column check
    if list(df_b.columns) != list(df_c.columns):
        added   = set(df_c.columns) - set(df_b.columns)
        removed = set(df_b.columns) - set(df_c.columns)
        result["status"] = "columns_changed"
        result["details"] = f"added={sorted(added)} removed={sorted(removed)}"
        return result

    # Numeric diff
    numeric_cols = df_b.select_dtypes(include=[np.number]).columns.tolist()
    max_abs_diff = 0.0
    max_rel_diff = 0.0
    diff_cols = []

    for col in numeric_cols:
        try:
            diff = (df_c[col] - df_b[col]).abs()
            col_max = diff.max()
            if col_max > 1e-10:
                diff_cols.append(col)
                max_abs_diff = max(max_abs_diff, col_max)
                denom = df_b[col].abs().replace(0, np.nan)
                rel = (diff / denom).max()
                max_rel_diff = max(max_rel_diff, rel if not np.isnan(rel) else 0)
        except Exception:
            pass

    # String / categorical diff
    str_cols = [c for c in df_b.columns if c not in numeric_cols]
    str_diff_cols = []
    for col in str_cols:
        try:
            if not df_b[col].astype(str).equals(df_c[col].astype(str)):
                str_diff_cols.append(col)
        except Exception:
            pass

    if diff_cols or str_diff_cols:
        result["status"] = "values_changed"
        parts = []
        if diff_cols:
            parts.append(
                f"numeric cols changed: {diff_cols} "
                f"(max_abs_diff={max_abs_diff:.2e}, max_rel_diff={max_rel_diff:.2e})"
            )
        if str_diff_cols:
            parts.append(f"string cols changed: {str_diff_cols}")
        result["details"] = "; ".join(parts)
        result["max_abs_diff"] = round(max_abs_diff, 8)
        result["max_rel_diff"] = round(max_rel_diff, 6)
    else:
        result["status"] = "identical"
        result["details"] = f"{len(numeric_cols)} numeric cols match exactly"

    return result


def compare_figure(baseline: Path, current: Path) -> dict:
    """Binary compare two figure files."""
    result = {"file": current.name, "status": "ok", "details": ""}
    b_hash = md5(baseline)
    c_hash = md5(current)
    if b_hash == c_hash:
        result["status"] = "identical"
        result["details"] = "byte-identical"
    else:
        b_size = baseline.stat().st_size
        c_size = current.stat().st_size
        result["status"] = "changed"
        result["details"] = f"sizes: baseline={b_size:,}B current={c_size:,}B"
    return result


def run_comparison(baseline_prefix: str = "baseline_20260818") -> None:
    today = date.today().strftime("%Y%m%d")

    baseline_results = REPO / "outputs" / f"{baseline_prefix}_results"
    baseline_figures = REPO / "outputs" / f"{baseline_prefix}_figures"
    current_results  = REPO / "outputs" / "results"
    current_figures  = REPO / "outputs" / "figures"

    if not baseline_results.exists():
        sys.exit(f"Baseline not found: {baseline_results}")

    rows = []

    # ── CSVs ─────────────────────────────────────────────────────────────
    all_csvs = set(p.name for p in baseline_results.glob("*.csv")) | \
               set(p.name for p in current_results.glob("*.csv"))

    for fname in sorted(all_csvs):
        b_path = baseline_results / fname
        c_path = current_results  / fname
        if not b_path.exists():
            rows.append({"category": "csv", "file": fname, "status": "new_file", "details": "not in baseline"})
        elif not c_path.exists():
            rows.append({"category": "csv", "file": fname, "status": "missing", "details": "in baseline, not in current"})
        else:
            r = compare_csv(b_path, c_path)
            r["category"] = "csv"
            rows.append(r)

    # ── Figures ───────────────────────────────────────────────────────────
    if baseline_figures.exists() and current_figures.exists():
        all_figs = set(p.name for p in baseline_figures.glob("*") if p.is_file()) | \
                   set(p.name for p in current_figures.glob("*") if p.is_file())

        for fname in sorted(all_figs):
            b_path = baseline_figures / fname
            c_path = current_figures  / fname
            if not b_path.exists():
                rows.append({"category": "figure", "file": fname, "status": "new_file", "details": "not in baseline"})
            elif not c_path.exists():
                rows.append({"category": "figure", "file": fname, "status": "missing", "details": "in baseline, not in current"})
            else:
                r = compare_figure(b_path, c_path)
                r["category"] = "figure"
                rows.append(r)

    df = pd.DataFrame(rows)
    df = df[["category", "file", "status", "details"] +
            [c for c in df.columns if c not in {"category", "file", "status", "details"}]]

    # ── CSV report ─────────────────────────────────────────────────────────
    csv_out = REPO / "outputs" / f"comparison_report_{today}.csv"
    df.to_csv(csv_out, index=False)
    print(f"Saved: {csv_out.relative_to(REPO)}")

    # ── Markdown report ─────────────────────────────────────────────────────
    md_out  = REPO / "outputs" / f"comparison_report_{today}.md"
    lines = [
        f"# Consistency Check Report — {today}",
        f"",
        f"Baseline: `outputs/{baseline_prefix}_results/` and `outputs/{baseline_prefix}_figures/`",
        f"Current:  `outputs/results/` and `outputs/figures/`",
        f"",
    ]

    for cat in ("csv", "figure"):
        sub = df[df["category"] == cat]
        lines.append(f"## {'CSV result files' if cat == 'csv' else 'Figure files'}")
        lines.append("")

        counts = sub["status"].value_counts()
        lines.append(f"| Status | Count |")
        lines.append(f"|--------|-------|")
        for status, n in counts.items():
            lines.append(f"| {status} | {n} |")
        lines.append("")

        non_identical = sub[sub["status"] != "identical"]
        if non_identical.empty:
            lines.append("All files are **identical** to baseline. ✓")
        else:
            lines.append(f"### Files that differ")
            lines.append("")
            lines.append("| File | Status | Details |")
            lines.append("|------|--------|---------|")
            for _, row in non_identical.sort_values(["status", "file"]).iterrows():
                lines.append(f"| `{row['file']}` | {row['status']} | {row.get('details', '')} |")
        lines.append("")

    md_out.write_text("\n".join(lines))
    print(f"Saved: {md_out.relative_to(REPO)}")

    # ── Terminal summary ─────────────────────────────────────────────────────
    print("\n── Summary ──────────────────────────────────────────")
    for cat in ("csv", "figure"):
        sub = df[df["category"] == cat]
        total = len(sub)
        identical = (sub["status"] == "identical").sum()
        changed = total - identical
        label = "CSVs" if cat == "csv" else "Figures"
        flag = "✓" if changed == 0 else "⚠"
        print(f"{flag} {label}: {identical}/{total} identical, {changed} differ")

    if (df["status"] == "values_changed").any():
        print("\nChanged CSV files:")
        for _, row in df[df["status"] == "values_changed"].iterrows():
            print(f"  ▸ {row['file']}: {row['details']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", default="baseline_20260818",
                        help="Prefix of baseline directory in outputs/ (default: baseline_20260818)")
    args = parser.parse_args()
    run_comparison(args.baseline)
