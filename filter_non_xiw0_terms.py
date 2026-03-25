#!/usr/bin/env python3
"""Filter product expansions that contain non C_{x_i...x_j·w0} terms.

Usage:
  python filter_non_xiw0_terms.py \
    --report a3_results_from_a4_v2_test/computation_report.txt

Outputs:
  - non_conforming_terms.txt
  - non_conforming_terms.json
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path


PRODUCT_LINE_RE = re.compile(r"^\s*C_\{.*\}\s*·\s*C_\{.*\}\s*=.*$")
CTERM_RE = re.compile(r"C_\{([^{}]+)\}")

# Accept x_1/x_2/x_3 and x₁/x₂/x₃ forms.
X_TOKEN_RE = r"(?:x(?:_[123]|[₁₂₃]))"
X_WORD_RE = re.compile(rf"^(?:{X_TOKEN_RE})+$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Find non-conforming terms in KL product report."
    )
    parser.add_argument(
        "--report",
        default="a3_results_from_a4_v2_test/computation_report.txt",
        help="Path to computation_report.txt",
    )
    parser.add_argument(
        "--allow-zero",
        action="store_true",
        default=True,
        help="Allow C_{0·w0} as a valid basis term (default: true).",
    )
    parser.add_argument(
        "--out-prefix",
        default="non_conforming_terms",
        help="Output file prefix (without extension).",
    )
    return parser.parse_args()


def is_valid_c_term(c_body: str, allow_zero: bool = True) -> bool:
    # Expected structure: <head>·w₀ (or w0)
    if "·" not in c_body:
        return False
    head, tail = c_body.rsplit("·", 1)
    if tail not in {"w₀", "w0"}:
        return False

    if allow_zero and head == "0":
        return True

    return bool(X_WORD_RE.fullmatch(head))


def extract_final_rhs(line: str) -> str:
    # Use the right-most equality as the final normalized expression.
    return line.split("=")[-1].strip()


def main() -> int:
    args = parse_args()
    report_path = Path(args.report)
    if not report_path.exists():
        raise FileNotFoundError(f"Report not found: {report_path}")

    non_conforming = []
    total_product_lines = 0

    in_step3 = False

    for lineno, raw in enumerate(report_path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.rstrip("\n")

        # Only scan section 3 (576 product expansions).
        if "第3步" in line and "KL 基乘积公式" in line:
            in_step3 = True
            continue
        if "第4步" in line and "δ 系数" in line:
            in_step3 = False

        if not in_step3:
            continue

        if not PRODUCT_LINE_RE.match(line):
            continue

        total_product_lines += 1
        final_rhs = extract_final_rhs(line)
        c_terms = CTERM_RE.findall(final_rhs)
        if not c_terms:
            continue

        bad_terms = [t for t in c_terms if not is_valid_c_term(t, allow_zero=args.allow_zero)]
        if bad_terms:
            product_lhs = line.split("=", 1)[0].strip()
            non_conforming.append(
                {
                    "line": lineno,
                    "product": product_lhs,
                    "bad_terms": bad_terms,
                    "final_rhs": final_rhs,
                    "original_line": line.strip(),
                }
            )

    out_prefix = Path(args.out_prefix)
    txt_path = out_prefix.with_suffix(".txt")
    json_path = out_prefix.with_suffix(".json")

    summary = {
        "report": str(report_path),
        "total_product_lines": total_product_lines,
        "non_conforming_count": len(non_conforming),
        "allow_zero": args.allow_zero,
    }

    with json_path.open("w", encoding="utf-8") as f:
        json.dump({"summary": summary, "items": non_conforming}, f, ensure_ascii=False, indent=2)

    lines = [
        f"report: {summary['report']}",
        f"total_product_lines: {summary['total_product_lines']}",
        f"non_conforming_count: {summary['non_conforming_count']}",
        f"allow_zero: {summary['allow_zero']}",
        "",
    ]
    for i, item in enumerate(non_conforming, start=1):
        lines.append(f"[{i}] line {item['line']}")
        lines.append(f"product: {item['product']}")
        lines.append(f"bad_terms: {', '.join(item['bad_terms'])}")
        lines.append(f"final_rhs: {item['final_rhs']}")
        lines.append(f"original: {item['original_line']}")
        lines.append("")

    txt_path.write_text("\n".join(lines), encoding="utf-8")

    print(f"Done. total_product_lines={total_product_lines}, non_conforming={len(non_conforming)}")
    print(f"TXT:  {txt_path}")
    print(f"JSON: {json_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
