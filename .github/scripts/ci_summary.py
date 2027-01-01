"""Write a single consolidated phasing quality summary across Python matrix versions."""

import argparse
import glob
import json
import os
import sys


def _version_key(item: dict) -> tuple:
    return tuple(int(part) for part in item["python_version"].split("."))


def _format_pct(value: float) -> str:
    return f"{value * 100:.2f}%"


def _format_pp_delta(actual: float, golden: float) -> str:
    return f"{(actual - golden) * 100:+.2f}pp"


def render_summary(items: list) -> str:
    items = sorted(items, key=_version_key)
    versions = ", ".join(item["python_version"] for item in items)
    fingerprints = {item["result_fingerprint"] for item in items}
    metrics_keys = {tuple(sorted(item["actual"].items())) for item in items}
    all_identical = len(fingerprints) == 1 and len(metrics_keys) == 1

    ref = items[0]
    actual = ref["actual"]
    golden = ref["golden"]
    all_match_golden = all(item["matches_golden"] for item in items)

    lines = ["### SaCe_Chr2 Phasing Quality Summary", ""]
    lines.append(
        "**Status:** Matches golden baseline" if all_match_golden else "**Status:** Differs from golden baseline"
    )

    if len(items) == 1:
        lines.append(f"**Consistency:** Ran on Python {versions}.")
    elif all_identical:
        lines.append(f"**Consistency:** All {len(items)} Python versions ({versions}) produced **identical results**.")
    else:
        lines.append(f"**Consistency:** **Warning** — results differed across Python versions ({versions})!")

    lines.append("")

    if all_identical or len(items) == 1:
        lines.extend(
            [
                "| Metric | Actual | Golden | Delta |",
                "| :--- | ---: | ---: | ---: |",
                f"| Clusters | {actual['cluster_count']} | {golden['cluster_count']} | "
                f"{actual['cluster_count'] - golden['cluster_count']:+d} |",
                f"| Global SNP agree | {_format_pct(actual['global_snp_agreement'])} | "
                f"{_format_pct(golden['global_snp_agreement'])} | "
                f"{_format_pp_delta(actual['global_snp_agreement'], golden['global_snp_agreement'])} |",
                f"| Mean discordance | {_format_pct(actual['mean_discordance'])} | "
                f"{_format_pct(golden['mean_discordance'])} | "
                f"{_format_pp_delta(actual['mean_discordance'], golden['mean_discordance'])} |",
                f"| Cov-wtd discordance | {_format_pct(actual['cov_weighted_discordance'])} | "
                f"{_format_pct(golden['cov_weighted_discordance'])} | "
                f"{_format_pp_delta(actual['cov_weighted_discordance'], golden['cov_weighted_discordance'])} |",
            ]
        )
    else:
        lines.extend(
            [
                "| Python | Clusters | Global SNP agree | Mean discordance | Cov-wtd discordance | Fingerprint |",
                "| :--- | ---: | ---: | ---: | ---: | :--- |",
            ]
        )
        for item in items:
            a = item["actual"]
            lines.append(
                f"| {item['python_version']} | {a['cluster_count']} | "
                f"{_format_pct(a['global_snp_agreement'])} | {_format_pct(a['mean_discordance'])} | "
                f"{_format_pct(a['cov_weighted_discordance'])} | `{item['result_fingerprint'][:10]}` |"
            )
        lines.append(
            f"| Golden | {golden['cluster_count']} | "
            f"{_format_pct(golden['global_snp_agreement'])} | {_format_pct(golden['mean_discordance'])} | "
            f"{_format_pct(golden['cov_weighted_discordance'])} | — |"
        )

    lines.extend(
        [
            "",
            "2-row comparison plots — **Golden (top) vs Actual (bottom)** — "
            "(`SaCe_Chr2_phasedVis.png`, `SaCe_Chr2_coverageVis.png`) "
            "are in the `phasing-plots` artifact.",
        ]
    )
    if not all_match_golden:
        lines.append(
            "If approved as the new gold standard, update the golden baseline with "
            "`NPHASE_UPDATE_GOLDEN=1 pytest tests/test_algorithm_regression.py`."
        )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Write consolidated CI phasing quality summary.")
    parser.add_argument("--metrics-dir", required=True)
    args = parser.parse_args()

    paths = sorted(glob.glob(os.path.join(args.metrics_dir, "metrics-*.json")))
    if not paths:
        sys.exit(f"No metrics-*.json files found in {args.metrics_dir}")

    items = []
    for path in paths:
        with open(path, encoding="utf-8") as fh:
            items.append(json.load(fh))

    summary = render_summary(items)
    print(summary)

    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        with open(summary_path, "a", encoding="utf-8") as fh:
            fh.write(summary)


if __name__ == "__main__":
    main()
