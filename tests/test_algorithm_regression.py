import gzip
import hashlib
import io
import json
import multiprocessing
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from plotnine import (
    aes,
    element_blank,
    facet_grid,
    geom_line,
    geom_segment,
    ggplot,
    ggsave,
    ggtitle,
    theme,
    xlab,
    ylab,
)

from bin import nPhasePipelineFunctions as nPhaseFunctions
from bin.nPhase import clusterInterlockChimera, nPhase

FIXTURES_DIR = Path(__file__).parent / "fixtures"
CTX_FIXTURE = FIXTURES_DIR / "SaCe_Chr2.contextDepths.tsv.gz"
SNP_FIXTURE = FIXTURES_DIR / "SaCe_Chr2.hetPositions.SNPxLongReads.validated.tsv.gz"
GOLDEN_FILE = FIXTURES_DIR / "SaCe_Chr2.golden.json.gz"


def _decompress(src: Path, dst: Path) -> Path:
    with gzip.open(src, "rb") as fin, open(dst, "wb") as fout:
        shutil.copyfileobj(fin, fout)
    return dst


def _canonical_clusters(cluster_reads_path: Path, variants_path: Path) -> list:
    reads_by_cluster = defaultdict(list)
    with open(cluster_reads_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            cname, rname = line.split("\t")
            reads_by_cluster[cname].append(rname)

    vars_by_cluster = defaultdict(list)
    with open(variants_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            cname, chrom, pos, base = line.split("\t")
            vars_by_cluster[cname].append([chrom, int(pos), base])

    clusters = []
    for cname in sorted(set(reads_by_cluster) | set(vars_by_cluster)):
        clusters.append(
            {
                "reads": sorted(reads_by_cluster[cname]),
                "variants": sorted(vars_by_cluster[cname]),
            }
        )
    clusters.sort(key=lambda c: (len(c["reads"]), len(c["variants"]), c["reads"][:3], c["variants"][:3]))
    return clusters


def _canonical_digest(path: Path) -> dict:
    with open(path, encoding="utf-8") as fh:
        lines = sorted(line.rstrip("\n") for line in fh if line.strip())
    digest = hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()
    return {"sha256": digest, "rows": len(lines)}


def _canonical_phased_simple_lines(path: Path) -> list[str]:
    lines = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            stripped = line.rstrip("\r\n")
            if stripped:
                lines.append(stripped)
    lines.sort(key=lambda ln: ((p := ln.split("\t"))[3], p[0], int(p[1]), int(p[2])))
    return lines


def _canonical_cov_vis_lines(path: Path) -> list[str]:
    lines = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            stripped = line.rstrip("\r\n")
            if stripped:
                lines.append(stripped)
    lines.sort(key=lambda ln: ((p := ln.split("\t"))[1], p[0], float(p[2])))
    return lines


def _load_phased_simple_df(lines: list[str], run_label: str) -> pd.DataFrame:
    df = pd.read_csv(
        io.StringIO("\n".join(lines)),
        sep="\t",
        header=None,
        names=["contigName", "startPos", "endPos", "chr", "yValue"],
    )
    df["run"] = run_label
    return df


def _load_cov_vis_df(lines: list[str], run_label: str) -> pd.DataFrame:
    df = pd.read_csv(
        io.StringIO("\n".join(lines)),
        sep="\t",
        header=None,
        names=["haplotigName", "chr", "pos", "coverage"],
        na_values="NA",
    )
    df["run"] = run_label
    return df


def _write_golden(path: Path, data: dict) -> None:
    payload = json.dumps(data, indent=2).encode("utf-8")
    with open(path, "wb") as raw_fh, gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz_fh:
        gz_fh.write(payload)


def _generate_comparison_phasing_plot(
    golden_lines: list[str],
    actual_lines: list[str],
    strain: str,
    out_path: Path,
) -> None:
    tbl = pd.concat(
        [
            _load_phased_simple_df(golden_lines, "Golden"),
            _load_phased_simple_df(actual_lines, "Actual"),
        ],
        ignore_index=True,
    )
    tbl["run"] = pd.Categorical(tbl["run"], categories=["Golden", "Actual"], ordered=True)
    g = (
        ggplot(tbl, aes(y="contigName", yend="contigName", x="startPos", xend="endPos", color="contigName"))
        + geom_segment(size=1.5)
        + facet_grid("run ~ chr", scales="free")
        + theme(
            legend_position="none",
            panel_grid_minor=element_blank(),
            axis_title_y=element_blank(),
            axis_text_y=element_blank(),
            axis_ticks_major_y=element_blank(),
        )
        + xlab("Position (bp)")
        + ggtitle(f"{strain} Phasing (Top: Golden, Bottom: Actual)")
    )
    ggsave(g, filename=str(out_path), width=18, height=12)


def _generate_comparison_coverage_plot(
    golden_lines: list[str],
    actual_lines: list[str],
    strain: str,
    out_path: Path,
) -> None:
    tbl = pd.concat(
        [
            _load_cov_vis_df(golden_lines, "Golden"),
            _load_cov_vis_df(actual_lines, "Actual"),
        ],
        ignore_index=True,
    )
    tbl["run"] = pd.Categorical(tbl["run"], categories=["Golden", "Actual"], ordered=True)
    g = (
        ggplot(tbl, aes(x="pos", y="coverage", color="haplotigName"))
        + geom_line(size=1.5)
        + facet_grid("run ~ chr", scales="free_x")
        + theme(
            legend_position="none",
            panel_grid_minor=element_blank(),
        )
        + ylab("Coverage (X)")
        + xlab("Position (bp)")
        + ggtitle(f"{strain} Coverage (Top: Golden, Bottom: Actual)")
    )
    ggsave(g, filename=str(out_path), width=18, height=12)


def _compute_quality_metrics(
    snp_path: Path,
    cluster_reads_path: Path,
    variants_path: Path,
    discordance_path: Path,
) -> dict:
    reads_by_cluster = defaultdict(set)
    all_unique_reads = set()
    with open(cluster_reads_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            cname, rname = line.split("\t")
            reads_by_cluster[cname].add(rname)
            all_unique_reads.add(rname)

    consensus_by_cluster = defaultdict(lambda: defaultdict(set))
    with open(variants_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            cname, chrom, pos, base = line.split("\t")
            consensus_by_cluster[cname][(chrom, int(pos))].add(base)

    read_snps = {}
    with open(snp_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            rname = parts[0]
            if rname not in all_unique_reads:
                continue
            snps = {}
            for entry in parts[1:]:
                chrom_pos, base = entry.split("=")
                chrom, pos = chrom_pos.split(":")
                snps[(chrom, int(pos))] = base
            read_snps[rname] = snps

    snp_agree = 0
    snp_total = 0
    for cname, rnames in reads_by_cluster.items():
        c_vars = consensus_by_cluster[cname]
        for rname in rnames:
            for pos_key, base in read_snps.get(rname, {}).items():
                if pos_key in c_vars:
                    snp_total += 1
                    if base in c_vars[pos_key]:
                        snp_agree += 1

    freq_sum = 0.0
    weighted_freq_sum = 0.0
    cov_sum = 0
    disc_rows = 0
    with open(discordance_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            _cname, _chrom, _pos, _base, freq_s, cov_s = line.split("\t")
            freq = float(freq_s)
            cov = int(cov_s)
            disc_rows += 1
            freq_sum += freq
            weighted_freq_sum += freq * cov
            cov_sum += cov

    global_snp_agreement = round(snp_agree / snp_total, 6) if snp_total else 0.0
    mean_allele_freq = round(freq_sum / disc_rows, 6) if disc_rows else 0.0
    cov_weighted_allele_freq = round(weighted_freq_sum / cov_sum, 6) if cov_sum else 0.0

    return {
        "cluster_count": len(set(reads_by_cluster) | set(consensus_by_cluster)),
        "global_snp_agreement": global_snp_agreement,
        "mean_discordance": round(1.0 - mean_allele_freq, 6),
        "cov_weighted_discordance": round(1.0 - cov_weighted_allele_freq, 6),
    }


def _format_quality_report(actual: dict, expected: dict) -> str:
    dc = actual["cluster_count"] - expected["cluster_count"]
    da = (actual["global_snp_agreement"] - expected["global_snp_agreement"]) * 100.0
    dm = (actual["mean_discordance"] - expected["mean_discordance"]) * 100.0
    dw = (actual["cov_weighted_discordance"] - expected["cov_weighted_discordance"]) * 100.0
    return "\n".join(
        [
            "SaCe_Chr2 quality (actual vs golden):",
            f"  Clusters:            {actual['cluster_count']} (golden {expected['cluster_count']}, {dc:+d})",
            f"  Global SNP agree:    {actual['global_snp_agreement'] * 100:.2f}% "
            f"(golden {expected['global_snp_agreement'] * 100:.2f}%, {da:+.2f}pp)",
            f"  Mean discordance:    {actual['mean_discordance'] * 100:.2f}% "
            f"(golden {expected['mean_discordance'] * 100:.2f}%, {dm:+.2f}pp)",
            f"  Cov-wtd discordance: {actual['cov_weighted_discordance'] * 100:.2f}% "
            f"(golden {expected['cov_weighted_discordance'] * 100:.2f}%, {dw:+.2f}pp)",
        ]
    )


def _write_metrics_json(
    actual: dict,
    expected: dict,
    file_digests: dict,
    matches_golden: bool,
) -> None:
    metrics_path = os.environ.get("NPHASE_TEST_METRICS_FILE")
    if not metrics_path:
        return
    fingerprint = hashlib.sha256(
        json.dumps(sorted(file_digests.items()), sort_keys=True).encode("utf-8")
    ).hexdigest()
    payload = {
        "python_version": f"{sys.version_info.major}.{sys.version_info.minor}",
        "actual": actual,
        "golden": expected,
        "result_fingerprint": fingerprint,
        "matches_golden": matches_golden,
    }
    out_file = Path(metrics_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    with open(out_file, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)


def test_quality_report_formats_deltas():
    expected = {
        "cluster_count": 10,
        "global_snp_agreement": 0.929388,
        "mean_discordance": 0.292757,
        "cov_weighted_discordance": 0.313095,
    }
    actual = {
        "cluster_count": 11,
        "global_snp_agreement": 0.930526,
        "mean_discordance": 0.290282,
        "cov_weighted_discordance": 0.309668,
    }
    report = _format_quality_report(actual, expected)
    assert "Clusters:            11 (golden 10, +1)" in report
    assert "93.05% (golden 92.94%, +0.11pp)" in report
    assert "29.03% (golden 29.28%, -0.25pp)" in report
    assert "30.97% (golden 31.31%, -0.34pp)" in report


def test_cluster_interlock_chimera_small_batch():
    """Regression test for Issue #30: datasets with < 50,000 read pairs must still cluster."""
    hap_a_snps = [f"chr1:{pos}=A" for pos in range(100, 1300, 100)]
    hap_b_snps = [f"chr1:{pos}=T" for pos in range(100, 1300, 100)]
    reads = {
        "rA1": hap_a_snps,
        "rA2": hap_a_snps,
        "rB1": hap_b_snps,
        "rB2": hap_b_snps,
    }
    context_depths = {}
    read_i_dict = {}
    for rname, snps in reads.items():
        read_i_dict[rname] = {}
        for snp in snps:
            pos, base = snp.split("=")
            context_depths.setdefault(snp, {frozenset([snp]): 10})
            read_i_dict[rname][pos] = {"demo": {base: 1.0}, "stats": {"total": 10, "N": 1}}

    _, result_clusters = clusterInterlockChimera(
        minOvl=0.1,
        readIDict=read_i_dict,
        maxID=0.05,
        minLen=0,
        minSim=0.01,
        contextDepths=context_depths,
        nPairs=1,
        threadNumber=2,
    )
    grouped_reads = sorted(sorted(info["names"]) for info in result_clusters.values())
    assert grouped_reads == [["rA1", "rA2"], ["rB1", "rB2"]]


def test_cluster_interlock_chimera_uses_fork_context(monkeypatch):
    """Python 3.14 defaults to forkserver on Linux, which cannot inherit fork globals."""

    def _forbid_default(*args, **kwargs):
        raise AssertionError("clusterInterlockChimera must use explicit fork context")

    monkeypatch.setattr(multiprocessing, "Process", _forbid_default)
    monkeypatch.setattr(multiprocessing, "Queue", _forbid_default)

    hap_a_snps = [f"chr1:{pos}=A" for pos in range(100, 1300, 100)]
    hap_b_snps = [f"chr1:{pos}=T" for pos in range(100, 1300, 100)]
    reads = {
        "rA1": hap_a_snps,
        "rA2": hap_a_snps,
        "rB1": hap_b_snps,
        "rB2": hap_b_snps,
    }
    context_depths = {}
    read_i_dict = {}
    for rname, snps in reads.items():
        read_i_dict[rname] = {}
        for snp in snps:
            pos, base = snp.split("=")
            context_depths.setdefault(snp, {frozenset([snp]): 10})
            read_i_dict[rname][pos] = {"demo": {base: 1.0}, "stats": {"total": 10, "N": 1}}

    _, result_clusters = clusterInterlockChimera(
        minOvl=0.1,
        readIDict=read_i_dict,
        maxID=0.05,
        minLen=0,
        minSim=0.01,
        contextDepths=context_depths,
        nPairs=1,
        threadNumber=2,
    )
    grouped_reads = sorted(sorted(info["names"]) for info in result_clusters.values())
    assert grouped_reads == [["rA1", "rA2"], ["rB1", "rB2"]]


def test_sa_ce_chr2_matches_golden(tmp_path: Path):
    with gzip.open(GOLDEN_FILE, "rt", encoding="utf-8") as fh:
        golden = json.load(fh)

    params = golden["parameters"]
    strain = params["strainName"]
    prefix = f"{strain}_{params['minOvl']}_{params['minSim']}_{params['maxID']}_{params['minLen']}"

    ctx_path = _decompress(CTX_FIXTURE, tmp_path / f"{strain}.contextDepths.tsv")
    snp_path = _decompress(SNP_FIXTURE, tmp_path / f"{strain}.hetPositions.SNPxLongReads.validated.tsv")
    phased_dir = tmp_path / "Phased"
    phased_dir.mkdir()

    # threadNumber must be >= 2 (startCacheFillers spawns threadNumber - 1 workers).
    nPhase(
        str(snp_path),
        strain,
        str(ctx_path),
        str(phased_dir),
        str(tmp_path),
        "",
        params["minSim"],
        params["minOvl"],
        params["minLen"],
        params["maxID"],
        params["nPairs"],
        2,
    )

    cluster_reads_path = phased_dir / f"{prefix}_clusterReadNames.tsv"
    variants_path = phased_dir / f"{prefix}_variants.tsv"
    phased_full_path = phased_dir / f"{prefix}_phasedDataFull.tsv"
    phased_simple_path = phased_dir / f"{prefix}_phasedDataSimple.tsv"
    cov_vis_path = phased_dir / f"{prefix}_covVis.tsv"
    discordance_path = phased_dir / f"{prefix}_discordanceVis.tsv"

    prod_plots_dir = tmp_path / "prod_plots"
    prod_plots_dir.mkdir(parents=True, exist_ok=True)
    nPhaseFunctions.simplifyDataVis(str(phased_full_path), str(phased_simple_path), 1000)
    prod_plot_prefix = str(prod_plots_dir / f"{strain}_")
    nPhaseFunctions.generatePhasingVis(str(phased_simple_path), prod_plot_prefix)
    nPhaseFunctions.generateCoverageVis(str(cov_vis_path), prod_plot_prefix)

    actual_metrics = _compute_quality_metrics(
        snp_path,
        cluster_reads_path,
        variants_path,
        discordance_path,
    )
    actual_clusters = _canonical_clusters(cluster_reads_path, variants_path)
    actual_digests = {
        suffix: _canonical_digest(phased_dir / f"{prefix}_{suffix}")
        for suffix in golden["file_digests"]
    }
    actual_phased_simple = _canonical_phased_simple_lines(phased_simple_path)
    actual_cov_vis = _canonical_cov_vis_lines(cov_vis_path)

    update_golden = os.environ.get("NPHASE_UPDATE_GOLDEN") == "1"
    if update_golden:
        updated_golden = {
            "parameters": params,
            "clusters": actual_clusters,
            "file_digests": actual_digests,
            "metrics": actual_metrics,
            "plot_data": {
                "phased_simple": actual_phased_simple,
                "cov_vis": actual_cov_vis,
            },
        }
        _write_golden(GOLDEN_FILE, updated_golden)
        golden = updated_golden
        print(f"\nUpdated golden baseline: {GOLDEN_FILE}")

    plots_dir = Path(os.environ["NPHASE_TEST_PLOTS_DIR"]) if os.environ.get("NPHASE_TEST_PLOTS_DIR") else tmp_path / "Plots"
    plots_dir.mkdir(parents=True, exist_ok=True)
    phased_plot_path = plots_dir / f"{strain}_phasedVis.png"
    coverage_plot_path = plots_dir / f"{strain}_coverageVis.png"
    _generate_comparison_phasing_plot(
        golden["plot_data"]["phased_simple"],
        actual_phased_simple,
        strain,
        phased_plot_path,
    )
    _generate_comparison_coverage_plot(
        golden["plot_data"]["cov_vis"],
        actual_cov_vis,
        strain,
        coverage_plot_path,
    )
    for plot_file in (phased_plot_path, coverage_plot_path):
        assert plot_file.is_file() and plot_file.stat().st_size > 0, f"Missing or empty plot: {plot_file}"

    report = _format_quality_report(actual_metrics, golden["metrics"])
    print("\n" + report)

    expected_clusters = golden["clusters"]
    matches_golden = (
        actual_clusters == expected_clusters and actual_digests == golden["file_digests"]
    )
    _write_metrics_json(actual_metrics, golden["metrics"], actual_digests, matches_golden)

    assert len(actual_clusters) == len(expected_clusters), (
        f"Cluster count changed: got {len(actual_clusters)}, expected {len(expected_clusters)}\n\n{report}"
    )

    for idx, (actual, expected) in enumerate(zip(actual_clusters, expected_clusters)):
        if actual != expected:
            actual_reads = set(actual["reads"])
            expected_reads = set(expected["reads"])
            actual_vars = {tuple(v) for v in actual["variants"]}
            expected_vars = {tuple(v) for v in expected["variants"]}
            raise AssertionError(
                f"Cluster {idx} mismatch: "
                f"reads actual={len(actual['reads'])} expected={len(expected['reads'])} "
                f"(sym_diff={len(actual_reads ^ expected_reads)}), "
                f"variants actual={len(actual['variants'])} expected={len(expected['variants'])} "
                f"(sym_diff={len(actual_vars ^ expected_vars)})\n\n{report}"
            )

    for suffix, expected_digest in golden["file_digests"].items():
        actual_digest = actual_digests[suffix]
        assert actual_digest == expected_digest, (
            f"Output file '{suffix}' changed: got {actual_digest}, expected {expected_digest}\n\n{report}"
        )
