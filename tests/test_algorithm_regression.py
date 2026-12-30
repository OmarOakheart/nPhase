import gzip
import hashlib
import json
import os
import shutil
from collections import defaultdict
from pathlib import Path

from bin import nPhasePipelineFunctions as nPhaseFunctions
from bin.nPhase import nPhase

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


def _write_step_summary(actual: dict, expected: dict) -> None:
    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if not summary_path:
        return
    rows = [
        ("Clusters", str(actual["cluster_count"]), str(expected["cluster_count"]),
         f"{actual['cluster_count'] - expected['cluster_count']:+d}"),
        ("Global SNP agree", f"{actual['global_snp_agreement'] * 100:.2f}%",
         f"{expected['global_snp_agreement'] * 100:.2f}%",
         f"{(actual['global_snp_agreement'] - expected['global_snp_agreement']) * 100:+.2f}pp"),
        ("Mean discordance", f"{actual['mean_discordance'] * 100:.2f}%",
         f"{expected['mean_discordance'] * 100:.2f}%",
         f"{(actual['mean_discordance'] - expected['mean_discordance']) * 100:+.2f}pp"),
        ("Cov-wtd discordance", f"{actual['cov_weighted_discordance'] * 100:.2f}%",
         f"{expected['cov_weighted_discordance'] * 100:.2f}%",
         f"{(actual['cov_weighted_discordance'] - expected['cov_weighted_discordance']) * 100:+.2f}pp"),
    ]
    md = [
        "### SaCe_Chr2 Quality Summary",
        "| Metric | Actual | Golden | Delta |",
        "| :--- | ---: | ---: | ---: |",
        *[f"| {label} | {a} | {e} | {d} |" for label, a, e, d in rows],
        "",
        "Contiguity & coverage plots (`phasedVis.png`, `coverageVis.png`) are uploaded in the `phasing-plots` artifact.",
        "",
    ]
    with open(summary_path, "a", encoding="utf-8") as fh:
        fh.write("\n".join(md))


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

    plots_dir = Path(os.environ["NPHASE_TEST_PLOTS_DIR"]) if os.environ.get("NPHASE_TEST_PLOTS_DIR") else tmp_path / "Plots"
    plots_dir.mkdir(parents=True, exist_ok=True)
    plot_prefix = str(plots_dir / f"{strain}_")
    nPhaseFunctions.simplifyDataVis(str(phased_full_path), str(phased_simple_path), 1000)
    nPhaseFunctions.generatePhasingVis(str(phased_simple_path), plot_prefix)
    nPhaseFunctions.generateCoverageVis(str(cov_vis_path), plot_prefix)

    for plot_name in (f"{strain}_phasedVis.png", f"{strain}_coverageVis.png"):
        plot_file = plots_dir / plot_name
        assert plot_file.is_file() and plot_file.stat().st_size > 0, f"Missing or empty plot: {plot_file}"

    actual_metrics = _compute_quality_metrics(
        snp_path,
        cluster_reads_path,
        variants_path,
        discordance_path,
    )
    report = _format_quality_report(actual_metrics, golden["metrics"])
    print("\n" + report)
    _write_step_summary(actual_metrics, golden["metrics"])

    actual_clusters = _canonical_clusters(cluster_reads_path, variants_path)
    expected_clusters = golden["clusters"]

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
        actual_digest = _canonical_digest(phased_dir / f"{prefix}_{suffix}")
        assert actual_digest == expected_digest, (
            f"Output file '{suffix}' changed: got {actual_digest}, expected {expected_digest}\n\n{report}"
        )
