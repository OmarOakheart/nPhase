import gzip
import hashlib
import json
import shutil
from collections import defaultdict
from pathlib import Path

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

    actual_clusters = _canonical_clusters(
        phased_dir / f"{prefix}_clusterReadNames.tsv",
        phased_dir / f"{prefix}_variants.tsv",
    )
    expected_clusters = golden["clusters"]

    assert len(actual_clusters) == len(expected_clusters), (
        f"Cluster count changed: got {len(actual_clusters)}, expected {len(expected_clusters)}"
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
                f"(sym_diff={len(actual_vars ^ expected_vars)})"
            )

    for suffix, expected_digest in golden["file_digests"].items():
        actual_digest = _canonical_digest(phased_dir / f"{prefix}_{suffix}")
        assert actual_digest == expected_digest, (
            f"Output file '{suffix}' changed: got {actual_digest}, expected {expected_digest}"
        )
