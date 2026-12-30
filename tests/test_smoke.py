import sys


def test_imports():
    import bin.nPhase
    import bin.nPhaseCleaning
    import bin.nPhasePipeline
    import bin.nPhasePipelineFunctions

    assert bin.nPhase is not None
    assert bin.nPhaseCleaning is not None
    assert bin.nPhasePipeline is not None
    assert bin.nPhasePipelineFunctions is not None


def test_cli_version(monkeypatch, capsys):
    import bin.nPhasePipeline as pipeline

    monkeypatch.setattr(sys, "argv", ["nphase", "--version"])
    try:
        pipeline.main()
    except SystemExit as exc:
        assert exc.code == 0
    else:
        raise AssertionError("Expected SystemExit(0) from --version")

    captured = capsys.readouterr()
    assert "nPhase" in captured.out
    assert pipeline.__version__ in captured.out


def test_identity_and_consensus():
    from bin.nPhase import consensus, identity

    cluster_a = {
        "chr1:10": {"demo": {"A": 0.9, "C": 0.1}, "stats": {"N": 10, "total": 10}},
        "chr1:20": {"demo": {"G": 1.0}, "stats": {"N": 5, "total": 5}},
    }
    cluster_b = {
        "chr1:10": {"demo": {"A": 0.7, "C": 0.3}, "stats": {"N": 10, "total": 10}},
        "chr1:30": {"demo": {"T": 0.5, "A": 0.5}, "stats": {"N": 8, "total": 8}},
    }

    merged = identity(cluster_a, cluster_b, {"chr1:10"})

    assert merged["chr1:10"]["stats"] == {"N": 20, "total": 20}
    assert merged["chr1:10"]["demo"]["A"] == 0.8
    assert merged["chr1:10"]["demo"]["C"] == 0.2
    assert merged["chr1:20"] == cluster_a["chr1:20"]
    assert merged["chr1:30"] == cluster_b["chr1:30"]

    result = consensus(merged)
    assert result == frozenset({"chr1:10=A", "chr1:20=G", "chr1:30=T", "chr1:30=A"})
