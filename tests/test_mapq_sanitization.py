from pathlib import Path

from bin import nPhasePipelineFunctions as nPhaseFunctions


def test_sanitize_sam_mapq_clamps_invalid_values(tmp_path: Path):
    in_sam = tmp_path / "input.sam"
    out_sam = tmp_path / "output.sam"

    lines = [
        "@HD\tVN:1.6\tSO:unsorted\n",
        "@SQ\tSN:chr1\tLN:1000\n",
        "r_zero\t0\tchr1\t10\t0\t5M\t*\t0\t0\tACGTG\tIIIII\n",
        "r_valid\t0\tchr1\t20\t60\t5M\t*\t0\t0\tACGTG\tIIIII\tNM:i:0\n",
        "r_255\t0\tchr1\t30\t255\t5M\t*\t0\t0\tACGTG\tIIIII\n",
        "r_intmin\t0\tchr1\t40\t-2147483648\t5M\t*\t0\t0\tACGTG\tIIIII\tAS:i:10\n",
        "r_neg1\t0\tchr1\t50\t-1\t5M\t*\t0\t0\tACGTG\tIIIII\n",
        "r_256\t0\tchr1\t60\t256\t5M\t*\t0\t0\tACGTG\tIIIII\n",
        "r_star\t0\tchr1\t70\t*\t5M\t*\t0\t0\tACGTG\tIIIII\n",
    ]
    original_content = "".join(lines)
    in_sam.write_text(original_content, encoding="utf-8")

    count = nPhaseFunctions.sanitizeSamMapQ(str(in_sam), str(out_sam))

    assert count == 4
    assert in_sam.read_text(encoding="utf-8") == original_content

    expected = [
        lines[0],
        lines[1],
        lines[2],
        lines[3],
        lines[4],
        "r_intmin\t0\tchr1\t40\t0\t5M\t*\t0\t0\tACGTG\tIIIII\tAS:i:10\n",
        "r_neg1\t0\tchr1\t50\t0\t5M\t*\t0\t0\tACGTG\tIIIII\n",
        "r_256\t0\tchr1\t60\t0\t5M\t*\t0\t0\tACGTG\tIIIII\n",
        "r_star\t0\tchr1\t70\t0\t5M\t*\t0\t0\tACGTG\tIIIII\n",
    ]
    assert out_sam.read_text(encoding="utf-8").splitlines(keepends=True) == expected


def test_sanitize_sam_mapq_empty_file(tmp_path: Path):
    in_sam = tmp_path / "empty.sam"
    out_sam = tmp_path / "empty_out.sam"
    in_sam.write_text("", encoding="utf-8")

    count = nPhaseFunctions.sanitizeSamMapQ(str(in_sam), str(out_sam))

    assert count == 0
    assert out_sam.read_text(encoding="utf-8") == ""


def test_long_read_mapping_sanitizes_before_samtools(tmp_path: Path, monkeypatch):
    raw_sam_content = (
        "@HD\tVN:1.6\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        "read_bad\t0\tchr1\t10\t-2147483648\t5M\t*\t0\t0\tACGTG\tIIIII\n"
        "read_ok\t0\tchr1\t20\t60\t5M\t*\t0\t0\tACGTG\tIIIII\n"
    )
    commands_seen = []

    class DummyCompleted:
        stderr = ""
        stdout = ""

    def fake_run(cmd, **kwargs):
        commands_seen.append(cmd)
        if cmd[0] == "ngmlr":
            out_path = Path(cmd[cmd.index("-o") + 1])
            out_path.write_text(raw_sam_content, encoding="utf-8")
        elif cmd[0] == "samtools" and cmd[1] == "view" and "-F" in cmd:
            in_path = Path(cmd[cmd.index("-o") - 1])
            text = in_path.read_text(encoding="utf-8")
            assert "-2147483648" not in text
            assert "read_bad\t0\tchr1\t10\t0\t5M" in text
            assert "read_ok\t0\tchr1\t20\t60\t5M" in text
            out_path = Path(cmd[cmd.index("-o") + 1])
            out_path.write_text(text, encoding="utf-8")
        elif cmd[0] == "samtools" and cmd[1] in ("sort", "view"):
            out_path = Path(cmd[cmd.index("-o") + 1])
            in_idx = 2 if cmd[1] == "sort" else 2
            out_path.write_text(Path(cmd[in_idx]).read_text(encoding="utf-8"), encoding="utf-8")
        return DummyCompleted()

    monkeypatch.setattr(nPhaseFunctions.subprocess, "run", fake_run)

    log, msg = nPhaseFunctions.longReadMapping(
        strainName="sample",
        longReads=str(tmp_path / "reads.fq"),
        reference=str(tmp_path / "ref.fa"),
        outputFolder=str(tmp_path),
        flag="260",
        longReadPlatform="ont",
        threads="2",
    )

    assert msg == "Long reads successfully mapped to reference"
    assert "SANITIZE MAPQ: clamped 1 invalid MAPQ value(s)" in log
    assert len(commands_seen) == 4
    assert not (tmp_path / "sample.sam").exists()
    assert not (tmp_path / "sample.sanitized.sam").exists()
    assert not (tmp_path / "sample.pass.sam").exists()
    assert not (tmp_path / "sample.sorted.header.sam").exists()
    assert (tmp_path / "sample.sorted.sam").is_file()


def test_long_read_mapping_handles_missing_ngmlr_output(tmp_path: Path, monkeypatch):
    class DummyCompleted:
        stderr = "ngmlr failed"
        stdout = ""

    def fake_run(cmd, **kwargs):
        assert cmd[0] == "ngmlr"
        return DummyCompleted()

    monkeypatch.setattr(nPhaseFunctions.subprocess, "run", fake_run)

    log, msg = nPhaseFunctions.longReadMapping(
        strainName="sample",
        longReads=str(tmp_path / "reads.fq"),
        reference=str(tmp_path / "ref.fa"),
        outputFolder=str(tmp_path),
        flag="260",
        longReadPlatform="ont",
        threads="2",
    )

    assert msg == "Long reads not mapped to reference"
    assert "ngmlr failed" in log
