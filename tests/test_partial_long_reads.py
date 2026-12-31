from pathlib import Path

from bin import nPhasePipelineFunctions as nPhaseFunctions


def test_is_binary_alignment_file(tmp_path: Path):
    bam_file = tmp_path / "reads.bam"
    bam_file.write_bytes(b"\x1f\x8b\x08\x04dummy-bgzf")

    cram_file = tmp_path / "reads.cram"
    cram_file.write_bytes(b"CRAM\x03\x00dummy")

    headered_sam = tmp_path / "headered.sam"
    headered_sam.write_text("@HD\tVN:1.6\nread1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGTG\tIIIII\n", encoding="utf-8")

    headerless_sam = tmp_path / "headerless.sam"
    headerless_sam.write_text("read1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGTG\tIIIII\n", encoding="utf-8")

    assert nPhaseFunctions.isBinaryAlignmentFile(str(bam_file)) is True
    assert nPhaseFunctions.isBinaryAlignmentFile(str(cram_file)) is True
    assert nPhaseFunctions.isBinaryAlignmentFile(str(headered_sam)) is False
    assert nPhaseFunctions.isBinaryAlignmentFile(str(headerless_sam)) is False


def test_process_mapped_long_reads_bam_preserves_user_file(tmp_path: Path, monkeypatch):
    user_bam = tmp_path / "user.bam"
    original_bytes = b"\x1f\x8b\x08\x04fake-bam-payload"
    user_bam.write_bytes(original_bytes)
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    ref = tmp_path / "ref.fa"

    commands_seen = []

    class DummyCompleted:
        returncode = 0
        stderr = ""
        stdout = ""

    def fake_run(cmd, **kwargs):
        commands_seen.append(cmd)
        out_path = Path(cmd[cmd.index("-o") + 1])
        out_path.write_text("r1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGTG\tIIIII\n", encoding="utf-8")
        return DummyCompleted()

    monkeypatch.setattr(nPhaseFunctions.subprocess, "run", fake_run)

    log, msg = nPhaseFunctions.processMappedLongReads(
        strainName="sample",
        mappedLongReadsPath=str(user_bam),
        reference=str(ref),
        outputFolder=str(out_dir),
        flag="260",
        threads="2",
        removeInput=False,
    )

    assert msg == "Long reads successfully mapped to reference"
    assert "SANITIZE MAPQ" not in log
    assert commands_seen[0] == [
        "samtools",
        "view",
        "-h",
        "-T",
        str(ref),
        "-@",
        "2",
        "-F",
        "260",
        str(user_bam),
        "-o",
        str(out_dir / "sample.pass.sam"),
    ]
    assert user_bam.read_bytes() == original_bytes
    assert not (out_dir / "sample.sanitized.sam").exists()
    assert not (out_dir / "sample.pass.sam").exists()
    assert not (out_dir / "sample.sorted.header.sam").exists()
    assert (out_dir / "sample.sorted.sam").is_file()


def test_process_mapped_long_reads_sam_sanitizes_and_preserves_user_file(tmp_path: Path, monkeypatch):
    user_sam = tmp_path / "user.sam"
    raw_sam_content = (
        "@HD\tVN:1.6\n"
        "@SQ\tSN:chr1\tLN:1000\n"
        "read_bad\t0\tchr1\t10\t-2147483648\t5M\t*\t0\t0\tACGTG\tIIIII\n"
        "read_ok\t0\tchr1\t20\t60\t5M\t*\t0\t0\tACGTG\tIIIII\n"
    )
    user_sam.write_text(raw_sam_content, encoding="utf-8")
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    ref = tmp_path / "ref.fa"

    commands_seen = []

    class DummyCompleted:
        returncode = 0
        stderr = ""
        stdout = ""

    def fake_run(cmd, **kwargs):
        commands_seen.append(cmd)
        if cmd[0] == "samtools" and cmd[1] == "view" and "-F" in cmd:
            assert "-T" in cmd
            in_path = Path(cmd[cmd.index("-o") - 1])
            text = in_path.read_text(encoding="utf-8")
            assert "-2147483648" not in text
            assert "read_bad\t0\tchr1\t10\t0\t5M" in text
            assert "read_ok\t0\tchr1\t20\t60\t5M" in text
            out_path = Path(cmd[cmd.index("-o") + 1])
            out_path.write_text(text, encoding="utf-8")
        else:
            out_path = Path(cmd[cmd.index("-o") + 1])
            out_path.write_text(Path(cmd[2]).read_text(encoding="utf-8"), encoding="utf-8")
        return DummyCompleted()

    monkeypatch.setattr(nPhaseFunctions.subprocess, "run", fake_run)

    log, msg = nPhaseFunctions.processMappedLongReads(
        strainName="sample",
        mappedLongReadsPath=str(user_sam),
        reference=str(ref),
        outputFolder=str(out_dir),
        flag="260",
        threads="2",
        removeInput=False,
    )

    assert msg == "Long reads successfully mapped to reference"
    assert "SANITIZE MAPQ: clamped 1 invalid MAPQ value(s)" in log
    assert len(commands_seen) == 3
    assert user_sam.read_text(encoding="utf-8") == raw_sam_content
    assert not (out_dir / "sample.sanitized.sam").exists()
    assert not (out_dir / "sample.pass.sam").exists()
    assert not (out_dir / "sample.sorted.header.sam").exists()
    assert (out_dir / "sample.sorted.sam").is_file()


def test_process_mapped_long_reads_missing_input(tmp_path: Path):
    log, msg = nPhaseFunctions.processMappedLongReads(
        strainName="sample",
        mappedLongReadsPath=str(tmp_path / "missing.bam"),
        reference=str(tmp_path / "ref.fa"),
        outputFolder=str(tmp_path),
        flag="260",
        threads="2",
        removeInput=False,
    )

    assert log == ""
    assert msg == "Long reads not mapped to reference"
