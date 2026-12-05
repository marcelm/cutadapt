import pytest

from cutadapt.cli import main
from cutadapt.report import (
    Statistics,
    full_report,
    safe_divide,
    add_if_not_none,
)


def test_safe_divide():
    assert safe_divide(1, 0) == 0
    assert safe_divide(5, 2) == 2.5


def test_add_if_not_none():
    assert add_if_not_none(3, 5) == 8
    assert add_if_not_none(3, None) == 3
    assert add_if_not_none(None, 5) == 5

@pytest.mark.parametrize("paired", [False, True])
@pytest.mark.parametrize("discard", [False, True])
def test_signals_for_demultiplexing_discard_filter(tmp_path, paired, discard):
    read1 = tmp_path / "r1.fq"
    read2 = tmp_path / "r2.fq"
    read1.write_text("@hit\nACGTAAAA\n+\nIIIIIIII\n@miss\nTTAATTTT\n+\nIIIIIIII\n")
    read2.write_text(read1.read_text())
    args = ["-g", "first=^ACGT", "-g", "second=^CCAA",
            "-o", str(tmp_path / "out.{name}.1.fq")]
    if paired:
        args += ["-p", str(tmp_path / "out.{name}.2.fq")]
    if discard:
        args += ["--discard-untrimmed"]
    args += [str(read1)] + ([str(read2)] if paired else [])

    stat = main(args)
    assert ("discarded as untrimmed" in full_report(stat, 0.1, 0.5)) == discard
    expected = 1 if discard else None
    assert stat.as_json()["read_counts"]["filtered"]["discard_untrimmed"] == expected

    combined = Statistics()
    combined += stat
    combined += stat
    combined_count = 2 if discard else None
    assert combined.as_json()["read_counts"]["filtered"]["discard_untrimmed"] == combined_count
