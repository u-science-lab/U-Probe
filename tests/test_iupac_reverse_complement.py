"""Reverse complement of IUPAC codes: a minus-strand exon with R, Y, ... must not get NUL characters."""
from pyfaidx import Fasta

from uprobe.core.gen.fun import _read_segment
from uprobe.core.utils import reverse_complement


def test_iupac_codes_are_complemented():
    assert reverse_complement("ACGTN") == "NACGT"
    assert reverse_complement("RYKMBVDHSWN") == "NWSDHBVKMRY"
    assert reverse_complement("acgtRy") == "rYacgt"
    assert reverse_complement("ACGU") == "ACGT"


def test_reverse_complement_never_writes_nul():
    for code in range(32, 127):
        assert "\0" not in reverse_complement(chr(code))
    assert reverse_complement("AC-GT") == "AC-GT"


def test_minus_strand_segment_with_iupac_code(tmp_path):
    fasta = tmp_path / "g.fa"
    fasta.write_text(">c1\nAACCRGGTTK\n")
    with Fasta(str(fasta)) as fa:
        assert _read_segment(fa, "c1", 1, 10, "-") == "MAACCYGGTT"
