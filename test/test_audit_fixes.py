import pytest

from cutseq.common import (
    load_adapters_no_auto_inline,
    remove_fq_suffix,
)
from cutseq.grammar import (
    CompiledScheme,
    _compile_template,
    _xform_slice,
    parse_scheme,
    parse_scheme_parts,
)
from cutseq.primers import _site_boundaries, _site_boundary
from cutseq.run import (
    IsUntrimmedAny,
    LowAverageQuality,
    NoCassette,
    _reorder_inputs_first,
)


class _FakeAdapter:
    def __init__(self, seq):
        self.sequence = seq


class _FakeMatch:
    def __init__(self, adapter):
        self.adapter = adapter


class _FakeInfo:
    def __init__(self, matches):
        self.matches = matches


class _FakeRead:
    def __init__(self, seq, qual=None):
        self.sequence = seq
        self.qualities = qual

    def __len__(self):
        return len(self.sequence)


def test_modifiers_cache_reused():
    ori, left, right = parse_scheme("ACACGACGCTCTTCCGATCTXXX-XXXXXXNNNNNNNNAGATCGGAAGAGCACACGTC")
    cs = CompiledScheme(ori, left, right)
    m1 = cs.modifiers(paired=True)
    m2 = cs.modifiers(paired=True)
    assert m1[0] is m2[0]
    assert m1[1] is m2[1]


def test_site_boundary_enforces_min_primer_match():
    r1_site = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
    r2_site = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    for short in ("", "A", "T", "CT", "ATCT", "CCGATCT"):
        assert _site_boundary(short, r1_site, "R1") is None
        assert _site_boundaries(short, r1_site, "R1") == []
    for short in ("", "A", "AG", "AGATCG"):
        assert _site_boundary(short, r2_site, "R2") is None
        assert _site_boundaries(short, r2_site, "R2") == []
    assert _site_boundary(r1_site, r1_site, "R1") == len(r1_site)
    assert _site_boundary(r2_site, r2_site, "R2") == 0


def test_slice_negative_end_inclusive():
    assert _xform_slice("ABCDEF", (1, -1)) == "ABCDEF"
    assert _xform_slice("ABCDEF", (2, -2)) == "BCDE"
    assert _xform_slice("ABCDEF", (1, 3)) == "ABC"


def test_unbalanced_brace_raises_clean_error():
    with pytest.raises(ValueError, match="unbalanced"):
        _compile_template("{id", False, [], [])


def test_nested_multi_arg_transform_compiles():
    _, left, right = parse_scheme("acgtNNNNNNNN+agatcg")
    fields, uses = _compile_template("left(slice({1}, 1, 4), 2)", True, left, right)
    assert uses is True
    assert len(fields) == 1
    assert fields[0][4] == (("slice", (1, 4)), ("left", (2,)))


def test_yaml_part_validation():
    with pytest.raises(ValueError, match="mapping"):
        parse_scheme_parts(["not_a_dict"])
    with pytest.raises(ValueError, match="integer"):
        parse_scheme_parts([{"type": "capture", "length": True}])
    with pytest.raises(ValueError, match="single uppercase base"):
        parse_scheme_parts([{"type": "polytail", "base": "a"}])
    with pytest.raises(ValueError, match="single uppercase base"):
        parse_scheme_parts([{"type": "polytail", "base": "AA"}])


def test_no_auto_inline_names_uppercased():
    names = load_adapters_no_auto_inline()
    assert all(n == n.upper() for n in names)


def test_remove_fq_suffix_extended():
    assert remove_fq_suffix("s_R1.fastq.gz") == "s"
    assert remove_fq_suffix("s_1.fq.bz2") == "s"
    assert remove_fq_suffix("s_2.FQ.XZ") == "s"
    assert remove_fq_suffix("s.fasta.gz") == "s"
    assert remove_fq_suffix("s.fa") == "s"


def test_reorder_inputs_first_handles_equals_options():
    arities = {"-A": 1, "--adapter-scheme": 1, "-o": "many", "--threads": 1}
    argv = ["--adapter-scheme=TAKARAV3", "--threads=2", "-o", "o1.fq", "o2.fq", "i1.fq", "i2.fq"]
    out = _reorder_inputs_first(argv, arities)
    assert out[:2] == ["i1.fq", "i2.fq"]


def test_identity_filters_and_low_avg_quality():
    a1 = _FakeAdapter("ACGT")
    a2 = _FakeAdapter("ACGT")  # same sequence, distinct object!
    assert IsUntrimmedAny([a1]).test(_FakeRead("ACGT"), _FakeInfo([_FakeMatch(a2)])) is True
    assert IsUntrimmedAny([a1]).test(_FakeRead("ACGT"), _FakeInfo([_FakeMatch(a1)])) is False
    assert NoCassette([a1]).test(_FakeRead("ACGT"), _FakeInfo([_FakeMatch(a2)])) is True
    assert NoCassette([a1]).test(_FakeRead("ACGT"), _FakeInfo([_FakeMatch(a1)])) is False
    # Phred '5' = ord('5') - 33 = 20
    assert LowAverageQuality(20).test(_FakeRead("AAAA", "5555"), _FakeInfo([])) is False
    assert LowAverageQuality(21).test(_FakeRead("AAAA", "5555"), _FakeInfo([])) is True


def test_slice_zero_returns_empty():
    assert _xform_slice("ABCDEF", (1, 0)) == ""
    assert _xform_slice("ABCDEF", (0, 3)) == ""


def test_parse_nodes_respects_word_boundaries():
    _, left, right = parse_scheme("acgtNNNNNNNN+agatcg")
    fields, uses = _compile_template("xlen({1})_rc({1})", True, left, right)
    assert uses is True
    assert fields[0] == ("lit", "xlen(")
    assert fields[1][0] == "ref"
    assert fields[2] == ("lit", ")_")
    assert fields[3][0] == "ref"


def test_tokenize_rejects_empty_back_adapter():
    from cutseq.grammar import tokenize

    for bad in (">", "ACGT>", ">+ACGT", ">>ACGT"):
        with pytest.raises(ValueError, match="empty back adapter"):
            tokenize(bad)


def test_yaml_rejects_non_string_seq():
    with pytest.raises(ValueError, match="non-empty string"):
        parse_scheme_parts([{"type": "adapter", "seq": 1234}])
    with pytest.raises(ValueError, match="non-empty string"):
        parse_scheme_parts([{"type": "inline", "seq": ["ACGT"]}])


def test_reorder_inputs_first_handles_glued_short_options():
    arities = {"-q": 1, "-t": 1, "-A": 1, "-m": 1, "-o": "many"}
    argv = ["-q20", "-t4", "-ATAKARAV3", "-o", "o1.fq", "o2.fq", "i1.fq", "i2.fq"]
    out = _reorder_inputs_first(argv, arities)
    assert out[:2] == ["i1.fq", "i2.fq"]
