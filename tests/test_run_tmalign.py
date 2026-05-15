import pytest
from scripts.stage2.run_tmalign import parse_tmalign_output, select_tm_score


SAMPLE_OUTPUT = """
Name of Structure_1: candidate.pdb:A Length= 120
Name of Structure_2: PDL1_full.pdb:A Length= 220

Aligned length= 89, RMSD=   3.45, Seq_ID=n_identical/n_aligned= 0.090

TM-score= 0.54321 (if normalized by length of Structure_1, i.e., candidate.pdb:A)
TM-score= 0.23456 (if normalized by length of Structure_2, i.e., PDL1_full.pdb:A)
"""


def test_parse_tmalign_output_extracts_both_scores():
    s1, s2 = parse_tmalign_output(SAMPLE_OUTPUT)
    assert abs(s1 - 0.54321) < 1e-5
    assert abs(s2 - 0.23456) < 1e-5


def test_parse_tmalign_output_raises_on_missing():
    with pytest.raises(ValueError, match="TM-score"):
        parse_tmalign_output("no scores here")


def test_select_tm_score_takes_max():
    score = select_tm_score(0.54, 0.23)
    assert score == 0.54


def test_select_tm_score_handles_reversed():
    score = select_tm_score(0.20, 0.65)
    assert score == 0.65
