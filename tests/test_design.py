"""Tests for PAM finding, coordinate mapping and scoring."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from ricegrna.design import (  # noqa: E402
    design_guides,
    find_pam_sites,
    gc_fraction,
    longest_homopolymer,
    reverse_complement,
    score_guide,
)
from ricegrna.offtarget import aggregate_specificity, hsu_score  # noqa: E402


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("AAACCCGGGTTT") == "AAACCCGGGTTT"


def test_gc_fraction():
    assert gc_fraction("GCGC") == 1.0
    assert gc_fraction("ATAT") == 0.0
    assert gc_fraction("ATGC") == 0.5
    assert gc_fraction("") == 0.0


def test_longest_homopolymer():
    assert longest_homopolymer("AATTTTCG") == ("T", 4)
    assert longest_homopolymer("ACGT") in (("A", 1), ("C", 1), ("G", 1), ("T", 1))


def test_plus_strand_site_is_located_correctly():
    spacer = "ACGTACGTACGTACGTACGT"
    target = "TTTT" + spacer + "AGG" + "CCCC"
    sites = [s for s in find_pam_sites(target) if s["strand"] == "+"]
    match = [s for s in sites if s["spacer"] == spacer]
    assert len(match) == 1
    site = match[0]
    assert site["pam"] == "AGG"
    assert site["start"] == 4
    assert site["end"] == 24
    # Blunt cut 3 bp 5' of the PAM, between spacer positions 17 and 18.
    assert site["cut_site"] == 21
    assert target[site["start"] : site["end"]] == spacer


def test_minus_strand_site_maps_back_to_plus_coordinates():
    spacer = "ACGTACGTACGTACGTACGT"
    protospacer_strand = spacer + "AGG"
    # Place the reverse complement of (spacer + PAM) on the plus strand.
    target = "TTTTTT" + reverse_complement(protospacer_strand) + "AAAAAA"
    sites = [s for s in find_pam_sites(target) if s["strand"] == "-"]
    match = [s for s in sites if s["spacer"] == spacer]
    assert len(match) == 1
    site = match[0]
    assert site["pam"] == "AGG"
    # The spacer occupies plus coordinates 9..29; the PAM sits to its left.
    assert reverse_complement(target[site["start"] : site["end"]]) == spacer
    assert reverse_complement(target[site["start"] - 3 : site["start"]]) == "AGG"
    assert site["cut_site"] == site["start"] + 3


def test_overlapping_pams_are_all_reported():
    # GGGG carries NGG at two offsets; both should be found.
    target = "A" * 25 + "GGGG"
    starts = {site["start"] for site in find_pam_sites(target) if site["strand"] == "+"}
    assert len(starts) >= 2


def test_tttt_is_penalised_heavily():
    clean = "ACGTACGACGTACGACGTAC"
    poly_t = "ACGTTTTACGTACGACGTAC"
    clean_score, _ = score_guide(clean, "AGG")
    poly_score, warnings = score_guide(poly_t, "AGG")
    assert poly_score < clean_score - 25
    assert any("TTTT" in warning for warning in warnings)


def test_extreme_gc_is_penalised():
    at_rich = "ATATATATATATATATATAT"
    score, warnings = score_guide(at_rich, "AGG")
    assert score < 65
    assert any("GC" in warning for warning in warnings)


def test_three_prime_third_is_penalised():
    spacer = "ACGTACGACGTACGACGTAC"
    early, _ = score_guide(spacer, "AGG", relative_position=0.3)
    late, warnings = score_guide(spacer, "AGG", relative_position=0.9)
    assert late == early - 15
    assert any("3' third" in warning for warning in warnings)


def test_design_guides_ranks_and_filters():
    import random

    random.seed(11)
    sequence = "".join(random.choice("ACGT") for _ in range(900))
    guides = design_guides(sequence, coding=True)
    assert guides, "a 900 bp random sequence should contain NGG sites"
    scores = [guide.score for guide in guides]
    assert scores == sorted(scores, reverse=True)
    for guide in guides:
        assert len(guide.spacer) == 20
        assert guide.pam[1:] == "GG"
        if guide.strand == "+":
            assert sequence[guide.start : guide.end] == guide.spacer
        else:
            assert reverse_complement(sequence[guide.start : guide.end]) == guide.spacer

    strict = design_guides(sequence, min_score=90, exclude_tttt=True, coding=True)
    assert all(guide.score >= 90 for guide in strict)
    assert all("TTTT" not in guide.spacer for guide in strict)
    assert len(strict) <= len(guides)


def test_short_target_is_rejected():
    try:
        design_guides("ACGT")
    except ValueError as error:
        assert "at least" in str(error)
    else:
        raise AssertionError("a 4 bp target should raise ValueError")


def test_hsu_score_behaviour():
    assert hsu_score([]) == 1.0
    # A PAM-proximal mismatch should cost more than a PAM-distal one.
    assert hsu_score([20]) < hsu_score([1])
    assert 0.0 <= hsu_score([18, 19, 20]) <= 1.0


def test_aggregate_specificity_bounds():
    assert aggregate_specificity([]) == 100.0
    assert aggregate_specificity([1.0]) == 50.0
    assert aggregate_specificity([0.5, 0.5]) < 100.0


if __name__ == "__main__":
    failures = 0
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            try:
                function()
                print(f"PASS {name}")
            except Exception as error:  # noqa: BLE001
                failures += 1
                print(f"FAIL {name}: {error}")
    print(f"\n{failures} failure(s)")
    raise SystemExit(1 if failures else 0)
