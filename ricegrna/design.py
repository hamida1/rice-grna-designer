"""sgRNA identification and heuristic ranking for SpCas9 in rice.

SpCas9 recognises a 5'-NGG-3' PAM immediately 3' of a 20 nt protospacer and
cuts the duplex between protospacer positions 17 and 18, that is 3 bp 5' of
the PAM.

The on-target score here is a transparent penalty model built from design rules
in common use for monocot genome editing. It is NOT a machine-learned activity
predictor. Use it to shortlist and to reject poor guides; confirm a final
choice against a trained scorer such as Doench/Fusi Rule Set 2 (CRISPOR,
CHOPCHOP) before you order oligos.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

PAM_LENGTH = 3
SPACER_LENGTH = 20
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Pol III promoters used for sgRNA expression in rice. OsU6 initiates on G,
# OsU3 on A; the first base of the spacer is therefore worth reporting.
PROMOTER_FIRST_BASE = {"G": "OsU6", "A": "OsU3"}


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA string."""
    return sequence.translate(COMPLEMENT)[::-1]


def gc_fraction(sequence: str) -> float:
    """GC content of a sequence, as a fraction between 0 and 1."""
    if not sequence:
        return 0.0
    return (sequence.count("G") + sequence.count("C")) / len(sequence)


def longest_homopolymer(sequence: str) -> tuple[str, int]:
    """Return the longest single-base run and its length."""
    best_base, best_run = "", 0
    for match in re.finditer(r"(.)\1*", sequence):
        if len(match.group(0)) > best_run:
            best_base, best_run = match.group(1), len(match.group(0))
    return best_base, best_run


def self_complementarity(spacer: str, word: int = 5) -> int:
    """Count k-mers whose reverse complement also occurs in the spacer.

    A crude proxy for hairpin formation within the guide, which can reduce
    loading into the Cas9 ribonucleoprotein.
    """
    hits = 0
    for index in range(len(spacer) - word + 1):
        kmer = spacer[index : index + word]
        if reverse_complement(kmer) in spacer[index + word :]:
            hits += 1
    return hits


@dataclass
class GuideRNA:
    """One candidate sgRNA against a target sequence."""

    spacer: str
    pam: str
    strand: str  # "+" or "-" relative to the supplied target sequence
    start: int  # 0-based start of the spacer on the supplied sequence
    end: int  # exclusive end of the spacer on the supplied sequence
    cut_site: int  # 0-based position on the supplied sequence, blunt cut
    gc: float
    score: float
    warnings: list[str] = field(default_factory=list)
    relative_position: float | None = None  # fraction along the target
    recommended_promoter: str | None = None
    offtargets: dict | None = None

    @property
    def full_site(self) -> str:
        """Protospacer plus PAM, as it reads on the protospacer strand."""
        return f"{self.spacer}{self.pam}"

    @property
    def oligo_forward(self) -> str:
        """Spacer as a cloning oligo, 5'->3'. Add your vector overhang."""
        return self.spacer

    @property
    def oligo_reverse(self) -> str:
        """Reverse complement of the spacer, for duplex annealing."""
        return reverse_complement(self.spacer)

    def as_row(self) -> dict:
        """Flatten to a dict suitable for a CSV row or a DataFrame."""
        row = {
            "spacer": self.spacer,
            "pam": self.pam,
            "strand": self.strand,
            "start_1based": self.start + 1,
            "end_1based": self.end,
            "cut_site_1based": self.cut_site + 1,
            "gc_percent": round(self.gc * 100, 1),
            "score": round(self.score, 1),
            "relative_position": (
                None if self.relative_position is None else round(self.relative_position, 3)
            ),
            "recommended_promoter": self.recommended_promoter or "",
            "warnings": "; ".join(self.warnings),
        }
        if self.offtargets:
            row.update(
                {
                    "offtarget_mm0": self.offtargets.get("mm0", ""),
                    "offtarget_mm1": self.offtargets.get("mm1", ""),
                    "offtarget_mm2": self.offtargets.get("mm2", ""),
                    "offtarget_mm3": self.offtargets.get("mm3", ""),
                    "specificity_score": self.offtargets.get("specificity_score", ""),
                }
            )
        return row


def find_pam_sites(sequence: str, spacer_length: int = SPACER_LENGTH) -> list[dict]:
    """Find every NGG site on both strands with room for a full spacer.

    Overlapping PAMs are all reported, so the search uses a lookahead.
    """
    sequence = sequence.upper()
    sites: list[dict] = []

    for match in re.finditer(r"(?=([ACGTN]GG))", sequence):
        pam_start = match.start()
        spacer_start = pam_start - spacer_length
        if spacer_start < 0:
            continue
        spacer = sequence[spacer_start:pam_start]
        pam = sequence[pam_start : pam_start + PAM_LENGTH]
        if len(pam) < PAM_LENGTH or "N" in spacer:
            continue
        sites.append(
            {
                "spacer": spacer,
                "pam": pam,
                "strand": "+",
                "start": spacer_start,
                "end": pam_start,
                # Blunt cut 3 bp 5' of the PAM, i.e. between spacer 17 and 18.
                "cut_site": pam_start - 3,
            }
        )

    revcomp = reverse_complement(sequence)
    length = len(sequence)
    for match in re.finditer(r"(?=([ACGTN]GG))", revcomp):
        pam_start = match.start()
        spacer_start = pam_start - spacer_length
        if spacer_start < 0:
            continue
        spacer = revcomp[spacer_start:pam_start]
        pam = revcomp[pam_start : pam_start + PAM_LENGTH]
        if len(pam) < PAM_LENGTH or "N" in spacer:
            continue
        # Map back to plus-strand coordinates of the supplied sequence.
        plus_start = length - pam_start
        plus_end = plus_start + spacer_length
        sites.append(
            {
                "spacer": spacer,
                "pam": pam,
                "strand": "-",
                "start": plus_start,
                "end": plus_end,
                "cut_site": length - (pam_start - 3),
            }
        )

    sites.sort(key=lambda site: (site["start"], site["strand"]))
    return sites


def score_guide(
    spacer: str,
    pam: str,
    relative_position: float | None = None,
) -> tuple[float, list[str]]:
    """Score a spacer out of 100 and list the reasons for every deduction.

    Penalties, each documented in the README:
      GC outside 40-65%        up to 25
      GC outside 30-75%        further 15
      TTTT in spacer           30  (terminates Pol III transcription)
      run of >= 5 of any base  10
      G at the 3' end absent   0   (no penalty, reported only)
      self-complementarity     up to 12
      target in last third     15  (late truncations are often functional)
      target in first 5%       10  (downstream ATG can rescue the frame)
      TT at positions 19-20    5   (3'-end identity affects cleavage)
    """
    spacer = spacer.upper()
    score = 100.0
    warnings: list[str] = []

    gc = gc_fraction(spacer)
    if not 0.40 <= gc <= 0.65:
        distance = min(abs(gc - 0.40), abs(gc - 0.65))
        penalty = min(25.0, distance * 125)
        score -= penalty
        warnings.append(f"GC {gc * 100:.0f}% outside the 40-65% window")
    if gc < 0.30 or gc > 0.75:
        score -= 15.0
        warnings.append(f"GC {gc * 100:.0f}% is extreme; efficiency is usually poor")

    if "TTTT" in spacer:
        score -= 30.0
        warnings.append("contains TTTT, which terminates Pol III transcription")

    base, run = longest_homopolymer(spacer)
    if run >= 5 and "TTTT" not in spacer:
        score -= 10.0
        warnings.append(f"homopolymer run of {run} {base}")

    hairpins = self_complementarity(spacer)
    if hairpins:
        penalty = min(12.0, 4.0 * hairpins)
        score -= penalty
        warnings.append(f"{hairpins} self-complementary 5-mer(s); possible hairpin")

    if spacer.endswith("TT"):
        score -= 5.0
        warnings.append("ends in TT; 3'-proximal purines cleave better")

    if relative_position is not None:
        if relative_position > 0.667:
            score -= 15.0
            warnings.append("cut in the 3' third of the CDS; truncated protein may stay active")
        elif relative_position < 0.05:
            score -= 10.0
            warnings.append("cut very close to the start codon; a downstream ATG may re-initiate")

    return max(0.0, min(100.0, score)), warnings


def design_guides(
    sequence: str,
    min_score: float = 0.0,
    min_gc: float = 0.20,
    max_gc: float = 0.85,
    exclude_tttt: bool = False,
    top: int | None = None,
    coding: bool = True,
) -> list[GuideRNA]:
    """Design and rank sgRNAs against a target sequence.

    Parameters
    ----------
    sequence
        Target DNA, 5'->3'. A CDS for knockouts, or genomic sequence when you
        are editing a promoter or a splice site.
    min_score, min_gc, max_gc, exclude_tttt
        Filters applied before ranking.
    top
        Keep only this many best-scoring guides.
    coding
        True when the sequence is a CDS, so that position along the gene is
        taken into account.
    """
    sequence = sequence.upper()
    if len(sequence) < SPACER_LENGTH + PAM_LENGTH:
        raise ValueError(
            f"Target is only {len(sequence)} bp; at least "
            f"{SPACER_LENGTH + PAM_LENGTH} bp are needed for one guide."
        )

    guides: list[GuideRNA] = []
    for site in find_pam_sites(sequence):
        spacer = site["spacer"]
        gc = gc_fraction(spacer)
        if gc < min_gc or gc > max_gc:
            continue
        if exclude_tttt and "TTTT" in spacer:
            continue

        relative = site["cut_site"] / len(sequence) if coding else None
        score, warnings = score_guide(spacer, site["pam"], relative)
        if score < min_score:
            continue

        guides.append(
            GuideRNA(
                spacer=spacer,
                pam=site["pam"],
                strand=site["strand"],
                start=site["start"],
                end=site["end"],
                cut_site=site["cut_site"],
                gc=gc,
                score=score,
                warnings=warnings,
                relative_position=relative,
                recommended_promoter=PROMOTER_FIRST_BASE.get(spacer[0]),
            )
        )

    guides.sort(key=lambda guide: (-guide.score, guide.start))
    return guides[:top] if top else guides
