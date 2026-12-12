"""Off-target scanning against a local IRGSP-1.0 genome FASTA.

The method is a seed-and-extend scan. For each guide, every occurrence of the
PAM-proximal seed is located with a C-level substring search, then the full
20 nt protospacer is compared and mismatches are counted. Only sites with an
NGG or NAG PAM are kept, NAG being the main off-target PAM for SpCas9.

Specificity is reported with the CFD-free aggregate score of
Hsu et al. 2013 (Nat Biotechnol 31:827), the same formula the MIT CRISPR
design site used. It is position-weighted, so distal mismatches cost little.

A seeded scan in Python is adequate for a handful of guides against the 375 Mb
rice genome. For a genome-wide screen, index the genome with bowtie or use
CRISPOR, which also reports CFD scores and annotates the hit features.
"""

from __future__ import annotations

from dataclasses import dataclass

from .design import reverse_complement

# Position-specific mismatch penalties, protospacer position 1 (PAM-distal)
# through 20 (PAM-proximal), from Hsu et al. 2013.
HSU_WEIGHTS = (
    0.000, 0.000, 0.014, 0.000, 0.000,
    0.395, 0.317, 0.000, 0.389, 0.079,
    0.445, 0.508, 0.613, 0.851, 0.732,
    0.828, 0.615, 0.804, 0.685, 0.583,
)

DEFAULT_SEED = 11
DEFAULT_MAX_MISMATCHES = 3


@dataclass
class OffTarget:
    """One genomic site matching a guide within the mismatch limit."""

    chromosome: str
    position: int  # 1-based start of the protospacer
    strand: str
    sequence: str
    pam: str
    mismatches: int

    def as_row(self) -> dict:
        return {
            "chromosome": self.chromosome,
            "position": self.position,
            "strand": self.strand,
            "sequence": self.sequence,
            "pam": self.pam,
            "mismatches": self.mismatches,
        }


def hsu_score(mismatch_positions: list[int]) -> float:
    """Single-site Hsu score for mismatches at the given 1-based positions."""
    if not mismatch_positions:
        return 1.0

    product = 1.0
    for position in mismatch_positions:
        product *= 1.0 - HSU_WEIGHTS[position - 1]

    count = len(mismatch_positions)
    if count > 1:
        mean_distance = (max(mismatch_positions) - min(mismatch_positions)) / (count - 1)
        product *= 1.0 / (((19 - mean_distance) / 19) * 4 + 1)
        product *= 1.0 / (count ** 2)
    return product


def aggregate_specificity(off_scores: list[float]) -> float:
    """Guide-level specificity out of 100, from its off-target site scores."""
    total = 100.0 + sum(score * 100.0 for score in off_scores)
    return 10000.0 / total


def iter_fasta(path: str):
    """Yield (name, sequence) pairs from a FASTA file, one record at a time."""
    name: str | None = None
    chunks: list[str] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


def _mismatch_positions(spacer: str, candidate: str) -> list[int] | None:
    """1-based positions where candidate differs from spacer, or None on N."""
    positions = []
    for index, (expected, observed) in enumerate(zip(spacer, candidate), start=1):
        if observed == "N":
            return None
        if expected != observed:
            positions.append(index)
    return positions


def _scan_strand(
    spacer: str,
    chromosome: str,
    sequence: str,
    chrom_length: int,
    is_reverse: bool,
    seed_length: int,
    max_mismatches: int,
) -> list[OffTarget]:
    """Scan one strand of one chromosome for near-matches to the spacer."""
    hits: list[OffTarget] = []
    seed = spacer[-seed_length:]
    spacer_length = len(spacer)
    offset = spacer_length - seed_length

    search_from = 0
    while True:
        found = sequence.find(seed, search_from)
        if found == -1:
            break
        search_from = found + 1

        start = found - offset
        pam_start = found + seed_length
        if start < 0 or pam_start + 3 > len(sequence):
            continue

        candidate = sequence[start:pam_start]
        pam = sequence[pam_start : pam_start + 3]
        if pam[1:] not in ("GG", "AG"):
            continue

        positions = _mismatch_positions(spacer, candidate)
        if positions is None or len(positions) > max_mismatches:
            continue

        if is_reverse:
            # Translate to plus-strand, 1-based coordinates.
            plus_start = chrom_length - (start + spacer_length) + 1
            strand = "-"
        else:
            plus_start = start + 1
            strand = "+"

        hits.append(
            OffTarget(
                chromosome=chromosome,
                position=plus_start,
                strand=strand,
                sequence=candidate,
                pam=pam,
                mismatches=len(positions),
            )
        )
    return hits


def scan_offtargets(
    spacers: list[str],
    genome_fasta: str,
    seed_length: int = DEFAULT_SEED,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    max_hits_per_guide: int = 500,
) -> dict[str, dict]:
    """Scan a genome FASTA for off-targets of each spacer.

    Returns a dict keyed by spacer, each value holding the hit list, the
    mismatch histogram and the aggregate specificity score.
    """
    if seed_length > len(spacers[0] if spacers else ""):
        raise ValueError("seed_length cannot exceed the spacer length")

    results: dict[str, dict] = {
        spacer.upper(): {"hits": [], "truncated": False} for spacer in spacers
    }

    for chromosome, sequence in iter_fasta(genome_fasta):
        revcomp = reverse_complement(sequence)
        chrom_length = len(sequence)
        for spacer in results:
            if results[spacer]["truncated"]:
                continue
            found = _scan_strand(
                spacer, chromosome, sequence, chrom_length,
                False, seed_length, max_mismatches,
            ) + _scan_strand(
                spacer, chromosome, revcomp, chrom_length,
                True, seed_length, max_mismatches,
            )
            results[spacer]["hits"].extend(found)
            if len(results[spacer]["hits"]) > max_hits_per_guide:
                results[spacer]["truncated"] = True

    summaries: dict[str, dict] = {}
    for spacer, payload in results.items():
        hits: list[OffTarget] = payload["hits"]
        histogram = {f"mm{n}": 0 for n in range(max_mismatches + 1)}
        off_scores: list[float] = []
        for hit in hits:
            histogram[f"mm{hit.mismatches}"] += 1
            if hit.mismatches == 0:
                continue  # the on-target site itself
            positions = _mismatch_positions(spacer, hit.sequence) or []
            off_scores.append(hsu_score(positions))

        summaries[spacer] = {
            **histogram,
            "hits": hits,
            "specificity_score": round(aggregate_specificity(off_scores), 1),
            "truncated": payload["truncated"],
        }
    return summaries
