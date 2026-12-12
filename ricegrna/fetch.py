"""Retrieve rice (japonica) sequences from Ensembl Plants, or from local FASTA.

Ensembl Plants serves Oryza sativa Japonica Group on the IRGSP-1.0 assembly
with RAP-DB gene identifiers (e.g. Os01g0100100, Os03g0719800).

MSU/RGAP identifiers (LOC_Os03g50885) are not Ensembl lookup keys. Convert
them at RAP-DB (https://rapdb.dna.affrc.go.jp/tools/converter) first, or
supply the sequence from a local FASTA file instead.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field

# Ensembl unified REST serves the plant division; the legacy Ensembl Genomes
# endpoint is kept as a fallback for older deployments.
REST_BASES = (
    "https://rest.ensembl.org",
    "https://rest.ensemblgenomes.org",
)

SPECIES = "oryza_sativa"  # Oryza sativa Japonica Group, IRGSP-1.0


@dataclass
class GeneRecord:
    """A gene's sequence plus the coordinates needed to place a cut site."""

    gene_id: str
    sequence: str
    seq_type: str  # "cds", "genomic" or "local"
    assembly: str = "IRGSP-1.0"
    chromosome: str | None = None
    start: int | None = None
    end: int | None = None
    strand: int | None = None
    description: str | None = None
    transcript_id: str | None = None
    notes: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.sequence)


def _get(path: str, timeout: float = 30.0, retries: int = 3) -> dict | list:
    """GET a JSON document from Ensembl, trying each REST base in turn."""
    last_error: Exception | None = None
    for base in REST_BASES:
        url = f"{base}{path}"
        for attempt in range(retries):
            request = urllib.request.Request(
                url,
                headers={
                    "Content-Type": "application/json",
                    "User-Agent": "ricegrna/0.1 (https://github.com/)",
                },
            )
            try:
                with urllib.request.urlopen(request, timeout=timeout) as response:
                    return json.loads(response.read().decode("utf-8"))
            except urllib.error.HTTPError as error:
                # 429 means we are being rate limited; back off and retry.
                if error.code == 429 and attempt < retries - 1:
                    time.sleep(float(error.headers.get("Retry-After", 2)))
                    continue
                last_error = error
                break
            except (urllib.error.URLError, TimeoutError) as error:
                last_error = error
                time.sleep(1 + attempt)
    raise RuntimeError(f"Ensembl request failed for {path}: {last_error}")


def fetch_gene_sequence(
    gene_id: str,
    seq_type: str = "cds",
    flank: int = 0,
) -> GeneRecord:
    """Fetch a japonica gene sequence by RAP-DB gene ID.

    Parameters
    ----------
    gene_id
        RAP-DB locus, e.g. "Os03g0719800". Transcript IDs also work.
    seq_type
        "cds" for the coding sequence of the canonical transcript (the usual
        choice for a knockout), or "genomic" for the full locus, which lets you
        target promoters, introns and UTRs.
    flank
        Extra bases of genomic context on each side. Only used with "genomic".
    """
    seq_type = seq_type.lower()
    if seq_type not in {"cds", "genomic"}:
        raise ValueError("seq_type must be 'cds' or 'genomic'")

    lookup = _get(f"/lookup/id/{gene_id}?species={SPECIES};expand=1")
    if not isinstance(lookup, dict) or "seq_region_name" not in lookup:
        raise ValueError(
            f"{gene_id} was not found in Ensembl Plants for {SPECIES}. "
            "RAP-DB style IDs (Os01g0100100) are expected; convert MSU "
            "LOC_Os IDs at RAP-DB first."
        )

    notes: list[str] = []
    transcript_id = None

    if seq_type == "cds":
        transcripts = lookup.get("Transcript", []) or []
        if not transcripts:
            raise ValueError(f"{gene_id} has no annotated transcript; use seq_type='genomic'.")
        canonical = next(
            (t for t in transcripts if t.get("is_canonical")),
            max(transcripts, key=lambda t: t.get("end", 0) - t.get("start", 0)),
        )
        transcript_id = canonical["id"]
        if len(transcripts) > 1:
            notes.append(
                f"{len(transcripts)} transcripts annotated; CDS taken from {transcript_id}. "
                "Check that your guide also falls in the other isoforms."
            )
        payload = _get(f"/sequence/id/{transcript_id}?species={SPECIES};type=cds")
        sequence = payload["seq"]
        if len(sequence) % 3:
            notes.append("CDS length is not a multiple of three; annotation may be partial.")
    else:
        query = f"/sequence/id/{gene_id}?species={SPECIES};type=genomic"
        if flank:
            query += f";expand_5prime={flank};expand_3prime={flank}"
        payload = _get(query)
        sequence = payload["seq"]
        if flank:
            notes.append(f"Includes {flank} bp of flanking sequence on each side.")

    return GeneRecord(
        gene_id=lookup.get("id", gene_id),
        sequence=sequence.upper(),
        seq_type=seq_type,
        chromosome=lookup.get("seq_region_name"),
        start=lookup.get("start"),
        end=lookup.get("end"),
        strand=lookup.get("strand"),
        description=lookup.get("description"),
        transcript_id=transcript_id,
        notes=notes,
    )


def read_fasta(path: str) -> list[GeneRecord]:
    """Read sequences from a FASTA file, for offline or unpublished loci."""
    records: list[GeneRecord] = []
    name: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if name is not None:
            records.append(
                GeneRecord(
                    gene_id=name.split()[0],
                    sequence="".join(chunks).upper().replace(" ", ""),
                    seq_type="local",
                    description=name,
                )
            )

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    flush()

    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records
