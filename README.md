# rice-grna-designer

CRISPR/Cas9 sgRNA design for rice (*Oryza sativa* ssp. *japonica*).

Give it a RAP-DB gene identifier and it returns ranked 20 nt spacers with
NGG PAMs, cut-site coordinates, GC content, design warnings, and an optional
off-target scan against the IRGSP-1.0 genome.

- **Assembly:** IRGSP-1.0 (Os-Nipponbare-Reference-IRGSP-1.0)
- **Annotation:** RAP-DB, via Ensembl Plants
- **Nuclease:** SpCas9, 5'-NGG-3' PAM, 20 nt spacer, blunt cut 3 bp 5' of the PAM

## Installation

```bash
git clone https://github.com/<your-username>/rice-grna-designer.git
cd rice-grna-designer
python -m pip install -e .
```

Python 3.10 or newer. The core design code uses the standard library only;
`pandas` is optional and only needed for the notebook examples.

## Usage

Design against a gene's coding sequence, which is what you want for a
knockout:

```bash
ricegrna design --gene Os03g0719800 --min-score 80 --exclude-tttt --out guides.csv
```

Target a promoter, an intron or a splice junction by taking the whole locus
plus flanking sequence:

```bash
ricegrna design --gene Os01g0100100 --seq-type genomic --flank 2000 --out promoter_guides.csv
```

Work offline, or from an unpublished allele, with a FASTA file:

```bash
ricegrna design --fasta my_locus.fa --coding --show 20
```

Add an off-target scan once you have a shortlist:

```bash
ricegrna design --gene Os03g0719800 --top 10 \
    --genome IRGSP-1.0_genome.fasta --offtarget-top 5
```

Or scan spacers you already have:

```bash
ricegrna offtarget --spacer GGCCCAGTGTGAATCGCTTA \
                   --spacer ACTTGCTGTGTCCACCCCAT \
                   --genome IRGSP-1.0_genome.fasta
```

From Python:

```python
from ricegrna import fetch_gene_sequence, design_guides

record = fetch_gene_sequence("Os03g0719800", seq_type="cds")
guides = design_guides(record.sequence, min_score=80, exclude_tttt=True, top=5)

for guide in guides:
    print(guide.spacer, guide.pam, guide.strand, guide.score, guide.recommended_promoter)
```

## Where the reference genome comes from

The off-target scan needs a local FASTA. Download the IRGSP-1.0 genome from
Ensembl Plants:

```bash
wget https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz
gunzip Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz
```

RAP-DB (https://rapdb.dna.affrc.go.jp) serves the same assembly.

## Gene identifiers

Ensembl Plants indexes rice by RAP-DB locus, for example `Os03g0719800`.
MSU/RGAP identifiers such as `LOC_Os03g50885` are not lookup keys: convert
them with the RAP-DB ID converter
(https://rapdb.dna.affrc.go.jp/tools/converter) first, or pass the sequence
in with `--fasta`.

## How guides are scored

The score starts at 100 and deducts for features associated with poor
editing in monocots. Every deduction is reported in the `warnings` column,
so you can see exactly why a guide was marked down.

| Feature | Penalty | Reason |
|---|---|---|
| GC outside 40–65% | up to 25 | efficiency falls off at both extremes |
| GC below 30% or above 75% | further 15 | compounding penalty for extremes |
| `TTTT` in the spacer | 30 | terminates Pol III transcription from U6/U3 promoters |
| Any base repeated ≥ 5× | 10 | synthesis and cloning problems, possible slippage |
| Self-complementary 5-mers | up to 12 | guide may form a hairpin instead of loading into Cas9 |
| Spacer ends in `TT` | 5 | 3'-proximal purines cleave better |
| Cut in the 3' third of the CDS | 15 | a truncated protein is often still functional |
| Cut in the first 5% of the CDS | 10 | a downstream ATG can re-initiate translation |

The first base of the spacer is also reported as a promoter suggestion,
because OsU6 initiates transcription on G and OsU3 on A. If your shortlisted
guide starts with neither, either add the matching base at the 5' end or pick
the other promoter.

**This is a transparent rule-based filter, not a trained activity
predictor.** It is good at throwing out guides that will fail for a known
mechanical reason, and it does not attempt to rank two clean guides by
expected cutting efficiency. Before ordering oligos, check a final shortlist
against a machine-learned scorer — CRISPOR (http://crispor.gi.ucsc.edu) and
CHOPCHOP (https://chopchop.cbu.uib.no) both carry the rice genome and both
report Doench/Fusi Rule Set 2 and CFD off-target scores.

## How off-targets are found

For each spacer, the PAM-proximal seed (11 nt by default) is located
genome-wide with a substring search, then the full 20 nt protospacer is
aligned at every seed hit and mismatches are counted. Sites are kept when
they carry an NGG or NAG PAM, NAG being the main alternative PAM used by
SpCas9. Specificity is reported with the position-weighted aggregate score
of Hsu et al. 2013, the formula the MIT design site used, where mismatches
close to the PAM count for much more than distal ones.

Because the seed must match exactly, a site whose mismatches all fall inside
the seed will be missed. For publication-grade off-target analysis, use a
proper aligner (`bowtie`, or Cas-OFFinder) or CRISPOR, which also annotates
whether a hit lands in an exon.

## Output columns

`spacer`, `pam`, `strand`, `start_1based`, `end_1based`, `cut_site_1based`,
`gc_percent`, `score`, `relative_position`, `recommended_promoter`,
`warnings`, and when a genome is supplied, `offtarget_mm0`–`mm3` and
`specificity_score`.

Coordinates are 1-based and relative to the sequence that was searched: the
CDS when `--seq-type cds`, or the genomic interval when `--seq-type genomic`.
`strand` is given relative to that same sequence. `offtarget_mm0` normally
counts 1, which is the on-target site itself.

## Practical notes for rice transformation

- Design two or three guides per target and test them, rather than betting on one.
- For a clean knockout, aim for the 5' half of the CDS but not the first few codons, and check that the guide is present in every annotated transcript. The tool warns you when a gene has more than one.
- Check your shortlisted spacers against your actual cultivar. These guides come from Nipponbare; an SNP under the seed or the PAM in an indica or a local variety will cost you the cut.
- Watch for the restriction sites used by your vector when you add cloning overhangs to the spacer.
- Rice has recently duplicated gene families. A guide with zero mismatches at two loci may be what you want for a family knockout, or a confound — read the off-target table, don't just read the score.

## Testing

```bash
python tests/test_design.py
```

or, with pytest installed, `pytest`.

## Citing the resources this builds on

If guides from this tool end up in a paper, cite the underlying resources:
the IRGSP-1.0 assembly (Kawahara et al. 2013, *Rice* 6:4), RAP-DB
(Sakai et al. 2013, *Plant Cell Physiol* 54:e6), Ensembl Plants
(Yates et al. 2022, *Nucleic Acids Res* 50:D996), and Hsu et al. 2013
(*Nat Biotechnol* 31:827) for the off-target score.

## License

MIT. See `LICENSE`.
