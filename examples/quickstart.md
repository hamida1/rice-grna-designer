# Worked examples

## 1. Knock out a gene

`Os03g0719800` is on chromosome 3. Fetch its coding sequence and ask for
guides in the 5' half, with no Pol III terminator and a sensible GC window:

```bash
ricegrna design --gene Os03g0719800 \
    --min-score 85 --exclude-tttt --min-gc 40 --max-gc 65 \
    --top 10 --out os03g0719800_guides.csv
```

Read the `warnings` column before you pick. A guide at score 100 with no
warnings and a `recommended_promoter` of OsU6 is the easiest to clone.

## 2. Edit a promoter

Promoter editing needs genomic sequence, including the region upstream of the
transcription start site:

```bash
ricegrna design --gene Os08g0535200 --seq-type genomic --flank 2500 \
    --out os08g0535200_locus_guides.csv
```

With `--seq-type genomic` the position penalties are switched off, because
"the 3' third of the CDS" means nothing for a promoter. Pick guides by where
they fall relative to the motif you intend to disrupt: compare
`cut_site_1based` against the locus coordinates printed at the top of the run.

## 3. Check off-targets before ordering oligos

```bash
ricegrna design --gene Os03g0719800 --top 8 \
    --genome Oryza_sativa.IRGSP-1.0.dna.toplevel.fa \
    --offtarget-top 4
```

Expect `mm0=1`, which is the target itself. A second zero-mismatch hit means
the guide matches a paralogue — useful for a family knockout, a problem
otherwise. A `specificity_score` near 100 is clean; below about 70, look at
the hit list with the `offtarget` subcommand and decide whether the mismatched
sites are in genes you care about.

## 4. A locus that is not in the reference

Put your own sequence in a FASTA file. This is also the route for an indica
or local cultivar allele you have sequenced yourself:

```bash
ricegrna design --fasta examples/synthetic_target.fa --coding --show 20
```

`examples/synthetic_target.fa` is a random sequence used for testing the
pipeline. It is not a rice gene, so do not read anything biological into its
output.

## 5. Build an oligo order from the CSV

```python
import csv

with open("os03g0719800_guides.csv") as handle:
    guides = list(csv.DictReader(handle))

# Example overhangs; substitute the ones your vector actually needs.
FORWARD_OVERHANG = "GGCA"
REVERSE_OVERHANG = "AAAC"

for guide in guides[:3]:
    spacer = guide["spacer"]
    revcomp = spacer[::-1].translate(str.maketrans("ACGT", "TGCA"))
    print(f"{guide['rank']}_F\t{FORWARD_OVERHANG}{spacer}")
    print(f"{guide['rank']}_R\t{REVERSE_OVERHANG}{revcomp}")
```

Check the overhangs against your construct's cloning scheme, and screen the
spacer for the restriction sites used in the assembly.
