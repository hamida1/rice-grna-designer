"""ricegrna - CRISPR/Cas9 sgRNA design for rice (Oryza sativa ssp. japonica).

Targets the IRGSP-1.0 reference assembly with RAP-DB gene annotation,
as served by Ensembl Plants.
"""

__version__ = "0.1.0"

from .design import GuideRNA, design_guides, find_pam_sites
from .fetch import fetch_gene_sequence, read_fasta
from .offtarget import scan_offtargets

__all__ = [
    "GuideRNA",
    "design_guides",
    "find_pam_sites",
    "fetch_gene_sequence",
    "read_fasta",
    "scan_offtargets",
]
