from dataclasses import dataclass, fields
from pathlib import Path


@dataclass(frozen=True)
class PaveReference:
    """Indexed GRCh38 FASTA, dictionary, and HMF Ensembl cache."""

    fasta: str | Path
    fai: str | Path
    sequence_dict: str | Path
    gene_data: str | Path
    trans_exon_data: str | Path

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{field.name} requires a file path")


@dataclass(frozen=True)
class PaveAnnotations:
    """Build-matched GRCh38 annotation files."""

    clinvar: str | Path
    mappability: str | Path
    gnomad: str | Path | tuple[str | Path, ...]
    blocklist_regions: str | Path
    blocklist_sites: str | Path

    def __post_init__(self):
        for name, value in vars(self).items():
            if name == "gnomad" and isinstance(value, tuple):
                if len(value) != 24 or any(not isinstance(p, (str, Path)) or not Path(p).name for p in value):
                    raise ValueError("gnomad needs 24 chromosome CSVs in GRCh38 order")
                continue
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{name} requires a file path")
