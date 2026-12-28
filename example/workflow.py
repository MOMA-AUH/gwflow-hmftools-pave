import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_pave import PaveAnnotations, PaveReference, pave

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
for mode in ("somatic", "germline"):
    gwf.task(
        pave(
            sample="Case-T",
            mode=mode,
            calls={"vcf": f"data/{mode}.vcf.gz", "tbi": f"data/{mode}.vcf.gz.tbi"},
            reference=PaveReference("data/ref.fa", "data/ref.fa.fai", "data/ref.dict",
                                    "data/genes.csv", "data/exons.csv"),
            pon="data/pon.tsv" if mode == "somatic" else None,
            annotations=PaveAnnotations(
                "data/clinvar.vcf", "data/map.bed", "data/gnomad.csv",
                "data/block.bed", "data/block.vcf",
            ),
            resources=profile["resources"],
            image=os.environ.get("WORKFLOW_SIF"),
        ),
        key=mode,
        result_dir=mode,
    )
