import json
import re
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import PaveAnnotations, PaveReference
from .resources import job_budget


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


@task_template
def pave(*, sample: str, mode: str, calls: Mapping, reference: PaveReference,
         resources: Mapping, pon: str | Path | None = None, annotations: PaveAnnotations | None = None,
         image: str | Path | None = None) -> Task:
    """Annotate one indexed SAGE call set, applying panel-of-normals filters in somatic mode."""
    if not isinstance(sample, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", sample):
        raise ValueError("Invalid sample name")
    if mode not in ("somatic", "germline"):
        raise ValueError("mode must be somatic or germline")
    if not isinstance(reference, PaveReference):
        raise TypeError("reference must be a PaveReference")
    if not isinstance(calls, Mapping) or any(calls.get(k) is None for k in ("vcf", "tbi")):
        raise ValueError("calls requires both vcf and tbi")
    options, heap = job_budget(resources)
    staged = {
        "calls.vcf.gz": calls["vcf"], "calls.vcf.gz.tbi": calls["tbi"],
        "reference.fa": reference.fasta, "reference.fa.fai": reference.fai,
        "reference.dict": reference.sequence_dict,
        "ensembl/ensembl_gene_data.csv": reference.gene_data,
        "ensembl/ensembl_trans_exon_data.csv": reference.trans_exon_data,
    }
    if mode == "somatic":
        if not isinstance(pon, (str, Path)) or not Path(pon).name:
            raise ValueError("Somatic annotation requires a pon file")
        path = "pon.tsv.gz" if str(pon).endswith(".gz") else "pon.tsv"
        staged[path] = pon
        filtering = ["-pon_file", path]
    else:
        if pon is not None:
            raise ValueError("pon is only used for somatic annotation")
        filtering = ["-gnomad_no_filter"]
    vcf = f"{sample}.pave.{mode}.vcf.gz"
    if len(vcf + ".tbi") > 255:
        raise ValueError("PAVE filename exceeds 255 bytes")
    outputs = {"vcf": vcf, "tbi": vcf + ".tbi"}
    extra = []
    if annotations is not None:
        if not isinstance(annotations, PaveAnnotations):
            raise TypeError("annotations must be PaveAnnotations")
        files_to_stage = [
            ("-clinvar_vcf", "clinvar.vcf", annotations.clinvar),
            ("-mappability_bed", "mappability.bed", annotations.mappability),
        ]
        if mode == "germline":
            files_to_stage.extend([
                ("-blacklist_bed", "blocklist.bed", annotations.blocklist_regions),
                ("-blacklist_vcf", "blocklist.vcf", annotations.blocklist_sites),
            ])
        elif isinstance(annotations.gnomad, tuple):
            for chrom, path in zip((*range(1, 23), "X", "Y"), annotations.gnomad, strict=True):
                suffix = ".gz" if str(path).endswith(".gz") else ""
                staged[f"gnomad/gnomad_variants_chr{chrom}_v38.csv{suffix}"] = path
            extra.extend(["-gnomad_freq_dir", "gnomad/"])
        else:
            files_to_stage.append(("-gnomad_freq_file", "gnomad.csv", annotations.gnomad))
        for option, name, path in files_to_stage:
            if str(path).endswith(".gz"):
                name += ".gz"
            staged[name] = path
            extra.extend([option, name])
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << shlex.join([
        "micromamba", "run", "-p", "/opt/conda/envs/runtime", "pave", f"-Xmx{heap}m",
        "-sample", sample, "-input_vcf", "calls.vcf.gz", "-ref_genome", "reference.fa",
        "-ref_genome_version", "38", "-ensembl_data_dir", "ensembl", "-sequencing_type", "ILLUMINA",
        "-process_non_pass", *filtering, *extra, "-threads", str(options["cores"]), "-output_vcf", "./" + vcf,
    ])
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
