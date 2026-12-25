# gwflow-hmftools-pave

Annotate paired GRCh38 SAGE calls with PAVE 1.9.1. Supply the tumor sample
identifier in both modes, the indexed reference, dictionary, and two HMF
Ensembl cache files. Pass the corresponding SAGE task outputs as `calls`.
Somatic mode requires a build-matched HMF panel of normals as `pon`
(TSV or gzipped TSV). Omit it for germline. See [both calls](example/workflow.py).

Each task retains `vcf` and `tbi`. Inspect FILTER before using a variant.
The task annotates nonpassing records and preserves them. This initial
version omits gnomAD, ClinVar, mappability, and blocklist annotations.
Scientific agreement with the upstream pipeline has not been evaluated.

## Install for a workflow

Use the release Conda command on Linux x86-64 with Apptainer. Configure
`GWFLOW_IMAGE_CACHE` to point to a shared writable directory if needed.
Development builds require an absolute `image` path to the SIF. Set
cores, memory, and walltime in resources.

## Validate

Run `python -m unittest discover -s tests/unit` with the package installed.
From example with Samtools and HTSlib 1.25, run `python prepare.py`.
Start `gwflow -b local workers -n 2 --max-memory 4g` in another terminal
there. Run `gwflow -b local run` and `gwflow -b local wait`. The invented
gene TEST21 overlaps both variants. The panel flags the somatic call.
See [release instructions](docs/releasing.md) for native validation.
