import shlex
import unittest

from gwflow_hmftools_pave import PaveReference, pave

REF = PaveReference("genome", "index", "dict", "genes", "transcripts")


def build(**changes):
    args = dict(sample="Tumor", mode="somatic", calls={"vcf": "variants.gz", "tbi": "idx"},
                reference=REF, resources=dict(cores=2, memory="4g", walltime="00:20:00"), image="/pave.sif")
    return pave(**(args | changes))


class PaveTests(unittest.TestCase):
    def test_annotations_for_each_mode(self):
        from gwflow_hmftools_pave import PaveAnnotations
        paths = tuple(f"chr{i}.csv.gz" for i in (*range(1, 23), "X", "Y"))
        refs = PaveAnnotations("clin.vcf.gz", "map.bed", paths, "regions.bed", "sites.vcf")
        tumor = build(pon="pon", annotations=refs).targets["process"]
        self.assertIn("-gnomad_freq_dir", tumor.spec)
        self.assertEqual(tumor.stage_as["gnomad/gnomad_variants_chrX_v38.csv.gz"], "chrX.csv.gz")
        self.assertNotIn("regions.bed", tumor.inputs)
        normal = build(mode="germline", annotations=refs).targets["process"]
        self.assertIn("regions.bed", normal.inputs)
        self.assertNotIn("chrX.csv.gz", normal.inputs)
        with self.assertRaisesRegex(ValueError, "24"):
            PaveAnnotations("c", "m", paths[:2], "r", "s")

    def test_annotate_both_modes(self):
        for mode in ("somatic", "germline"):
            task = build(mode=mode, pon="panel.tsv" if mode == "somatic" else None)
            target = task.targets["process"]
            self.assertCountEqual(target.inputs, ["variants.gz", "idx", "genome", "index", "dict",
                                                   "genes", "transcripts"] + (["panel.tsv"] if mode == "somatic" else []))
            cmd = shlex.split(target.spec)
            self.assertEqual("-gnomad_no_filter" in cmd, mode == "germline")
            self.assertEqual(cmd[cmd.index("-input_vcf")+1], "calls.vcf.gz")
            self.assertEqual(set(task.retained), {"vcf", "tbi"})
            self.assertCountEqual(target.outputs, [f"Tumor.pave.{mode}.vcf.gz{s}" for s in ("", ".tbi")])

    def test_invalid_input(self):
        for args in (dict(mode="other"), dict(pon=None), dict(mode="germline", pon="bad"), dict(calls={"vcf": "calls"}), dict(sample="../bad"),
                     dict(image="relative"), dict(reference=None), dict(resources={})):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                build(**args)
