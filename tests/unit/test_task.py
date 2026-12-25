import shlex
import unittest

from gwflow_hmftools_pave import PaveReference, pave

REF = PaveReference("genome", "index", "dict", "genes", "transcripts")


def build(**changes):
    args = dict(sample="Tumor", mode="somatic", calls={"vcf": "variants.gz", "tbi": "idx"},
                reference=REF, resources=dict(cores=2, memory="4g", walltime="00:20:00"), image="/pave.sif")
    return pave(**(args | changes))


class PaveTests(unittest.TestCase):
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
