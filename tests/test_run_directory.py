"""Provenance checks for automatically discovered comparison inputs."""
import json
import os
from pathlib import Path
import tempfile
import unittest

from kolach.analysis.compare import resolve_compare_inputs
from kolach.run.directory import SPECIALISATION_METADATA
from kolach.run.layout import ANNOTATIONS, output_path
from kolach.run.manifest import RUN_MANIFEST, sha256


class TestRunDirectory(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.annotations = output_path(self.root, ANNOTATIONS)
        self.annotations.parent.mkdir()
        self.annotations.write_text("gene_id\tgenome\ng1\tA\n")
        self.modules = output_path(self.root, "kolach_kegg_modules.tsv")
        self.modules.parent.mkdir()
        self.modules.write_text("old calls")
        self.manifest = self.root / RUN_MANIFEST
        self.metadata = output_path(self.root, SPECIALISATION_METADATA)

    def resolve(self, **kwargs):
        return resolve_compare_inputs(annotation_dir=self.root, features=["module"], **kwargs)[2]

    def test_disabled_specialisation_and_explicit_override(self):
        self.manifest.write_text(json.dumps({"settings": {"add_specialisations": False}}))
        for feature, name in [("module", "kolach_kegg_modules.tsv"),
                              ("specialisation", "kolach_metabolic_pathways.tsv"),
                              ("cazy-substrate", "kolach_cazy_substrates.tsv")]:
            output_path(self.root, name).touch()
            with self.subTest(feature=feature), self.assertRaisesRegex(ValueError, "current annotation"):
                resolve_compare_inputs(annotation_dir=self.root, features=[feature])
        self.assertEqual(self.resolve(modules_table=self.modules), self.modules)

    def test_fresh_standalone_requires_matching_annotations_and_fresh_table(self):
        self.manifest.write_text(json.dumps({"settings": {"add_specialisations": False}}))
        os.utime(self.modules, (1, 1))
        os.utime(self.manifest, (2, 2))
        self.metadata.write_text(json.dumps({"inputs": {"annotations": {"sha256": sha256(self.annotations)}}}))
        with self.assertRaisesRegex(ValueError, "predates"):
            self.resolve()
        self.modules.write_text("new calls")
        self.metadata.touch()
        self.assertEqual(self.resolve(), self.modules)
        self.annotations.write_text("gene_id\tgenome\ng2\tA\n")
        with self.assertRaisesRegex(ValueError, "current annotation"):
            self.resolve()

    def test_verify_recorded_hashes_and_explicit_annotation(self):
        outputs = {str(path.relative_to(self.root)): {"sha256": sha256(path)}
                   for path in (self.annotations, self.modules)}
        self.manifest.write_text(json.dumps({"settings": {"add_specialisations": True}, "outputs": outputs}))
        self.assertEqual(self.resolve(), self.modules)
        alternate = self.root / "other.tsv"
        alternate.write_text("other genes")
        with self.assertRaisesRegex(ValueError, "selected annotation"):
            self.resolve(annotation_table=alternate)
        # An explicit copy is sufficient if the original was moved.
        self.annotations.rename(alternate)
        self.assertEqual(self.resolve(annotation_table=alternate), self.modules)
        alternate.rename(self.annotations)
        # Copying in manifest, table, metadata order must not bypass the digest.
        self.modules.write_text("modified")
        self.metadata.write_text(json.dumps({"inputs": {"annotations": {"sha256": sha256(self.annotations)}}}))
        os.utime(self.manifest, (1, 1))
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            self.resolve()
        self.annotations.write_text("changed")
        with self.assertRaisesRegex(ValueError, "current annotation"):
            self.resolve()

    def test_legacy_run_and_no_mixing_layouts(self):
        flat = self.root / self.modules.name
        self.modules.rename(flat)
        self.assertIsNone(self.resolve())
        self.annotations.rename(self.root / ANNOTATIONS)
        self.assertEqual(self.resolve(), flat)
