"""The SV genotyper and RUFUS must agree about archived and replaced alignments."""
import os
from pathlib import Path
import tempfile
import unittest

from test_rufus import rufus
from alignment_indexes import current_index


class AlignmentIndexTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def file(self, name, timestamp):
        path = self.root / name
        path.write_bytes(b"fixture")
        os.utime(path, (timestamp, timestamp))
        return path

    def test_repointed_link_uses_target_index_and_rejects_declared_old_alias(self):
        for ext, suffix in ((".bam", ".bai"), (".cram", ".crai")):
            with self.subTest(ext=ext):
                target = self.file("archive" + ext, 100)
                good = self.file(target.name + suffix, 110)
                alias = self.root / ("kid" + ext)
                old = self.file(alias.name + suffix, 125)
                alias.symlink_to(target)
                self.assertEqual(current_index(alias), str(good))
                self.assertEqual(current_index(alias, good), str(good))
                self.assertIsNone(current_index(alias, old))
                if hasattr(rufus, "find_alignment_index"):
                    self.assertEqual(rufus.find_alignment_index(alias), good)
                elif ext == ".bam":
                    self.assertEqual(rufus.find_bam_index(alias), good)
                linked_index = self.root / ("explicit" + suffix)
                linked_index.symlink_to(good)
                self.assertEqual(current_index(alias, linked_index), str(linked_index))
                good.unlink()
                self.assertIsNone(current_index(alias))
                old.touch()
                self.assertEqual(current_index(alias), str(old))

    def test_rufus_ignores_stale_and_empty_indexes_before_picard_index(self):
        bam = self.file("kid.bam", 100)
        self.file("kid.bam.bai", 90)
        good = self.file("kid.bai", 110)
        (self.root / "kid.bam.csi").touch()
        lookup = getattr(rufus, "find_alignment_index", None) or rufus.find_bam_index
        self.assertEqual(lookup(bam), good)
        good.unlink()
        with self.assertRaisesRegex(ValueError, "stale"):
            lookup(bam)
