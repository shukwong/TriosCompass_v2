"""Regressions for FASTQ sampling, marker support, and preset installation."""
import csv
import gzip
import hashlib
import io
import json
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import onyx_fastq as qc


def fastq(name, mate):
    return f"@{name}/{mate}\nACGT\n+\nIIII\n".encode()


def preset_files():
    meta = {"hom_name": "chrX", "het_name": "chrY", "k_values": [33],
            "kmer_metadata": {"33": {"hom_db": qc.X_DB, "het_db": qc.Y_DB,
                                     "hom_total_kmers": 49992831, "het_total_kmers": 4164507,
                                     "threshold": 0.26}}}
    return {name: json.dumps(meta).encode() if name == "build_info.json" else b"fixture"
            for name in qc.DB_FILES}


class OnyxFastqTest(unittest.TestCase):
    def test_paired_sampling_balances_lanes_with_a_global_bound(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            a, b, c, d = [root / name for name in ("a", "b", "c", "d")]
            a.write_bytes(fastq("one", 1))
            b.write_bytes(fastq("one", 2))
            for mate, path in ((1, c), (2, d)):
                with gzip.open(path, "wb") as handle:
                    for i in range(5):
                        handle.write(fastq(str(i), mate))
            out = root / "sample.fq"
            self.assertEqual(qc.sample_fastqs([a, c], [b, d], 4, out), (4, 2))
            self.assertEqual(out.read_bytes().splitlines()[::4],
                             [b"@one/1", b"@one/2", b"@0/1", b"@0/2",
                              b"@1/1", b"@1/2", b"@2/1", b"@2/2"])

    def test_short_final_lane_backfills_from_an_earlier_gzip_lane(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            a, b, c, d = [root / name for name in ("a", "b", "c", "d")]
            for mate, path in ((1, a), (2, b)):
                with gzip.open(path, "wb") as handle:
                    for i in range(1500):
                        handle.write(fastq(str(i), mate))
            c.touch()
            d.touch()
            out = root / "sample.fq"
            self.assertEqual(qc.sample_fastqs([a, c], [b, d], 1000, out), (1000, 1))
            names = out.read_bytes().splitlines()[::8]
            self.assertEqual(names, [f"@{i}/1".encode() for i in range(1000)])

    def test_mismatched_mates_and_truncation_are_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            a, b, out = (Path(temp) / name for name in ("a", "b", "out"))
            a.write_bytes(fastq("one", 1))
            for record in (b"", fastq("other", 2), fastq("one", 1), b"@one/2\nACGT\n+\n"):
                with self.subTest(record=record):
                    b.write_bytes(record)
                    with self.assertRaises(ValueError):
                        qc.sample_fastqs([a], [b], 2, out)
            with self.assertRaises(ValueError):
                qc.sample_fastqs([a], [a], 2, out)

    def test_zero_or_scant_marker_support_cannot_pass_as_xx(self):
        with tempfile.TemporaryDirectory() as temp:
            d = Path(temp)
            a, b, out = (d / name for name in ("r1", "r2", "result.tsv"))
            args = SimpleNamespace(r1=[a], r2=[b], pairs=50000, sample="mother", threads=1,
                                   memory_gb=2, output=out, database=d)
            # The native ONYX tool reports XX for (0,0) or (tiny,0) intersections.
            api = Mock()
            api.norm_ratios.return_value = (1.0, 0.0)
            api.classify_sex.return_value = "HOM"
            api.format_sex.return_value = "XX"
            for pairs, x_count, expected in [(1000, "NA", "INDETERMINATE"),
                                              (1000, 0, "INDETERMINATE"),
                                              (1000, 20, "INDETERMINATE"),
                                              (3, 1500, "INDETERMINATE"),
                                              (1000, 1500, "XX-like")]:
                with self.subTest(pairs=pairs, x=x_count):
                    api.get_total_kmers.side_effect = (4,) if x_count == "NA" else (10000, x_count, 0)
                    meta = {"hom_total_kmers": 49992831, "het_total_kmers": 4164507, "threshold": 0.26}
                    with patch.dict(sys.modules, onyx=api), patch.object(qc, "check_database", return_value=meta), \
                         patch.object(qc, "sample_fastqs", return_value=(pairs, 1)), patch.object(qc.subprocess, "run"):
                        qc.classify(args)
                    with out.open() as handle:
                        row, = list(csv.DictReader(handle, delimiter="\t"))
                    self.assertEqual((row["inferred_pattern"], row["x_markers_hit"]), (expected, str(x_count)))

    def test_preset_download_is_verified_and_reusable(self):
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w:gz") as archive:
            for name, data in preset_files().items():
                member = tarfile.TarInfo(f"{qc.PRESET}/{name}")
                member.size = len(data)
                archive.addfile(member, io.BytesIO(data))
        contents = raw.getvalue()
        with tempfile.TemporaryDirectory() as temp:
            dest = Path(temp) / "preset"
            with patch.object(qc.urllib.request, "urlopen", return_value=io.BytesIO(contents)):
                with self.assertRaisesRegex(ValueError, "SHA-256"):
                    qc.prepare_database(dest)
            self.assertFalse(dest.exists())
            with patch.object(qc.urllib.request, "urlopen", return_value=io.BytesIO(contents)) as download, \
                 patch.object(qc, "ARCHIVE_SHA256", hashlib.sha256(contents).hexdigest()):
                qc.prepare_database(dest)
                qc.prepare_database(dest)
                download.assert_called_once()
            self.assertEqual(qc.check_database(dest)["threshold"], 0.26)


if __name__ == "__main__":
    unittest.main()
