"""Protect benchmark denominators, filter handling, and truth-only diagnostics."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1]/'workflow/scripts'
sys.path.insert(0,str(SCRIPTS))
import benchmark_mtdna as B

class BenchmarkTests(unittest.TestCase):
    def test_tp_fp_fn_and_empty_query_do_not_claim_perfect_precision(self):
        result=B.score({1,2,3},{2,3,4})
        self.assertEqual((result['tp'],result['fp'],result['fn']),(2,1,1))
        self.assertAlmostEqual(result['precision'],2/3)
        empty=B.score({1},set())
        self.assertEqual(empty['recall'],0)
        self.assertIsNone(empty['precision'])
        self.assertIsNone(empty['precision_binomial95'])
        self.assertEqual(B.score(set(),{1})['precision'],0)
        self.assertIsNone(B.score(set(),{1})['recall'])

    def test_truth_only_support_cannot_become_a_discovery_call(self):
        count=dict(depth=1000,alt_forward=200,alt_reverse=200)
        self.assertEqual(B.selected_tiers(None,'S',count),[])
        self.assertFalse(B.caller_pass({'sources':[]},'S'))

    def test_self_reference_failure_supersedes_first_pass(self):
        q={'sources':[dict(sample='S',stage='first',filters=['PASS']),
                      dict(sample='S',stage='self',filters=['strand_bias'])]}
        self.assertFalse(B.caller_pass(q,'S'))
        self.assertEqual(B.selected_tiers(q,'S',dict(depth=100,alt_forward=20,alt_reverse=20)),['discovered'])
        q['sources'][1]['filters']=['PASS']
        self.assertTrue(B.caller_pass(q,'S'))
        q['sources'][1]['filters']=[]
        self.assertFalse(B.caller_pass(q,'S'))

    def test_measured_vaf_tiers_require_depth_and_exact_threshold(self):
        q={'sources':[dict(sample='S',stage='first',filters=['PASS'])]}
        tiers=B.selected_tiers(q,'S',dict(depth=1000,alt_forward=2,alt_reverse=3))
        self.assertIn('pass_vaf_0.005',tiers)
        self.assertNotIn('pass_vaf_0.01',tiers)
        self.assertEqual(B.selected_tiers(q,'S',dict(depth=0,alt_forward=0,alt_reverse=0)),['discovered','caller_pass'])

    def test_float32_nominal_fractions_keep_the_intended_strata(self):
        import struct
        for value,expected in [(0.005,(.005,.01)),(.01,(.01,.03)),(.03,(.03,.05)),(.95,(.95,1.000001))]:
            parsed=struct.unpack('f',struct.pack('f',value))[0]
            self.assertEqual(B.nominal_hl_bin(parsed),expected)
        self.assertEqual(B.nominal_hl_bin(.0049),(0,.005))

    def test_truth_dot_filter_is_valid_and_absent_hl_is_not_zero(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'truth.vcf'
            header=('##fileformat=VCFv4.3\n##contig=<ID=chrM,length=16569>\n'
                    '##FORMAT=<ID=HL,Number=A,Type=Float,Description="Expected fraction">\n'
                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHapMap_Mixture\n')
            p.write_text(header+'chrM\t73\t.\tA\tG\t.\t.\t.\tHL\t0.005\n')
            truth,skipped=B.read_truth(p,'A'*16569,'HapMap_Mixture','HL')
            self.assertEqual(len(truth),1);self.assertEqual(skipped,[])
            p.write_text(header+'chrM\t73\t.\tA\tG\t.\t.\t.\tHL\t.\n')
            with self.assertRaisesRegex(ValueError,'heteroplasmy'):
                B.read_truth(p,'A'*16569,'HapMap_Mixture','HL')
            p.write_text(header+'chrM\t73\t.\tC\tG\t.\t.\t.\tHL\t0.1\n')
            with self.assertRaisesRegex(ValueError,'REF'):
                B.read_truth(p,'A'*16569,'HapMap_Mixture','HL')

if __name__=='__main__':
    unittest.main()
