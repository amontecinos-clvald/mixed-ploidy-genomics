import sys,tempfile,unittest,gzip,json,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; sys.path.insert(0,str(ROOT))
import mixed_ploidy as m
class UnitTests(unittest.TestCase):
    def test_haploid_ref(self): self.assertEqual(m.genotype('0',1),(0,))
    def test_haploid_alt(self): self.assertEqual(m.genotype('1',1),(1,))
    def test_diploid_heterozygote(self): self.assertEqual(m.genotype('1|0',2),(0,1))
    def test_haploid_missing(self): self.assertIsNone(m.genotype('.',1))
    def test_diploid_missing(self): self.assertIsNone(m.genotype('./.',2))
    def test_partial(self): self.assertIsNone(m.genotype('0/.',2))
    def test_haploid_mismatch(self):
        with self.assertRaises(m.Invalid): m.genotype('0/0',1)
    def test_diploid_mismatch(self):
        with self.assertRaises(m.Invalid): m.genotype('1',2)
    def test_bad_allele(self):
        with self.assertRaises(m.Invalid): m.genotype('2',1)
    def test_mixed_counts(self): self.assertEqual(m.stats([(1,),(0,1),(0,),(0,0)]),(2,6,4,1.0))
    def test_missing_counts(self): self.assertEqual(m.stats([None,(1,1),(0,),(0,1)]),(3,5,3,.75))
    def test_all_missing(self): self.assertEqual(m.stats([None,None]),(0,0,0,0))
    def test_depth(self): self.assertEqual(m.evaluate(['GT','DP'],'1:3',1,8,None),(None,'dp_low'))
    def test_missing_gq(self): self.assertEqual(m.evaluate(['GT'],'0/1',2,None,20),(None,'gq_missing_or_invalid'))
    def test_bad_dp(self): self.assertEqual(m.evaluate(['GT','DP'],'1:NaN',1,8,None),(None,'dp_missing_or_invalid'))
    def test_quality_disabled(self): self.assertEqual(m.evaluate(['GT'],'1',1,None,None),((1,),'called'))
class IntegrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup); self.d=Path(self.tmp.name)
        self.v=self.d/'in.vcf'; self.s=self.d/'samples.tsv'; shutil.copy(ROOT/'examples/demo/input.vcf',self.v); shutil.copy(ROOT/'examples/demo/samples.tsv',self.s)
    def args(self,*extra): return m.parser().parse_args(['--input',str(self.v),'--samples',str(self.s),'--out',str(self.d/'out'),'--min-dp','8','--min-gq','20','--min-call-rate','.75',*extra])
    def test_demo(self):
        r=m.run(self.args()); self.assertEqual(r['counts']['retained'],2); self.assertIn('AC=3;AN=5', (self.d/'out/filtered.vcf').read_text())
    def test_stratum_filter(self): self.assertEqual(m.run(self.args('--min-stratum-call-rate','1'))['counts']['retained'],1)
    def test_duplicate_metadata(self):
        with self.s.open('a') as f: f.write('H1\t1\tA\n')
        with self.assertRaises(m.Invalid): m.run(self.args())
    def test_sample_mismatch(self):
        self.s.write_text(self.s.read_text().replace('H1','H3'))
        with self.assertRaises(m.Invalid): m.run(self.args())
        self.assertFalse((self.d/'out').exists())
    def test_wrong_ploidy(self):
        self.s.write_text(self.s.read_text().replace('H1\t1','H1\t2'))
        with self.assertRaises(m.Invalid): m.run(self.args())
    def test_existing_output(self):
        (self.d/'out').mkdir(); (self.d/'out/keep').write_text('keep')
        with self.assertRaises(m.Invalid): m.run(self.args())
        self.assertEqual((self.d/'out/keep').read_text(),'keep')
    def test_gzip(self):
        p=self.d/'in.vcf.gz'; p.write_bytes(gzip.compress(self.v.read_bytes())); self.v=p
        self.assertEqual(m.run(self.args())['counts']['retained'],2)
    def test_gzip_truncated(self):
        p=self.d/'in.vcf.gz'; p.write_bytes(gzip.compress(self.v.read_bytes())[:-8]); self.v=p
        with self.assertRaises(EOFError): m.run(self.args())
    def test_invalid_rate(self):
        with self.assertRaises(m.Invalid): m.run(self.args('--min-call-rate','nan'))
    def test_hashes(self):
        r=m.run(self.args()); self.assertEqual(r['input_sha256']['input'],m.digest(self.v)); self.assertTrue((self.d/'out/outputs.sha256').exists())
if __name__=='__main__': unittest.main()
