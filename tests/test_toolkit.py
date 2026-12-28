import contextlib,csv,gzip,io,json,pathlib,subprocess,sys,tempfile,unittest
import vcf_toolkit as t
ROOT=pathlib.Path(__file__).resolve().parents[1]; DEMO=ROOT/'examples/demo/input.vcf'; SHEET=ROOT/'examples/demo/samples.tsv'

class ToolkitTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.dir=pathlib.Path(self.tmp.name); self.out=self.dir/'out'; self.src=self.dir/'input.vcf'; self.src.write_bytes(DEMO.read_bytes())
    def tearDown(self): self.tmp.cleanup()
    def run_cli(self,*extra,src=None,sheet=SHEET,expected=0):
        argv=['--input',str(src or self.src),'--out',str(self.out),'--min-call-rate','0.75']
        if sheet: argv+=['--samples',str(sheet)]
        with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()) as err: rc=t.main(argv+list(extra))
        self.assertEqual(rc,expected,err.getvalue()); return err.getvalue() if rc==2 else json.loads((self.out/'summary.json').read_text())
    def replace(self,old,new):
        v=self.src.read_text(); self.assertIn(old,v); self.src.write_text(v.replace(old,new,1))
    def rows(self): return [x.split('\t') for x in (self.out/'filtered.vcf').read_text().splitlines() if not x.startswith('#')]
    def test_demo_truth(self):
        s=self.run_cli('--min-group-call-rate','0.5'); self.assertEqual(s['retained'],3); self.assertEqual(s['candidates'],6); self.assertEqual(s['genotype_disposition']['CALLED'],17)
        subprocess.run([sys.executable,str(ROOT/'scripts/verify_demo.py'),str(self.out)],check=True,capture_output=True)
    def test_allele_counts_recomputed(self):
        self.run_cli(); r=self.rows()[1]; self.assertIn('AC=3;AN=6;NS=3;',r[7]); self.assertEqual(r[10],t.MASK)
    def test_stale_info_dropped(self):
        self.replace('AC=4;AN=8','AC=99;AN=999;OLD=foo'); self.run_cli(); self.assertNotIn('OLD=',(self.out/'filtered.vcf').read_text())
    def test_phasing_removed(self):
        self.run_cli(); self.assertTrue(self.rows()[0][-1].startswith('0/1:'))
    def test_group_filter(self):
        s=self.run_cli('--min-call-rate','0.5','--min-group-call-rate','0.5'); self.assertEqual(s['site_disposition']['LOW_GROUP_CALL_RATE'],1)
    def test_mac_filter(self): self.assertEqual(self.run_cli()['site_disposition']['LOW_MAC'],1)
    def test_maf_filter(self): self.assertEqual(self.run_cli('--min-maf','0.5')['retained'],3)
    def test_max_depth(self): self.assertEqual(self.run_cli('--max-dp','15',expected=1)['retained'],0)
    def test_gzip(self):
        path=self.dir/'input.vcf.gz'; path.write_bytes(gzip.compress(DEMO.read_bytes())); self.assertEqual(self.run_cli(src=path)['retained'],3)
    def test_truncated_gzip(self):
        path=self.dir/'bad.vcf.gz'; path.write_bytes(gzip.compress(DEMO.read_bytes())[:-8]); self.run_cli(src=path,expected=2); self.assertFalse(self.out.exists())
    def test_subset_reorder(self):
        sheet=self.dir/'sub.tsv'; sheet.write_text('sample\nB1\nA1\n'); s=self.run_cli(sheet=sheet); self.assertEqual(s['samples'],['B1','A1']); self.assertEqual(self.rows()[0][9:],[ '1/1:20:60:0,20','0/0:20:60:20,0'])
    def test_unknown_sample(self):
        sheet=self.dir/'sub.tsv'; sheet.write_text('sample\nX\n'); self.run_cli(sheet=sheet,expected=2); self.assertFalse(self.out.exists())
    def test_duplicate_sample(self):
        sheet=self.dir/'sub.tsv'; sheet.write_text('sample\nA1\nA1\n'); self.run_cli(sheet=sheet,expected=2)
    def test_duplicate_header(self): self.replace('\tA1\tA2\tB1\tB2\n','\tA1\tA1\tB1\tB2\n'); self.run_cli(expected=2)
    def test_haploid_rejected(self): self.replace('0/0:20:60:20,0','0:20:60:20,0'); self.run_cli(expected=2)
    def test_triploid_rejected(self): self.replace('0/0:20:60:20,0','0/0/1:20:60:20,0'); self.run_cli(expected=2)
    def test_invalid_allele_rejected(self): self.replace('0/0:20:60:20,0','0/2:20:60:20,0'); self.run_cli(expected=2)
    def test_partial_missing(self): self.replace('0/0:20:60:20,0','0/.:20:60:20,0'); self.assertEqual(self.run_cli()['genotype_disposition']['MISSING_GT'],1)
    def test_missing_dp(self): self.replace('0/0:20:60:20,0','0/0:.:60:20,0'); self.assertEqual(self.run_cli()['genotype_disposition']['MISSING_DP'],1)
    def test_ad_invalid(self): self.replace('0/1:20:60:10,10','0/1:20:60:10,10,0'); self.run_cli(expected=2)
    def test_invalid_dp(self): self.replace('0/0:20:60:20,0','0/0:-2:60:20,0'); self.run_cli(expected=2)
    def test_unsorted(self): self.replace('toy_chr\t20\t','toy_chr\t5\t'); self.run_cli(expected=2)
    def test_duplicate_position(self): self.replace('toy_chr\t20\t','toy_chr\t10\t'); self.run_cli(expected=2)
    def test_bad_columns(self): self.replace('\t1|0:20:60:11,9\n','\n'); self.run_cli(expected=2)
    def test_bad_qual(self): self.replace('\t60\tPASS','\tNaN\tPASS'); self.run_cli(expected=2)
    def test_unfiltered_default(self): self.replace('\t60\tPASS','\t60\t.'); self.assertEqual(self.run_cli()['retained'],2)
    def test_unfiltered_opt_in(self): self.replace('\t60\tPASS','\t60\t.'); self.run_cli('--allow-unfiltered'); self.assertEqual(self.rows()[0][6],'.')
    def test_threshold_nan(self): self.run_cli('--min-maf','nan',expected=2)
    def test_group_requires_sheet(self): self.run_cli('--min-group-call-rate','0.5',sheet=None,expected=2)
    def test_no_overwrite(self): self.out.mkdir(); (self.out/'sentinel').write_text('keep'); self.run_cli(expected=2); self.assertEqual((self.out/'sentinel').read_text(),'keep')
    def test_manifest(self):
        self.run_cli(); subprocess.run(['sha256sum','-c','outputs.sha256'],cwd=self.out,check=True,capture_output=True)
    def test_header_only(self):
        self.src.write_text('\n'.join(x for x in self.src.read_text().splitlines() if x.startswith('#'))+'\n'); s=self.run_cli(expected=1); self.assertEqual(s['records'],0)
    def test_no_mutation(self):
        before=t.sha256(self.src); self.run_cli(); self.assertEqual(t.sha256(self.src),before)
    def test_sample_qc_denominator(self):
        self.run_cli();
        with (self.out/'sample_qc.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
        a2=rows[1]; self.assertEqual((a2['candidate_sites'],a2['called_candidate'],a2['retained_sites'],a2['called_retained']),('6','3','3','1'))

if __name__=='__main__': unittest.main()
