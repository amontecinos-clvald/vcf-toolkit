#!/usr/bin/env python3
import csv,json,pathlib,sys
out=pathlib.Path(sys.argv[1]); s=json.loads((out/'summary.json').read_text())
assert (s['records'],s['candidates'],s['retained'])==(10,6,3),s
assert s['site_disposition']=={'RETAINED':3,'LOW_CALL_RATE':2,'LOW_MAC':1,'LOW_OR_MISSING_QUAL':1,'NOT_BIALLELIC_SNP':2,'UPSTREAM_FILTER':1},s
rows=[l.rstrip('\n').split('\t') for l in (out/'filtered.vcf').open() if not l.startswith('#')]
assert [r[1] for r in rows]==['10','20','90'],rows
assert rows[0][7].startswith('AC=4;AN=8;NS=4;'),rows[0]
for r in rows[1:]:
    assert r[7].startswith('AC=3;AN=6;NS=3;'),r
    assert r[10]=='./.:.:.:.',r
assert rows[0][-1].startswith('0/1:'),rows[0]
print('DEMO PASS: retained positions, genotype masks, unphasing, AC/AN and exclusion counts match expected truth.')
