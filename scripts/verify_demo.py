import csv,json,sys
from pathlib import Path
p=Path(sys.argv[1]); rows=[l.split('\t') for l in (p/'filtered.vcf').read_text().splitlines() if not l.startswith('#')]
assert [r[1] for r in rows]==['10','20'],rows
assert rows[0][7]=='AC=2;AN=6;AF=0.3333333333;NS=4'
assert rows[1][7]=='AC=3;AN=5;AF=0.6;NS=3'
assert rows[1][9:]==['.','1/1','0','0/1']
assert json.loads((p/'summary.json').read_text())['counts']=={'input':5,'retained':2,'mac':1,'call_rate':1,'not_biallelic_snp':1}
print('DEMO PASS: native ploidies, retained sites, masks and AC/AN match expected truth.')
