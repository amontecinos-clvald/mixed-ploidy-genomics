#!/usr/bin/env python3
"""Strict per-sample haploid/diploid SNP QC, without pseudodiploid conversion."""
import argparse, csv, gzip, hashlib, html, json, math, re, sys, shutil
from collections import Counter
from pathlib import Path
VERSION='0.1.0'
class Invalid(ValueError): pass

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def metadata(p):
    with p.open(encoding='utf-8',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        if reader.fieldnames!=['sample','ploidy','group']: raise Invalid('metadata header must be sample, ploidy, group (TSV)')
        out={}
        for r in reader:
            s=r['sample']; pl=r['ploidy']; g=r['group']
            if None in r or not s or not g or re.search(r'\s',s) or re.search(r'[\t\r\n]',g) or pl not in ('1','2') or s in out: raise Invalid('invalid or duplicate metadata row')
            out[s]=(int(pl),g)
    if not out: raise Invalid('empty metadata')
    return out

def opener(p):
    return gzip.open(p,'rt',encoding='utf-8') if p.name.endswith(('.gz','.bgz')) else p.open(encoding='utf-8')

def genotype(gt, pl):
    if gt=='.': return None
    a=re.split(r'[/|]',gt)
    if len(a)!=pl or any(x not in ('0','1','.') for x in a): raise Invalid(f'GT {gt!r} incompatible with declared ploidy {pl} or biallelic SNP')
    if '.' in a: return None
    return tuple(sorted(map(int,a)))

def integer(x):
    return int(x) if re.fullmatch(r'[0-9]+',x) else None

def evaluate(fmt,raw,pl,min_dp,min_gq):
    fields=raw.split(':')
    if len(fields)>len(fmt): raise Invalid('too many FORMAT values')
    d=dict(zip(fmt,fields)); a=genotype(d.get('GT','.'),pl)
    if a is None: return None,'missing'
    for key,limit in [('DP',min_dp),('GQ',min_gq)]:
        if limit is not None:
            v=integer(d.get(key,'.'))
            if v is None: return None,key.lower()+'_missing_or_invalid'
            if v<limit: return None,key.lower()+'_low'
    return a,'called'

def stats(calls):
    ac=sum(sum(x) for x in calls if x is not None); an=sum(len(x) for x in calls if x is not None)
    ns=sum(x is not None for x in calls)
    return ac,an,ns,ns/len(calls) if calls else None

def txt(x): return '.' if x is None else format(x,'.10g') if isinstance(x,float) else str(x)

def writer(f, header):
    w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(header); return w

def write_header(f,contigs,samples):
    f.write('##fileformat=VCFv4.3\n##source=mixed-ploidy-genomics-v'+VERSION+'\n')
    for h in contigs: f.write(h+'\n')
    for tag,num,typ,desc in [('AC','A','Integer','Alternate allele count in complete called genotypes'),('AN','1','Integer','Number of alleles in complete called genotypes'),('AF','A','Float','Alternate allele frequency'),('NS','1','Integer','Samples with complete genotypes')]:
        f.write(f'##INFO=<ID={tag},Number={num},Type={typ},Description="{desc}">\n')
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Unphased genotype with declared ploidy">\n')
    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(samples)+'\n')

def run(a):
    inp=Path(a.input).resolve(strict=True); meta=Path(a.samples).resolve(strict=True); out=Path(a.out).resolve()
    if out.exists(): raise Invalid('output directory already exists')
    if not inp.is_file() or not meta.is_file(): raise Invalid('inputs must be files')
    for k in ('min_call_rate','min_stratum_call_rate'):
        v=getattr(a,k)
        if not math.isfinite(v) or not 0<=v<=1: raise Invalid(k+' must be between 0 and 1')
    for k in ('min_dp','min_gq','min_mac'):
        v=getattr(a,k)
        if v is not None and v<0: raise Invalid(k+' must be nonnegative')
    md=metadata(meta); hashes={'input':digest(inp),'samples':digest(meta)}
    out.parent.mkdir(parents=True,exist_ok=True); out.mkdir()
    counters=Counter(); samplecounts={s:Counter() for s in md}
    try:
        with opener(inp) as src, (out/'filtered.vcf').open('w') as vf, (out/'site_audit.tsv').open('w',newline='') as sf, (out/'stratum_qc.tsv').open('w',newline='') as gf:
            sw=writer(sf,['chrom','pos','status','reason','AC','AN','NS','call_rate','allele_call_rate','MAC','MAF']); gw=writer(gf,['chrom','pos','group','ploidy','samples','AC','AN','NS','call_rate'])
            contigs=[]; names=None; format_seen=False; last_chrom=None; last_pos=0; closed=set()
            for line_no,line in enumerate(src,1):
                l=line.rstrip('\r\n')
                if not l: raise Invalid(f'line {line_no}: blank line')
                if names is None:
                    if l.startswith('##fileformat='):
                        if format_seen or l not in ('##fileformat=VCFv4.1','##fileformat=VCFv4.2','##fileformat=VCFv4.3'): raise Invalid('supported VCF versions are 4.1–4.3')
                        format_seen=True
                    elif l.startswith('##contig='): contigs.append(l)
                    elif l.startswith('##'): pass
                    elif l.startswith('#CHROM\t'):
                        h=l.split('\t'); names=h[9:]
                        if not format_seen or h[:9]!=['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT'] or len(names)!=len(set(names)) or set(names)!=set(md): raise Invalid('VCF header and sample metadata must match exactly')
                        write_header(vf,contigs,names)
                        strata={}
                        for i,s in enumerate(names):
                            pl,g=md[s]; strata.setdefault((g,pl),[]).append(i)
                    else: raise Invalid(f'line {line_no}: invalid VCF header')
                    continue
                row=l.split('\t')
                if len(row)!=9+len(names): raise Invalid(f'line {line_no}: wrong column count')
                chrom,pos,id_,ref,alt,qual,flt,info,format_=row[:9]
                if not chrom or re.search(r'\s',chrom) or not re.fullmatch(r'[1-9][0-9]*',pos): raise Invalid(f'line {line_no}: invalid coordinate')
                p=int(pos)
                if chrom!=last_chrom:
                    if chrom in closed: raise Invalid('noncontiguous contig')
                    if last_chrom is not None: closed.add(last_chrom)
                    last_chrom=chrom; last_pos=0
                if p<last_pos: raise Invalid('unsorted coordinates')
                last_pos=p; counters['input']+=1
                reason=None
                if not (re.fullmatch('[ACGTacgt]',ref) and re.fullmatch('[ACGTacgt]',alt) and ref.upper()!=alt.upper()): reason='not_biallelic_snp'
                elif flt!='PASS' and not (a.allow_unfiltered and flt=='.'): reason='input_filter'
                if reason:
                    counters[reason]+=1; sw.writerow([chrom,pos,'DROP',reason]+['.']*7); continue
                fmt=format_.split(':')
                if not fmt or fmt[0]!='GT' or len(fmt)!=len(set(fmt)): raise Invalid(f'line {line_no}: GT must be first and FORMAT keys unique')
                calls=[]
                for s,raw in zip(names,row[9:]):
                    try: call,r=evaluate(fmt,raw,md[s][0],a.min_dp,a.min_gq)
                    except Invalid as e: raise Invalid(f'line {line_no}, sample {s}: {e}') from e
                    calls.append(call); samplecounts[s][r]+=1
                ac,an,ns,cr=stats(calls); mac=min(ac,an-ac); maf=mac/an if an else None
                rates=[]
                for (g,pl),ix in sorted(strata.items()):
                    gac,gan,gns,gcr=stats([calls[i] for i in ix]); rates.append(gcr)
                    gw.writerow([chrom,pos,g,pl,len(ix),gac,gan,gns,txt(gcr)])
                reason='no_called_alleles' if an==0 else 'call_rate' if cr<a.min_call_rate else 'stratum_call_rate' if min(rates)<a.min_stratum_call_rate else 'mac' if mac<a.min_mac else 'retained'
                counters[reason]+=1
                sw.writerow([chrom,pos,'KEEP' if reason=='retained' else 'DROP',reason,ac,an,ns,txt(cr),txt(an/sum(md[s][0] for s in names)),mac,txt(maf)])
                if reason=='retained':
                    gs=['/'.join(map(str,c)) if c is not None else '/'.join(['.']*md[s][0]) for s,c in zip(names,calls)]
                    vf.write('\t'.join([chrom,pos,id_,ref.upper(),alt.upper(),qual,flt,f'AC={ac};AN={an};AF={txt(ac/an)};NS={ns}','GT']+gs)+'\n')
            if names is None: raise Invalid('no VCF sample header')
        with (out/'sample_qc.tsv').open('w',newline='') as f:
            reasons=['called','missing','dp_missing_or_invalid','dp_low','gq_missing_or_invalid','gq_low']; w=writer(f,['sample','ploidy','group']+reasons)
            for s in names: w.writerow([s,md[s][0],md[s][1],*[samplecounts[s][k] for k in reasons]])
        summary={'version':VERSION,'status':'PASS','counts':dict(counters),'samples':len(md),'ploidy_counts':dict(Counter(pl for pl,g in md.values())),'parameters':vars(a),'input_sha256':hashes,'python':sys.version.split()[0]}
        (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        (out/'report.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Mixed ploidy QC</title><style>body{font:16px system-ui;max-width:800px;margin:50px auto;padding:20px}pre{background:#f0f4f6;padding:20px;white-space:pre-wrap}</style><h1>Mixed-ploidy genomic QC</h1><p>Native allele counts; no pseudodiploid conversion. PASS indicates computational completion, not biological suitability.</p><pre>'+html.escape(json.dumps(summary,indent=2))+'</pre></html>')
        with (out/'outputs.sha256').open('w') as f:
            for p in sorted(out.iterdir()):
                if p.name!='outputs.sha256': f.write(f'{digest(p)}  {p.name}\n')
        print(f"PASS: {counters['retained']}/{counters['input']} records retained; {len(md)} samples")
    except BaseException:
        shutil.rmtree(out); raise
    return summary

def parser():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--version',action='version',version=VERSION)
    p.add_argument('--input',required=True); p.add_argument('--samples',required=True); p.add_argument('--out',required=True)
    p.add_argument('--min-dp',type=int,default=None); p.add_argument('--min-gq',type=int,default=None); p.add_argument('--min-call-rate',type=float,default=.8); p.add_argument('--min-stratum-call-rate',type=float,default=0); p.add_argument('--min-mac',type=int,default=1); p.add_argument('--allow-unfiltered',action='store_true'); return p

def main():
    try: run(parser().parse_args())
    except (ValueError,OSError,EOFError) as e: print(f'FAIL: {e}',file=sys.stderr); return 2
    return 0
if __name__=='__main__': sys.exit(main())
