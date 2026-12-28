#!/usr/bin/env python3
"""Streaming quality filtering of normalized diploid biallelic SNP VCFs."""
import argparse, collections, csv, gzip, hashlib, html, json, math, os, pathlib, re, shutil, sys, tempfile, zlib
from datetime import datetime, timezone

VERSION = '0.1.0'
BASE = {'A','C','G','T'}
FIXED = ['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT']
MASK = './.:.:.:.'
class InputError(ValueError): pass

def open_vcf(path):
    with open(path,'rb') as f: magic = f.read(2)
    return gzip.open(path,'rt',encoding='utf-8',newline='') if magic == b'\x1f\x8b' else open(path,encoding='utf-8',newline='')

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

def uint(s, label):
    if s == '.': return None
    if not re.fullmatch(r'[0-9]+',s): raise InputError(f'Invalid {label}: {s!r}')
    return int(s)

def number(s,label):
    if s == '.': return None
    try: x=float(s)
    except ValueError: raise InputError(f'Invalid {label}: {s!r}') from None
    if not math.isfinite(x) or x<0: raise InputError(f'Invalid {label}: {s!r}')
    return x

def read_header(f):
    first=f.readline().rstrip('\r\n')
    if first not in ('##fileformat=VCFv4.2','##fileformat=VCFv4.3'):
        raise InputError('Expected VCFv4.2 or VCFv4.3 text (not BCF).')
    contigs=[]; seen=set(); reference=[]
    for line in f:
        line=line.rstrip('\r\n')
        if line.startswith('##contig='):
            m=re.match(r'##contig=<ID=([^,>]+)',line)
            if not m or m[1] in seen or not line.endswith('>'): raise InputError('Invalid or duplicate contig declaration')
            seen.add(m[1]); contigs.append(line)
        elif line.startswith('##reference='): reference.append(line)
        elif line.startswith('##'): continue
        elif line.startswith('#CHROM\t'):
            cols=line.split('\t'); samples=cols[9:]
            if cols[:9]!=FIXED or not samples or len(samples)!=len(set(samples)) or any(not s or any(c.isspace() for c in s) for s in samples):
                raise InputError('Invalid VCF sample header')
            return samples,contigs,reference,seen
        else: raise InputError('Missing #CHROM header or unexpected header line')
    raise InputError('Missing #CHROM header')

def select_samples(path, names):
    if path is None: return names, {n:'all' for n in names}
    with open(path,encoding='utf-8',newline='') as f:
        reader=csv.reader(f,delimiter='\t'); header=next(reader,[])
        if header not in (['sample'],['sample','group']): raise InputError('Sample TSV header must be sample or sample<TAB>group')
        groups={}
        for row in reader:
            if len(row)!=len(header) or any(not v or v.strip()!=v for v in row): raise InputError('Invalid sample sheet row')
            s=row[0]; g=row[1] if len(row)==2 else 'all'
            if s not in names or s in groups: raise InputError(f'Unknown or duplicate selected sample: {s}')
            groups[s]=g
    if not groups: raise InputError('Empty sample selection')
    return list(groups),groups

def genotype(fmt, field, args):
    vals=field.split(':')
    if len(vals)>len(fmt) or any(v=='' for v in vals): raise InputError('Malformed FORMAT sample field')
    d=dict(zip(fmt,vals)); gt=d.get('GT','.')
    if gt=='.': return MASK,None,'MISSING_GT'
    m=re.fullmatch(r'([01.])([/|])([01.])',gt)
    if not m: raise InputError(f'Unsupported/malformed genotype for diploid biallelic SNP: {gt!r}')
    if '.' in (m[1],m[3]): return MASK,None,'MISSING_GT'
    alleles=sorted([int(m[1]),int(m[3])]); ac=sum(alleles)
    dp=uint(d.get('DP','.'),'DP'); gq=uint(d.get('GQ','.'),'GQ')
    ad=d.get('AD','.'); depths=None
    if ad!='.':
        parts=ad.split(',')
        if len(parts)!=2: raise InputError('AD must have two values for a biallelic SNP')
        depths=[uint(v,'AD') for v in parts]
        if any(v is None for v in depths): depths=None
    if (args.min_dp>0 or args.max_dp is not None) and dp is None: return MASK,None,'MISSING_DP'
    if dp is not None and dp<args.min_dp: return MASK,None,'LOW_DP'
    if dp is not None and args.max_dp is not None and dp>args.max_dp: return MASK,None,'HIGH_DP'
    if args.min_gq>0 and gq is None: return MASK,None,'MISSING_GQ'
    if gq is not None and gq<args.min_gq: return MASK,None,'LOW_GQ'
    if ac==1 and args.min_ab>0:
        if depths is None or sum(depths)==0: return MASK,None,'MISSING_AD'
        ab=depths[1]/sum(depths)
        if not args.min_ab<=ab<=1-args.min_ab: return MASK,None,'ALLELE_BALANCE'
    v=f'{alleles[0]}/{alleles[1]}:{dp if dp is not None else "."}:{gq if gq is not None else "."}:{ad if depths is not None else "."}'
    return v,ac,'CALLED'

def emit_header(f, samples,contigs,reference):
    for line in ['##fileformat=VCFv4.2',f'##source=vcf-toolkit-{VERSION}',*reference,*contigs,
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count among retained called genotypes">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of called alleles">',
        '##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of samples with complete calls">',
        '##INFO=<ID=P03_AF,Number=1,Type=Float,Description="Alternate allele frequency computed from retained genotypes">',
        '##INFO=<ID=P03_MAF,Number=1,Type=Float,Description="Minor allele frequency computed from retained genotypes">',
        '##INFO=<ID=P03_CALL_RATE,Number=1,Type=Float,Description="Fraction of selected samples with complete calls">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Unphased diploid genotype after masking">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Input per-sample read depth for unmasked calls">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Input genotype quality for unmasked calls">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Input allele depths for unmasked calls">']:
        f.write(line+'\n')
    f.write('\t'.join(FIXED+samples)+'\n')

def fmt_num(x): return '.' if x is None else f'{x:.10g}'

def writer(f,header):
    w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(header); return w

def report(out,s):
    esc=lambda x:html.escape(str(x))
    rows=''.join(f'<tr><td>{esc(k)}</td><td>{v}</td></tr>' for k,v in sorted(s['site_disposition'].items()))
    masks=''.join(f'<tr><td>{esc(k)}</td><td>{v}</td></tr>' for k,v in sorted(s['genotype_disposition'].items()))
    settings=''.join(f'<tr><td>{esc(k)}</td><td>{esc(v)}</td></tr>' for k,v in s['thresholds'].items())
    (out/'report.html').write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8"><title>VCF Toolkit audit</title><style>body{{font:16px system-ui;max-width:900px;margin:36px auto;padding:20px;color:#20323c}}h1{{font-size:34px}}table{{width:100%;border-collapse:collapse}}td,th{{text-align:left;border-bottom:1px solid #dce4e7;padding:9px}}.stats{{display:flex;flex-wrap:wrap;gap:12px}}.stat{{background:#edf3f5;padding:16px;flex:1}}small{{color:#4b5f69}}</style><h1>VCF Toolkit</h1><p>Diploid biallelic SNP filtering · v{VERSION}</p><div class="stats"><div class="stat">Status<h2>{esc(s['status'])}</h2></div><div class="stat">Input records<h2>{s['records']}</h2></div><div class="stat">Retained SNPs<h2>{s['retained']}</h2></div><div class="stat">Selected samples<h2>{len(s['samples'])}</h2></div></div><h2>Site disposition (first exclusion reason)</h2><table><tr><th>Reason</th><th>Records</th></tr>{rows}</table><h2>Genotype disposition at candidate sites</h2><table><tr><th>Reason</th><th>Genotypes</th></tr>{masks}</table><h2>Run configuration</h2><table>{settings}</table><p>Execution status is not evidence of biological validity. Genotype masking precedes allele count and site filtering. Input QUAL is not recalculated. No callable invariant sites, reference validation, LD pruning, or mixed-ploidy inference.</p><small>See site_audit.tsv, sample_qc.tsv, group_qc.tsv and summary.json for complete audit details.</small></html>''',encoding='utf-8')

def process(a,out):
    src=pathlib.Path(a.input).resolve(); sheet=pathlib.Path(a.samples).resolve() if a.samples else None
    hashes={'vcf':{'path':str(src),'sha256':sha256(src)}}
    if sheet: hashes['samples']={'path':str(sheet),'sha256':sha256(sheet)}
    sites=collections.Counter(); geno=collections.Counter(); sample_qc=collections.defaultdict(collections.Counter)
    total=candidates=retained=0; chrom_prev=None; completed=set(); pos_prev=0; eligible_pos=None
    with open_vcf(src) as f, (out/'filtered.vcf').open('w',encoding='utf-8') as v, (out/'site_audit.tsv').open('w',newline='',encoding='utf-8') as sf, (out/'group_qc.tsv').open('w',newline='',encoding='utf-8') as gf:
        names,contigs,ref,declared=read_header(f); selected,groups=select_samples(sheet,names)
        indices=[names.index(s) for s in selected]; group_indices=collections.defaultdict(list)
        for i,s in enumerate(selected): group_indices[groups[s]].append(i)
        if a.min_group_call_rate is not None and not sheet: raise InputError('Group threshold requires an explicit sample sheet')
        emit_header(v,selected,contigs,ref)
        sw=writer(sf,['chrom','pos','ref','alt','input_filter','input_qual','disposition','called','masked_or_missing','AC','AN','AF','MAF','MAC','call_rate','min_group_call_rate'])
        gw=writer(gf,['chrom','pos','ref','alt','group','samples','called','AC','AN','call_rate','site_disposition'])
        for line in f:
            total+=1
            try:
                c=line.rstrip('\r\n').split('\t')
                if len(c)!=9+len(names): raise InputError('Incorrect number of VCF columns')
                chrom,ps,ident,refbase,alt,qs,flt,_,fmtstr=c[:9]
                pos=uint(ps,'POS'); qual=number(qs,'QUAL')
                if not chrom or any(z.isspace() for z in chrom) or pos is None or pos<1 or not refbase or not alt or not flt: raise InputError('Invalid site fields')
                if declared and chrom not in declared: raise InputError('Undeclared contig')
                if chrom!=chrom_prev:
                    if chrom in completed: raise InputError('Contig occurs in multiple blocks; sort input first')
                    if chrom_prev is not None: completed.add(chrom_prev)
                    chrom_prev=chrom; pos_prev=0; eligible_pos=None
                if pos<pos_prev: raise InputError('Unsorted positions; sort input first')
                pos_prev=pos
                reason=None; metrics=['.']*8
                if refbase not in BASE or alt not in BASE or refbase==alt: reason='NOT_BIALLELIC_SNP'
                elif flt!='PASS' and not (a.allow_unfiltered and flt=='.'): reason='UPSTREAM_FILTER'
                elif a.min_qual>0 and (qual is None or qual<a.min_qual): reason='LOW_OR_MISSING_QUAL'
                else:
                    if eligible_pos==pos: raise InputError('Multiple candidate SNP records at one position; resolve duplicates upstream')
                    eligible_pos=pos; candidates+=1
                    fmt=fmtstr.split(':')
                    if not fmt or fmt[0]!='GT' or len(fmt)!=len(set(fmt)): raise InputError('Candidate FORMAT must start with unique GT')
                    calls=[]; output=[]
                    for s,i in zip(selected,indices):
                        field,ac,why=genotype(fmt,c[9+i],a); calls.append(ac); output.append(field)
                        geno[why]+=1; sample_qc[s][why]+=1; sample_qc[s]['evaluated']+=1
                    called=sum(x is not None for x in calls); ac=sum(x for x in calls if x is not None); an=2*called
                    af=ac/an if an else None; mac=min(ac,an-ac) if an else None; maf=mac/an if an else None; rate=called/len(selected)
                    gstats=[]
                    for g,ix in group_indices.items():
                        gc=[calls[i] for i in ix if calls[i] is not None]; gstats.append((g,len(ix),len(gc),sum(gc),2*len(gc),len(gc)/len(ix)))
                    grate=min(x[-1] for x in gstats)
                    metrics=[called,len(selected)-called,ac,an,fmt_num(af),fmt_num(maf),mac if mac is not None else '.',fmt_num(rate)]
                    if not an: reason='NO_CALLS'
                    elif rate<a.min_call_rate: reason='LOW_CALL_RATE'
                    elif a.min_group_call_rate is not None and grate<a.min_group_call_rate: reason='LOW_GROUP_CALL_RATE'
                    elif mac<a.min_mac: reason='LOW_MAC'
                    elif maf<a.min_maf: reason='LOW_MAF'
                    else:
                        reason='RETAINED'; retained+=1
                        info=f'AC={ac};AN={an};NS={called};P03_AF={fmt_num(af)};P03_MAF={fmt_num(maf)};P03_CALL_RATE={fmt_num(rate)}'
                        v.write('\t'.join(c[:7]+[info,'GT:DP:GQ:AD']+output)+'\n')
                        for s,x in zip(selected,calls):
                            sample_qc[s]['retained_sites']+=1; sample_qc[s]['retained_called']+=int(x is not None)
                    for g,n,gc,gac,gan,gr in gstats: gw.writerow([chrom,pos,refbase,alt,g,n,gc,gac,gan,fmt_num(gr),reason])
                sites[reason]+=1
                sw.writerow([chrom,pos,refbase,alt,flt,qs,reason,*metrics,fmt_num(grate) if reason not in ('NOT_BIALLELIC_SNP','UPSTREAM_FILTER','LOW_OR_MISSING_QUAL') else '.'])
            except InputError as e: raise InputError(f'VCF record {total}: {e}') from e
    with (out/'sample_qc.tsv').open('w',newline='',encoding='utf-8') as f:
        reasons=['MISSING_GT','MISSING_DP','LOW_DP','HIGH_DP','MISSING_GQ','LOW_GQ','MISSING_AD','ALLELE_BALANCE']
        w=writer(f,['sample','group','candidate_sites','called_candidate','candidate_call_rate','retained_sites','called_retained','retained_call_rate',*reasons])
        for s in selected:
            q=sample_qc[s]; w.writerow([s,groups[s],q['evaluated'],q['CALLED'],fmt_num(q['CALLED']/q['evaluated'] if q['evaluated'] else None),q['retained_sites'],q['retained_called'],fmt_num(q['retained_called']/q['retained_sites'] if q['retained_sites'] else None),*[q[r] for r in reasons]])
    for entry in hashes.values():
        if sha256(entry['path'])!=entry['sha256']: raise InputError('Input changed during processing')
    settings={k:getattr(a,k) for k in ['min_dp','max_dp','min_gq','min_ab','min_qual','min_call_rate','min_group_call_rate','min_mac','min_maf','allow_unfiltered']}
    summary={'version':VERSION,'status':'PASS' if retained else 'WARN_EMPTY','timestamp_utc':datetime.now(timezone.utc).isoformat(),'python':sys.version.split()[0],'inputs':hashes,'thresholds':settings,'samples':selected,'input_samples':len(names),'groups':groups,'records':total,'candidates':candidates,'retained':retained,'site_disposition':dict(sites),'genotype_disposition':dict(geno),'notes':['First exclusion reason per site; first masking reason per candidate genotype.','Output GT is unphased; INFO rebuilt; input QUAL and FILTER retained.','Only normalized diploid biallelic A/C/G/T SNPs; excluded sites are recorded, not normalized or split.']}
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n',encoding='utf-8'); report(out,summary)
    with (out/'outputs.sha256').open('w',encoding='utf-8') as f:
        for p in sorted(out.iterdir()):
            if p.name!='outputs.sha256': f.write(f'{sha256(p)}  {p.name}\n')
    return summary

def parser():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--version',action='version',version=VERSION)
    p.add_argument('--input',required=True); p.add_argument('--out',required=True); p.add_argument('--samples',help='TSV: sample or sample<TAB>group')
    p.add_argument('--min-dp',type=int,default=8); p.add_argument('--max-dp',type=int); p.add_argument('--min-gq',type=int,default=20); p.add_argument('--min-ab',type=float,default=.25,help='Minimum ALT fraction for heterozygotes; 0 disables')
    p.add_argument('--min-qual',type=float,default=30); p.add_argument('--min-call-rate',type=float,default=.8); p.add_argument('--min-group-call-rate',type=float); p.add_argument('--min-mac',type=int,default=1); p.add_argument('--min-maf',type=float,default=0); p.add_argument('--allow-unfiltered',action='store_true')
    return p

def validate_args(a):
    for key,maximum in [('min_ab',.5),('min_maf',.5),('min_call_rate',1),('min_group_call_rate',1)]:
        x=getattr(a,key)
        if x is not None and (not math.isfinite(x) or not 0<=x<=maximum): raise InputError(f'{key} outside [0,{maximum}]')
    if min(a.min_dp,a.min_gq,a.min_mac)<0 or not math.isfinite(a.min_qual) or a.min_qual<0 or (a.max_dp is not None and a.max_dp<a.min_dp): raise InputError('Invalid depth, quality or MAC threshold')

def main(argv=None):
    a=parser().parse_args(argv); tmp=None
    try:
        validate_args(a); out=pathlib.Path(a.out).absolute()
        if os.path.lexists(out): raise InputError('Output already exists; choose a new directory')
        if not out.parent.is_dir(): raise InputError('Output parent directory must already exist')
        tmp=pathlib.Path(tempfile.mkdtemp(prefix='.p03-',dir=out.parent)); summary=process(a,tmp)
        if os.path.lexists(out): raise InputError('Output already exists')
        tmp.rename(out); tmp=None
        print(f"{summary['status']}: {summary['retained']}/{summary['records']} records retained; {len(summary['samples'])} samples")
        return 0 if summary['retained'] else 1
    except (InputError,OSError,EOFError,UnicodeError,csv.Error,ValueError,zlib.error) as e:
        print(f'ERROR: {e}',file=sys.stderr); return 2
    finally:
        if tmp is not None: shutil.rmtree(tmp,ignore_errors=True)

if __name__=='__main__': sys.exit(main())
