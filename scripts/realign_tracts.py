"""Test if rearranging alignment gaps explains a focal cluster of substitutions."""
import argparse
import csv
import gzip
import subprocess
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

DNA=set('ACGT')


def run_locus(job):
    path,rows=job
    with gzip.open(path,'rt') as f:
        panel={e.split('\n',1)[0]:''.join(e.splitlines()[1:]) for e in f.read().split('>')[1:]}
    panel.pop('GSM24116',None)
    return [check(r,panel) for r in rows]


def check(r,panel):
    locus,tip,allele=r['locus'],r['specimen'],r['allele']
    name=tip+'_'+allele
    lo,hi=int(r['start'])-1,int(r['end'])
    focal=panel[name]
    # Anchor the window on callable bases on either side of the entire original tract.
    def anchor(positions):
        for j in positions:
            if j>=0 and j+7<=len(focal) and set(focal[j:j+7])<=DNA and len(set(focal[j:j+7]))>=3:
                return j
        return None
    left=anchor(range(lo-20,lo-42,-1))
    right=anchor(range(hi+13,hi+35))
    prefix=[locus,tip,allele,lo+1,hi]
    def skip(reason,peers=0):
        return prefix+[reason,peers,'.','.','.','.','.','.','.','.','.','.','.','.']
    if left is None or right is None:
        return skip('insufficient_flanks')
    end=right+7
    raw=focal[left:end]
    core_index=lo-left,hi-left
    if not set(raw)<=DNA|{'-'}:
        return skip('ambiguous_focal_window')
    # Seven-base anchors may differ by one nucleotide, with no gap in either anchor.
    # Restrict peers to complete windows; keep each original gap configuration for comparison.
    originals=defaultdict(list)
    for key,seq in panel.items():
        s=seq[left:end]
        if len(s)!=len(raw) or not set(s)<=DNA|{'-'}:
            continue
        if any('-' in flank or sum(c!=d for c,d in zip(flank,ref))>1
               for flank,ref in [(s[:7],raw[:7]),(s[-7:],raw[-7:])]):
            continue
        originals[s].append(key)
    ns=len({t.split('_')[0] for ids in originals.values() for t in ids if t.split('_')[0]!=tip})
    if ns<10:
        return skip('few_comparable_peers',ns)
    unique=list(dict.fromkeys(s.replace('-','') for s in originals))
    files=''.join('>s%d\n%s\n'%(i,s) for i,s in enumerate(unique))
    if len(unique)==1:
        aligned=dict.fromkeys(unique,unique[0])
    else:
        with tempfile.TemporaryDirectory() as tmp:
            res=subprocess.check_output(['mafft','--quiet','--nuc','--localpair','--maxiterate','1000',
                                         '--thread','1','-'],input=files,text=True,cwd=tmp)
        aligned={}
        for x in res.strip().split('>')[1:]:
            k,*parts=x.splitlines()
            aligned[unique[int(k[1:])]]=''.join(parts).upper()
        assert all(v.replace('-','')==k for k,v in aligned.items())
    post=aligned[raw.replace('-','')]
    # Count substitutions in the same focal nucleotides before and after realignment.
    original_cols=[i for i,c in enumerate(raw) if c!='-']
    new_cols=[i for i,c in enumerate(post) if c!='-']
    core=[i for i in original_cols if core_index[0]<=i<core_index[1]]
    proj=dict(zip(original_cols,new_cols))
    def counts(a,b,cols):
        return sum(a[j]!=b[j] and b[j]!='-' for j in cols)
    options=[]
    for seq,ids in originals.items():
        peers=[k for k in ids if k!=name]
        if not peers:
            continue
        ref=aligned[seq.replace('-','')]
        before=counts(raw,seq,core)
        after=counts(post,ref,[proj[j] for j in core])
        gapruns=[]
        prev=0
        for a,b in zip(post,ref):
            if a==b=='-':
                continue
            kind=1 if a=='-' else -1 if b=='-' else 0
            if kind:
                if kind==prev:
                    gapruns[-1]+=1
                else:
                    gapruns.append(1)
            prev=kind
        total_sub=sum(a!=b and a!='-' and b!='-' for a,b in zip(post,ref))
        if seq==raw:
            label,rank='already_identical',0
        elif raw.replace('-','')==seq.replace('-','') and before>=4:
            label,rank='gap_placement_only',1
        elif (before>=4 and after<=1 and total_sub<=3 and gapruns and
              (len(gapruns)==1 and max(gapruns)<=20 or len(gapruns)<=2 and max(gapruns)<=3)):
            label,rank='indel_explains_cluster',2
        elif before<=1 and after<=1 and total_sub<=3:
            label,rank='close_before_realigning',3
        else:
            label,rank='residual',4
        representative=next((k for k in peers if k.split('_')[0]!=tip),peers[0])
        score=(rank,after,total_sub+sum(gapruns),len(gapruns),-len(peers),representative)
        options.append((score,label,representative,before,after,total_sub,gapruns,seq,ref))
    _,label,key,before,after,total,gaps,seq,ref=min(options,key=lambda v:v[0])
    if label=='residual':
        label='substitutions_persist' if after>=4 else 'mixed_or_inconclusive'
    return prefix+[label,ns,key,before,after,total,','.join(map(str,gaps)) or '0',
                   left+1,end,len(unique),raw,seq,post,ref]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('alignments',type=Path)
    p.add_argument('focused',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--threads',type=int,default=4)
    a=p.parse_args()
    by=defaultdict(list)
    for r in csv.DictReader(a.focused.open(),delimiter='\t'):
        by[r['locus']].append(r)
    jobs=[(a.alignments/(k+'.fasta.gz'),v) for k,v in by.items()]
    with a.output.open('w') as f,ThreadPoolExecutor(max_workers=a.threads) as pool:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('locus specimen allele start end alignment_result peer_specimens example_peer core_sub_before core_sub_after window_sub_after gap_run_lengths_after window_start window_end unique_sequences focal_before peer_before focal_after peer_after'.split())
        n=0
        for rows in pool.map(run_locus,jobs):
            w.writerows(rows)
            n+=len(rows)
            f.flush()
        print('Assessed',n,'intervals')
if __name__=='__main__':
    main()
