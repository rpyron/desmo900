"""Realign all queued regions on scratch copies and trace flags by nucleotide identity."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import partial
import gzip
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from profiles import records
from scan_tracts import scan, copy_flags, clusters, DNA
from read_tracts import focused


def realign_window(mat):
    seqs=[s.tobytes().replace(b'-',b'') for s in mat]
    unique=list(dict.fromkeys(s for s in seqs if s))
    inp=b''.join(b'>s%d\n'%i+s+b'\n' for i,s in enumerate(unique))
    with TemporaryDirectory() as work:
        run=subprocess.run(['mafft','--quiet','--nuc','--retree','2','--maxiterate','0','--thread','1','-'],
                           input=inp,capture_output=True,cwd=work,check=True)
    ids,m=records(run.stdout)
    lookup={unique[int(n[1:])]:row.tobytes() for n,row in zip(ids,m)}
    assert all(a==b.replace(b'-',b'') for a,b in lookup.items())
    lookup[b'']=b'-'*m.shape[1]
    return np.frombuffer(b''.join(lookup[s] for s in seqs),dtype='S1').reshape(len(seqs),-1)


def pair_rescreen(names,mat,flags):
    """Keep population base frequencies, but measure a pair's windows without shared gaps."""
    idx=[i for i,n in enumerate(names) if n.endswith(('_seq1','_seq2'))]
    ids=[names[i] for i in idx]
    arr=mat[idx].view('u1')
    good=np.isin(arr,DNA)
    col=np.arange(arr.shape[1])
    span=(col>=good.argmax(axis=1)[:,None]) & (col<arr.shape[1]-good[:,::-1].argmax(axis=1)[:,None]) & good.any(axis=1)[:,None]
    cov=(span[::2]|span[1::2]).sum(axis=0)>=20
    gap=((arr==ord('-')) & span).sum(axis=0)>=.8*np.maximum(1,span.sum(axis=0))
    rare=np.zeros_like(good)
    for nt in DNA:
        present=arr==nt
        rare |= present & ((present[::2]|present[1::2]).sum(axis=0)<=2) & cov
    found=defaultdict(list)
    stats={}
    for tip in {r['specimen'] for r in flags}:
        a=ids.index(tip+'_seq1');assert ids[a+1]==tip+'_seq2'
        use=np.flatnonzero((arr[a]!=45)|(arr[a+1]!=45))
        pair=arr[a:a+2][:,use]; ok=good[a:a+2][:,use]
        keys=[(tip,'seq1'),(tip,'seq2')]
        for z in copy_flags('local',keys,pair,ok):
            found[tip+'_'+z[2]].append((use[z[3]-1],use[z[4]-1]+1,'copy'))
        for h in (0,1):
            key=ids[a+h]
            stats[key]=(rare[a+h],good[a+(1-h)] & (arr[a+h]!=arr[a+(1-h)]),good[a+(1-h)])
            for pts in clusters(np.flatnonzero(rare[a+h,use]),20,4):
                lo,hi=pts[0],pts[-1]
                rec=dict(rare_calls=len(pts), start=int(lo)+1,end=int(hi)+1,
                         gap_majority_calls=int(gap[use[pts]].sum()),
                         left20_called=int(ok[h,max(0,lo-20):lo].sum()),right20_called=int(ok[h,hi+1:hi+21].sum()),
                         mate_callable=int(ok[1-h,pts].sum()),mate_identical=int((pair[h,pts]==pair[1-h,pts]).sum()))
                found[key].append((use[lo],use[hi]+1,'focused' if focused(rec) else 'broad'))
    return found,stats


def run_locus(job,src,out,reuse):
    L,flags=job
    names,mat=records(gzip.decompress((src/(L+'.fasta.gz')).read_bytes()))
    windows=[]
    for r in sorted(flags,key=lambda v:int(v['start'])):
        a=max(0,int(r['start'])-1-30)
        b=min(mat.shape[1],int(r['end'])+30)
        if windows and a<=windows[-1][1]:
            windows[-1][1]=max(windows[-1][1],b)
        else:
            windows.append([a,b])
    dest=out/(L+'.fasta.gz')
    if reuse:
        postnames,post=records(gzip.decompress(dest.read_bytes()))
        assert postnames==names
    else:
        pieces=[]
        cursor=0
        for a,b in windows:
            pieces.extend([mat[:,cursor:a],realign_window(mat[:,a:b])])
            cursor=b
        post=np.concatenate([*pieces,mat[:,cursor:]],axis=1)
        with gzip.open(dest,'wb',compresslevel=1) as f:
            for n,x,y in zip(names,mat,post):
                assert x.tobytes().replace(b'-',b'')==y.tobytes().replace(b'-',b'')
                f.write(b'>'+n.encode()+b'\n'+y.tobytes()+b'\n')
    rare,copies=scan(dest,with_copies=True)
    by=defaultdict(list)
    for z in rare:
        keys='locus specimen allele start end rare_calls private_calls gap_majority_calls mate_identical mate_callable left20_called right20_called from_first_called to_last_called'.split()
        vals=dict(zip(keys,z))
        by[z[1]+'_'+z[2]].append((z[3]-1,z[4],'focused' if focused(vals) else 'broad'))
    for z in copies:
        by[z[1]+'_'+z[2]].append((z[3]-1,z[4],'copy'))
    postflags,poststats=pair_rescreen(names,post,flags)
    preflags,prestats=pair_rescreen(names,mat,flags)
    results=[]
    for r in flags:
        name=r['specimen']+'_'+r['allele']
        i=names.index(name)
        lo,hi=int(r['start'])-1,int(r['end'])
        ix=np.flatnonzero(mat[i]!=b'-'); iy=np.flatnonzero(post[i]!=b'-')
        new=iy[(ix>=lo)&(ix<hi)]
        hits={kind for a,b,kind in by[name] if np.sum((a<=new)&(new<b))>=4}
        label='shortlisted' if hits&{'focused','copy'} else 'broad_only' if hits else 'no_flag'
        oldcols=ix[(ix>=lo)&(ix<hi)]
        signals=[]
        for gg,pp in [(preflags,oldcols),(postflags,new)]:
            sig={kind for a,b,kind in gg[name] if np.sum((a<=pp)&(pp<b))>=4}
            signals.append('+'.join(sorted(sig)) or '.')
        pair_status = ('still_focused' if set(signals[-1].split('+')) & {'focused','copy'}
                       else 'no_flag' if signals[-1] == '.' else 'broad_only')
        nums=[int(x[cols].sum()) for ss,cols in [(prestats,oldcols),(poststats,new)] for x in ss[name]]
        results.append([L,r['specimen'],r['allele'],lo+1,hi,r['signal'],int(new[0])+1,int(new[-1])+1,
                        '+'.join(sorted(hits)) or '.',label,*signals,pair_status,*nums])
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('alignments',type=Path);p.add_argument('queue',type=Path);p.add_argument('scratch',type=Path)
    p.add_argument('report',type=Path);p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--reuse',action='store_true',help='Read previously generated scratch alignments')
    a=p.parse_args();a.scratch.mkdir(exist_ok=True,parents=True)
    by=defaultdict(list)
    for x in csv.DictReader(a.queue.open(),delimiter='\t'):by[x['locus']].append(x)
    with a.report.open('w') as f,ThreadPoolExecutor(max_workers=a.jobs) as pool:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('locus specimen allele old_start old_end old_signal new_start new_end all_column_signals_after all_column_status_after pair_signals_before pair_signals_after pair_status_after rare_before mate_differences_before mate_called_before rare_after mate_differences_after mate_called_after'.split())
        for j,rows in enumerate(pool.map(partial(run_locus,src=a.alignments,out=a.scratch,reuse=a.reuse),by.items()),1):
            w.writerows(rows)
            if j%20==0:f.flush();print(j,'of',len(by),'loci',flush=True)
