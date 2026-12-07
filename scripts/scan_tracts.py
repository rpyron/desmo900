"""Find clusters of rare nucleotide calls within individual AHE allele records."""
import argparse
import csv
import gzip
import random
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from profiles import records

DNA = np.frombuffer(b'ACGT', dtype='u1')


def clusters(sites, width, minimum):
    """Coalesce intersecting windows, reporting first and last rare call."""
    if len(sites) < minimum:
        return
    starts = np.flatnonzero(sites[minimum-1:] - sites[:len(sites)-minimum+1] < width)
    if not len(starts):
        return
    lo, hi = int(starts[0]), int(starts[0]) + minimum - 1
    for start in starts[1:]:
        if start > hi:
            yield sites[lo:hi+1]
            lo = start
        hi = start + minimum - 1
    yield sites[lo:hi+1]


def scan(path):
    locus = path.name.split('.')[0]
    names, matrix = records(gzip.decompress(path.read_bytes()))
    # The projected, unphased GSM24116 sequence is outside the assembler-error screen.
    rows = [i for i,n in enumerate(names) if n.endswith(('_seq1','_seq2'))]
    names = [names[i] for i in rows]
    keys = [n.rsplit('_',1) for n in names]
    assert all(a[0] == b[0] and a[1:] == ['seq1'] and b[1:] == ['seq2']
               for a,b in zip(keys[::2], keys[1::2]))
    mat = matrix[rows].view('u1')
    called = np.isin(mat,DNA)
    anybase = called.any(axis=1)
    first = called.argmax(axis=1)
    last = mat.shape[1]-1-called[:,::-1].argmax(axis=1)
    pos = np.arange(mat.shape[1])
    span = (first[:,None] <= pos) & (pos <= last[:,None]) & anybase[:,None]
    covered = (span[::2] | span[1::2]).sum(axis=0) >= 20
    gaps = ((mat == ord('-')) & span).sum(axis=0)
    gap_major = gaps >= .8*np.maximum(1,span.sum(axis=0))
    rare = np.zeros_like(called)
    private = np.zeros_like(called)
    for b in DNA:
        present = mat == b
        n = (present[::2] | present[1::2]).sum(axis=0)
        rare |= present & (n<=2) & covered
        private |= present & (n==1) & covered
    out = []
    for i, (sample,allele) in enumerate(keys):
        for sites in clusters(np.flatnonzero(rare[i]),20,4):
            lo, hi = int(sites[0]), int(sites[-1])
            ls, rs = called[i,max(0,lo-20):lo].sum(),called[i,hi+1:hi+21].sum()
            mate = mat[i^1,sites]
            shared = (mat[i,sites] == mate).sum()
            mcalled = called[i^1,sites].sum()
            out.append((locus,sample,allele,lo+1,hi+1,len(sites),private[i,sites].sum(),
                        gap_major[sites].sum(),shared,mcalled,ls,rs,lo-first[i],last[i]-hi))
    return out


def examples(folder, inventory, output):
    """Select reproducible excerpts for visual review, with a peer chosen on flanks."""
    with inventory.open() as f:
        rows=[{k:(v if k in ('locus','specimen','allele') else int(v)) for k,v in r.items()}
              for r in csv.DictReader(f,delimiter='\t')]
    from read_tracts import focused
    rng=random.Random(8574)
    subsets={
        'internal': [r for r in rows if focused(r)],
        'borderline': [r for r in rows if r['rare_calls']==4 and min(r['left20_called'],r['right20_called'])>=15],
        'near_gap_or_end': [r for r in rows if min(r['left20_called'],r['right20_called'])<5],
        'both_copies': [r for r in rows if r['mate_identical']==r['rare_calls']],
    }
    picks=[(label,r) for label,group in subsets.items() for r in rng.sample(group,4)]
    with output.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('selection locus specimen allele start end row tip left20 interval right20'.split())
        for ix,(label,r) in enumerate(picks):
            path=folder/(r['locus']+'.fasta.gz')
            ids,m=records(gzip.decompress(path.read_bytes()))
            i=ids.index(r['specimen']+'_'+r['allele'])
            lo,hi=r['start']-1,r['end']
            windows=[(label,lo,hi)]
            if ix<4:
                bad=[(a['start']-1,a['end']) for a in rows if
                     (a['locus'],a['specimen'],a['allele'])==(r['locus'],r['specimen'],r['allele'])]
                for j in sorted(range(20,m.shape[1]-34),key=lambda j:abs(j-lo)):
                    if all(j+34<=u or v<=j-20 for u,v in bad) and set(m[i,j-20:j+34].tobytes())<=set(b'ACGT'):
                        windows.append(('unflagged',j,j+14))
                        break
            for category,l,h in windows:
                fl=np.r_[max(0,l-20):l,h:min(m.shape[1],h+20)]
                v=m[:,fl].view('u1')
                usable=np.isin(v,DNA)&np.isin(v[i],DNA)
                agree=((v==v[i]) & usable).sum(axis=1)
                score=agree-2*(usable.sum(axis=1)-agree)
                for j,key in enumerate(ids):
                    if key.split('_')[0]==r['specimen'] or not key.endswith(('_seq1','_seq2')):
                        score[j]=-1000
                for role,j in [('focal',i),('other_copy',i^1),('flank_peer',int(score.argmax()))]:
                    w.writerow([category,r['locus'],r['specimen'],r['allele'],l+1,h,role,ids[j],
                                m[j,max(0,l-20):l].tobytes().decode(),m[j,l:h].tobytes().decode(),
                                m[j,h:h+20].tobytes().decode()])


def nearby_copies(folder, inventory, output):
    """For focused flags, compare exact local repeats in the affected and partner alleles."""
    from read_tracts import focused
    with inventory.open() as f:
        rows=[{k:(v if k in ('locus','specimen','allele') else int(v)) for k,v in r.items()}
              for r in csv.DictReader(f,delimiter='\t')]
    selected=[r for r in rows if focused(r)]
    with output.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('locus specimen allele start end focal_word focal_repeat mate_word mate_repeat'.split())
        previous=None
        for r in selected:
            if previous!=r['locus']:
                previous=r['locus']
                names,m=records(gzip.decompress((folder/(previous+'.fasta.gz')).read_bytes()))
            i=names.index(r['specimen']+'_'+r['allele'])
            lo,hi=r['start']-1,r['end']
            fields=[]
            for seq in (m[i],m[i^1]):
                word=seq[lo:hi].tobytes().replace(b'-',b'')
                flag='uncallable'
                if len(word)>=10 and set(word)<=set(b'ACGT'):
                    left=seq[max(0,lo-50):lo].tobytes().replace(b'-',b'')
                    right=seq[hi:hi+50].tobytes().replace(b'-',b'')
                    hits=[label for label,flank in [('left',left),('right',right)] if word in flank]
                    flag=','.join(hits) or 'none'
                fields.extend((word.decode() or '.',flag))
            w.writerow([previous,r['specimen'],r['allele'],lo+1,hi,*fields])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('alignments',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--threads',type=int,default=3)
    p.add_argument('--examples',type=Path,help='Write a reproducible selection of alignment excerpts')
    p.add_argument('--focused',type=Path,help='Check for nearby copies of the focused tracts')
    a=p.parse_args()
    files=sorted(a.alignments.glob('L*.fasta.gz'),key=lambda f:int(f.name[1:].split('.')[0]))
    if not files:
        p.error('No locus alignments found')
    with a.output.open('w') as f, ThreadPoolExecutor(max_workers=a.threads) as pool:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow('locus specimen allele start end rare_calls private_calls gap_majority_calls mate_identical mate_callable left20_called right20_called from_first_called to_last_called'.split())
        for n,rows in enumerate(pool.map(scan,files),1):
            out.writerows(rows)
            if n%25==0 or n==len(files):
                f.flush()
                print(n,'of',len(files),'loci scanned',flush=True)
    if a.examples:
        examples(a.alignments,a.output,a.examples)
    if a.focused:
        nearby_copies(a.alignments,a.output,a.focused)
