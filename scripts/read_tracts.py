"""Test assembled tracts with spanning read pairs from a specified specimen."""
import argparse
import csv
import gzip
import itertools
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

BASE = set('ACGT')


def fasta(path):
    with gzip.open(path,'rt') as f:
        return {r.split('\n',1)[0]:''.join(r.splitlines()[1:]) for r in f.read().split('>') if r}


def focused(r):
    return (r['rare_calls'] >= 6 and 10 <= r['end']-r['start']+1 <= 20 and
            r['gap_majority_calls']==0 and min(r['left20_called'],r['right20_called'])>=15 and
            r['mate_callable']>=r['rare_calls']-1 and r['mate_identical']<=1)


def target_spans(rows):
    targets=defaultdict(list)
    for r in rows:
        if focused(r):
            spans=targets[r['locus']]
            s,e=r['start']-1,r['end']
            if spans and s<spans[-1][1]:
                spans[-1]=(min(s,spans[-1][0]),max(e,spans[-1][1]))
            else:
                spans.append((s,e))
    return targets


def anchors(a,b,start,end):
    """Find nearby 12-base anchors, preferring sites identical in the two alleles."""
    def choose(positions):
        choices=[]
        for i in positions:
            if i<0 or i+12>len(a):
                continue
            words=a[i:i+12],b[i:i+12]
            if all(set(w)<=BASE and len(set(w))>=3 for w in words):
                choices.append((i,words))
                if words[0]==words[1]:
                    return choices[-1]
        return choices[0] if choices else None
    l=choose(range(start-12,start-43,-1))
    r=choose(range(end,end+31))
    if not l or not r:
        return None
    i,left=l
    j,right=r
    src=[seq[i+12:j].replace('-','') for seq in (a,b)]
    return i,j,left,right,src


def prepare(alignments, sample, reps, rows, ref, pad=0):
    assays={}
    loci=target_spans(sorted(rows,key=lambda r:(r['locus'],r['start'])))
    for p in sorted(alignments.glob('L*.fasta.gz')):
        L=p.name.split('.')[0]
        seqs=fasta(p)
        haps=[seqs[sample+'_seq'+k] for k in '12']
        uniq=set()
        for k,s in enumerate([*haps,seqs[reps[L]]]):
            s=s.replace('-','')
            if len(s)>=30 and s not in uniq:
                ref.write('>'+L+'|'+str(k)+'\n'+s+'\n')
                uniq.add(s)
        if L not in loci:
            continue
        a,b=haps
        # One ordinary two-allele control per locus, outside this specimen's flags.
        bad=[(r['start']-1,r['end']) for r in rows if r['locus']==L]
        mids=sorted(range(22,len(a)-35),key=lambda i:abs(i-len(a)//2))
        control=None
        for s in mids:
            e=s+12
            if any(lo-30<e and hi+30>s for lo,hi in bad):
                continue
            if (set(a[s-12:e+12]+b[s-12:e+12])<=BASE and
                a[s-12:s]==b[s-12:s] and a[e:e+12]==b[e:e+12] and
                len(set(a[s-12:s]))>=3 and len(set(a[e:e+12]))>=3):
                control=s,e
                break
        pairs=[('flag',s,e) for s,e in loci[L]]
        if control:
            pairs.append(('control',*control))
        for label,s,e in pairs:
            evidence=anchors(a,b,s-pad if label=="flag" else s,e+pad if label=="flag" else e)
            if evidence is None:
                raise ValueError('No suitable anchors for '+L)
            i,j,left,right,src=evidence
            # An error that reaches a flanking anchor can hide the true sequence.
            # Also allow the most frequent observed flank in the other AHE specimens.
            def panel_words(pos, own):
                words = Counter(v[pos:pos+12] for k,v in seqs.items()
                                if k.endswith(('_seq1','_seq2')) and not k.startswith(sample+'_'))
                valid = [(n,w) for w,n in words.items() if set(w)<=BASE and n>=5]
                return sorted(set(own) | ({max(valid)[1]} if valid else set()))
            assays[L,s,e]=(label,i,j,panel_words(i,left),panel_words(j,right),src)
    return assays


def map_targets(ref, targets, reads, work, mapper):
    # Retain primary reads assigned to any reference copy of the selected loci.
    pattern='^('+'|'.join(sorted(targets))+')[|]'
    out=work/'target-reads.sam'
    with (work/'minimap.log').open('w') as log, out.open('w') as f:
        proc=subprocess.Popen([mapper,'-ax','sr','--secondary=no','-t','6',ref,*reads],
                              stdout=subprocess.PIPE,stderr=log)
        proc2=subprocess.run(['awk','-v','p='+pattern,'$3 ~ p',],stdin=proc.stdout,stdout=f)
        proc.stdout.close()
        if proc.wait()!=0 or proc2.returncode!=0:
            raise RuntimeError('mapping or target selection failed')
    return out


def inspect(sam,assays):
    by_locus=defaultdict(list)
    for key,(label,i,j,left,right,src) in assays.items():
        by_locus[key[0]].append((key,set(left),set(right),max(map(len,src))+30))
    obs=defaultdict(lambda:defaultdict(set))
    starts=defaultdict(lambda:defaultdict(set))
    with sam.open() as f:
        for line in f:
            r=line.split('\t',11)
            name,flag,ref,seq,qual=r[0],int(r[1]),r[2],r[9],r[10]
            if flag & (0x100|0x800|4):
                continue
            for key,left,right,maxlen in by_locus[ref.split('|')[0]]:
                result=between(seq,qual,left,right,maxlen)
                if result:
                    word,offset=result
                    obs[key][name].add(word)
                    starts[key][word].add((bool(flag&16),offset))
    return obs,starts


def between(seq,qual,left,right,maxlen):
    calls=set()
    for u,v in itertools.product(left,right):
        i=seq.find(u)
        if i<0:
            continue
        j=seq.find(v,i+12)
        if j<0 or j-(i+12)>maxlen or min(qual[i:j+12])<'5':
            continue
        word=seq[i+12:j]
        if set(word)<=BASE:
            calls.add((word,i))
    return calls.pop() if len(calls)==1 else None


def rev(seq):
    return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def fastq_counts(reads,assays,work):
    # Independent of mapping: prefilter all FASTQ records with fixed-string anchors.
    words=work/'anchors.txt'
    seeds=defaultdict(list)
    for key,(_,_,_,left,right,src) in assays.items():
        for w in left:
            seeds[w].append((key,False))
        for w in right:
            seeds[rev(w)].append((key,True))
    words.write_text(''.join(w+'\n' for w in sorted(seeds)))
    obs=defaultdict(lambda:defaultdict(set))
    for path in reads:
        with path.open('rb') as source:
            unpack=None
            if path.suffix=='.gz':
                unpack=subprocess.Popen(['gzip','-dc'],stdin=source,stdout=subprocess.PIPE)
            pack=subprocess.Popen(['paste','-','-','-','-'],stdin=unpack.stdout if unpack else source,stdout=subprocess.PIPE)
            found=subprocess.Popen(['rg','--no-config','-F','-f',words],stdin=pack.stdout,stdout=subprocess.PIPE,text=True)
            pack.stdout.close()
            for row in found.stdout:
                name,seq,_,q=row.rstrip('\n').split('\t')
                name=name[1:].split()[0]
                if name.endswith(('/1','/2')):
                    name=name[:-2]
                candidates={v for w,items in seeds.items() if w in seq for v in items}
                for key,reverse in candidates:
                    _,_,_,left,right,src=assays[key]
                    hit=between(rev(seq) if reverse else seq, q[::-1] if reverse else q,
                                left,right,max(map(len,src))+30)
                    if hit:
                        obs[key][name].add(hit[0])
            if found.wait() not in (0,1) or pack.wait()!=0 or (unpack and unpack.wait()!=0):
                raise RuntimeError('FASTQ validation failed')
    return obs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('alignments',type=Path)
    p.add_argument('tracts',type=Path)
    p.add_argument('proteins',type=Path)
    p.add_argument('specimen')
    p.add_argument('output',type=Path)
    p.add_argument('reads',nargs=2,type=Path)
    p.add_argument('--mapper',default='minimap2')
    p.add_argument('--pad',type=int,default=0,help='Move flag anchors at least this many columns farther outward')
    a=p.parse_args()
    with a.tracts.open() as f:
        rows=[{k:(v if k in ('specimen','locus','allele') else int(v)) for k,v in r.items()}
              for r in csv.DictReader(f,delimiter='\t') if r['specimen']==a.specimen]
    reps={r['locus']:r['representative'] for r in csv.DictReader(a.proteins.open(),delimiter='\t')}
    with tempfile.TemporaryDirectory() as td:
        work=Path(td)
        ref=work/'panel.fa'
        with ref.open('w') as f:
            assays=prepare(a.alignments,a.specimen,reps,rows,f,a.pad)
        sam=map_targets(ref,{k[0] for k in assays},a.reads,work,a.mapper)
        obs,starts=inspect(sam,assays)
        print((work/'minimap.log').read_text().splitlines()[-1],flush=True)
        raw=fastq_counts(a.reads,assays,work)
    with a.output.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('specimen locus target start end left_anchor_start right_anchor_start left_anchors right_anchors seq1_between seq2_between observed_between fragments strand_offsets conflicting_fragments raw_fragments raw_conflicting_fragments'.split())
        for key,(label,i,j,left,right,src) in sorted(assays.items()):
            counts=Counter(next(iter(words)) for words in obs[key].values() if len(words)==1)
            conflicts=sum(len(words)>1 for words in obs[key].values())
            raw_counts=Counter(next(iter(ws)) for ws in raw[key].values() if len(ws)==1)
            for w0 in raw_counts:
                counts[w0]+=0
            raw_conflicts=sum(len(ws)>1 for ws in raw[key].values())
            for word,n in counts.most_common() or [('.',0)]:
                w.writerow([a.specimen,key[0],label,key[1]+1,key[2],i+1,j+1,
                            ','.join(sorted(set(left))),','.join(sorted(set(right))),*src,
                            word,n,len(starts[key][word]),conflicts,raw_counts[word],raw_conflicts])


if __name__=='__main__':
    main()
