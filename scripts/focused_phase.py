"""Link the read-supported pilot sequences to independent flanking differences."""
import argparse,csv,subprocess,tempfile
from pathlib import Path
from collections import Counter,defaultdict
from read_tracts import between,rev,fasta

def run(alignments,evidence,sample,reads,output):
    groups=defaultdict(list)
    for r in csv.DictReader(evidence.open(),delimiter='\t'):
        if r['target']=='flag' and r['specimen']==sample and r['locus'] in ('L85','L220'):
            pad='12' if sample=='I31923' else '0'
            if r['anchor_pad']==pad:groups[r['locus']].append(r)
    assays={}
    seeds=set()
    for L,rows in groups.items():
        r=rows[0]; p=fasta(alignments/(L+'.fasta.gz'))
        seqs=[p[sample+'_seq'+n] for n in '12']
        left=r['left_anchors'].split(',');right=r['right_anchors'].split(',')
        core=int(r['start'])-1,int(r['end'])
        marks=[set(),set()]
        for j in range(max(9,core[0]-550),min(len(seqs[0])-9,core[1]+550)):
            if not (j+9<core[0] or j-9>=core[1]):continue
            if seqs[0][j]==seqs[1][j] or {seqs[0][j],seqs[1][j]}-set('ACGT'):continue
            for h in (0,1):
                s=seqs[h][j-9:j+10]
                if set(s)-set('ACGT') or s in seqs[1-h].replace('-','') or rev(s) in seqs[1-h].replace('-',''):continue
                # Require corroboration of the marker context in another specimen.
                if not any(other[j-9:j+10]==s for key,other in p.items() if not key.startswith(sample+'_')):continue
                marks[h].add(s);marks[h].add(rev(s))
        seeds.update(left);seeds.update(rev(x) for x in right)
        assays[L]=(left,right,marks,max(len(r['seq1_between']),len(r['seq2_between']))+30)
    counts=Counter();offsets=defaultdict(set)
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)/'words';w.write_text('\n'.join(sorted(seeds))+'\n')
        p1=subprocess.Popen(['paste',*reads],stdout=subprocess.PIPE)
        p2=subprocess.Popen(['paste','-','-','-','-'],stdin=p1.stdout,stdout=subprocess.PIPE);p1.stdout.close()
        p3=subprocess.Popen(['rg','--no-config','-F','-f',w],stdin=p2.stdout,stdout=subprocess.PIPE,text=True);p2.stdout.close()
        for row in p3.stdout:
            h,k,s,t,_,_,q,v=row.rstrip('\n').split('\t')
            assert h.split()[0].removesuffix('/1')==k.split()[0].removesuffix('/2')
            for L,(left,right,marks,maxlen) in assays.items():
                got=set();positions=set()
                for seq,qual in ((s,q),(t,v)):
                    for strand,(oriented,oq) in enumerate(((seq,qual),(rev(seq),qual[::-1]))):
                        hit=between(oriented,oq,left,right,maxlen)
                        if hit:
                            got.add(hit[0]);positions.add((strand,hit[1]))
                if len(got)!=1:continue
                linked=[]
                for h,ms in enumerate(marks):
                    if any((j:=seq.find(m))>=0 and min(qual[j:j+len(m)])>='5'
                           for seq,qual in ((s,q),(t,v)) for m in ms):
                        linked.append(str(h+1))
                key=(sample,L,got.pop(),'+'.join(linked) or 'none')
                counts[key]+=1;offsets[key].update(positions)
        if p3.wait() not in (0,1) or p2.wait() or p1.wait():raise RuntimeError('FASTQ pipeline failed')
    with output.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('specimen locus between linked_allele fragments strand_offsets'.split())
        for key,n in sorted(counts.items()):w.writerow([*key,n,len(offsets[key])])
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('alignments','evidence'):a.add_argument(k,type=Path)
    a.add_argument('sample');a.add_argument('output',type=Path);a.add_argument('reads',type=Path,nargs=2)
    x=a.parse_args()
    run(x.alignments,x.evidence,x.sample,x.reads,x.output)
