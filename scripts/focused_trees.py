"""Prepare and fit two diagnostic allele trees using the completed pilot read evidence."""
import argparse,csv,gzip,hashlib,subprocess
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
from profiles import records

DNA=np.frombuffer(b'ACGT',dtype='S1')


def run(locus):
    name,orig=records(gzip.decompress((args.original/(locus+'.fasta.gz')).read_bytes()))
    names,img=records(gzip.decompress((args.realigned/(locus+'.fasta.gz')).read_bytes()))
    assert name==names
    out=args.output/locus;out.mkdir(exist_ok=True,parents=True)
    masked=img.copy();repaired=img.copy()
    focals=['I30899'] if locus=='L85' else ['I30899','I31923']
    subjects={v+'_'+h for v in focals for h in ('seq1','seq2')}
    exclude=np.zeros(img.shape[1],dtype=bool)
    edits=[]
    for sample in focals:
        ev=next(x for x in evidence if x['specimen']==sample and x['locus']==locus and x['target']=='flag' and x['anchor_pad']=='0')
        # I31923's intact partner is supported. Mask the contradicted extra copy only.
        for h in (['seq1'] if sample=='I31923' else ['seq1','seq2']):
            tip=sample+'_'+h;i=names.index(tip)
            old=orig[i];new=img[i]; oi=np.flatnonzero(old!=b'-'); ni=np.flatnonzero(new!=b'-')
            if sample=='I31923':
                a,b=int(ev['start'])-1,int(ev['end'])
                cols=ni[(oi>=a)&(oi<b)]
                masked[i,cols]=b'N';repaired[i,cols]=b'N'
                lo,hi=int(cols[0]),int(cols[-1])+1
                edit='mask_unphased_duplicate'
            else:
                a=int(ev['left_anchor_start'])-1+12;b=int(ev['right_anchor_start'])-1
                lo=int(ni[oi<a][-1])+1;hi=int(ni[oi>=b][0])
                observed=ev['observed_between'].encode()
                # Place the observed word in the existing columns as in other AHE alleles.
                words=Counter(y[lo:hi].tobytes() for k,y in zip(names,img)
                              if not k.startswith(sample+'_') and y[lo:hi].tobytes().replace(b'-',b'')==observed)
                template=words.most_common(1)[0][0]
                assert template.replace(b'-',b'')==observed and len(template)==hi-lo
                different=np.flatnonzero(new[lo:hi]!=np.frombuffer(template,'S1'))
                assert len(different)>0
                k,m=int(different[0]),int(different[-1])+1
                lo,hi=lo+k,lo+m;template=template[k:m]
                masked[i,lo:hi]=b'N'
                if locus=='L220' and h=='seq1':
                    assert phase.get((sample,locus,ev['observed_between'],'1'),0)>=4
                    repaired[i,lo:hi]=np.frombuffer(template,'S1')
                    edit='read_linked_replacement'
                else:
                    repaired[i,lo:hi]=b'N';edit='mask_phase_unresolved'
            exclude[max(0,lo-30):hi+30]=True
            edits.append([tip,lo+1,hi,edit,new[lo:hi].tobytes().decode(),masked[i,lo:hi].tobytes().decode(),repaired[i,lo:hi].tobytes().decode()])
    # One reference per published nuclear group, plus nearby alleles chosen outside test regions.
    called=np.isin(img,DNA)
    core=(called.sum(axis=0)>=len(names)*.5)&~exclude
    coverage=called[:,core].mean(axis=1)
    eligible=[i for i,k in enumerate(names) if k not in subjects and k.split('_')[0] in meta and coverage[i]>=.8]
    buckets=defaultdict(list)
    for i in eligible:buckets[meta[names[i].split('_')[0]]].append(i)
    ordered=sorted([min(b,key=lambda i:hashlib.sha256((locus+names[i]).encode()).digest()) for b in buckets.values()],key=lambda i:names[i])
    for tip in sorted(subjects):
        i=names.index(tip);both=called[:,core]&called[i,core];overlap=both.sum(axis=1)
        d=((img[:,core]!=img[i,core])&both).sum(axis=1)/np.maximum(1,overlap)
        distinct=set();samples=set()
        for j in sorted(eligible,key=lambda j:(d[j],-overlap[j],names[j])):
            if overlap[j]<.7*core.sum():continue
            seq=img[j,core].tobytes();s=names[j].split('_')[0]
            if seq in distinct or s in samples:continue
            ordered.append(j);distinct.add(seq);samples.add(s)
            if len(distinct)==12:break
    indices=[names.index(k) for k in sorted(subjects)]
    seen=set()
    for j in ordered:
        if img[j].tobytes() not in seen:
            seen.add(img[j].tobytes());indices.append(j)
    assert len(indices)==len(set(indices))
    with (out/'edits.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('tip start end action original masked repaired'.split());w.writerows(edits)
    with (out/'panel.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['tip','published_group','role'])
        for i in indices:w.writerow([names[i],meta[names[i].split('_')[0]],'focal' if names[i] in subjects else 'reference'])
    unique={}
    for label,array in [('original',img),('masked',masked),('repaired',repaired)]:
        raw=b''.join(b'>'+names[i].encode()+b'\n'+array[i].tobytes()+b'\n' for i in indices)
        (out/(label+'.fa')).write_bytes(raw);unique[label]=hashlib.sha256(raw).hexdigest()
    print(locus,len(indices),'tips prepared',flush=True)
    def iq(label,extra):
        cmd=[str(args.iqtree),'-s',str(out/(label+'.fa')),'-m','HKY+G4','-T','2','--seed','8574','--prefix',str(out/label),*extra]
        with (out/(label+'.stdout')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    # Start each treatment from the same neighbor-joining topology.
    subprocess.run(['Rscript','-e',
        'suppressPackageStartupMessages(library(ape)); a<-read.dna("original.fa",format="fasta");'
        'tr<-nj(dist.dna(a,model="raw",pairwise.deletion=TRUE));'
        'tr$edge.length<-pmax(tr$edge.length,1e-7);write.tree(tr,"start.nwk")'],cwd=out,check=True)
    done={}
    for label,sig in unique.items():
        dest=out/(label+'.treefile')
        if sig in done:
            dest.write_bytes(done[sig].read_bytes());continue
        iq(label,['-t',str(out/'start.nwk'),'--alrt','1000'])
        done[sig]=dest
        print(locus,label,'finished',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['original','realigned','metadata','evidence','phase','iqtree','output']:p.add_argument(k,type=Path)
    args=p.parse_args()
    meta={r[1]:r[4] for r in list(load_workbook(args.metadata,read_only=True,data_only=True).active.values)[1:]
          if r[1] and r[4] not in (None,'?') and r[-1] not in ('FAILED','ISOLATE','REMOVE')}
    evidence=list(csv.DictReader(args.evidence.open(),delimiter='\t'))
    phase={(r['specimen'],r['locus'],r['between'],r['linked_allele']):int(r['fragments']) for r in csv.DictReader(args.phase.open(),delimiter='\t')}
    with ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(run,['L85','L220']))
