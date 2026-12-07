"""Map axolotl proteins onto merged Desmognathus AHE alignments."""
import argparse
import csv
import gzip
import hashlib
import itertools
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from profiles import records, consensus

CODE = dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
COMP = str.maketrans('ACGT','TGCA')
DNA = np.frombuffer(b'ACGT',dtype='S1')


def representative(path):
    names, mat = records(gzip.decompress(path.read_bytes()))
    # A real allele with good coverage and close agreement to common bases.
    mask = np.isin(mat,DNA)
    core = mask.sum(axis=0) >= .25*mask.sum(axis=0).max()
    ref = np.frombuffer(consensus(mat),dtype='S1')
    score = ((mat[:,core]==ref[core]).sum(axis=1) -
             (mask[:,core] & (mat[:,core]!=ref[core])).sum(axis=1))
    if 'GSM24116' in names:
        score[names.index('GSM24116')] = -len(ref)
    i = score.argmax()
    seq = mat[i].tobytes().decode()
    columns = [j for j,b in enumerate(seq,1) if b!='-']
    locus = path.name.split('.')[0]
    return locus,(names[i],seq.replace('-',''),columns,len(seq))


def parse_alignment(v, query, protein):
    """Walk Exonerate's strand-aware interbase coordinates in translation order."""
    qpos, pos, strand = int(v[2]),int(v[6]),v[8]
    direction = 1 if strand=='+' else -1
    exon, intron, codons, issues = [],[],[],set()
    exons, introns = [],[]
    for op,aa,nt in zip(v[10::3],map(int,v[11::3]),map(int,v[12::3])):
        bases = list(range(pos,pos+nt)) if direction==1 else list(range(pos-1,pos-nt-1,-1))
        if op in ('5','I','3'):
            if exon:
                exons.append(exon)
                exon=[]
            intron.extend(bases)
        else:
            if intron:
                introns.append(intron)
                intron=[]
            exon.extend(bases)
        if op=='M':
            assert nt == aa*3
            triples=[tuple(bases[i:i+3]) for i in range(0,nt,3)]
            dna=[''.join(query[j] for j in t) for t in triples]
            pep=''.join(CODE.get(s if direction==1 else s.translate(COMP),'X') for s in dna)
            exact = sum(a==b for a,b in zip(pep,protein[qpos:qpos+aa]))
            if '*' in pep:
                issues.add('stop_in_model')
            if aa>=20 and exact/aa>=.60:
                codons.extend(t for t,p in zip(triples,pep) if p not in 'X*')
        if op=='F':
            issues.add('frameshift_in_model')
        qpos+=aa
        pos+=direction*nt
    assert (qpos,pos)==(int(v[3]),int(v[7]))
    if exon:
        exons.append(exon)
    if intron:
        introns.append(intron)
    return strand,exons,introns,codons,issues


def annotate(locus):
    rep,query,columns,width = queries[locus]
    prefix=[locus,rep,width]
    if not hits[locus]:
        return prefix+['','','','','','',0,0,'no_hit'],[],[]
    best = min(hits[locus],key=lambda r:(-float(r[5]),r[1]))
    _,acc,identity,evalue,frame,bits = best
    protein = proteins[acc]
    hit = [acc,titles[acc],identity,evalue,bits]
    qf = args.work/(locus+'.fna')
    pf = args.work/(locus+'.faa')
    qf.write_text(f'>{locus}\n{query}\n')
    pf.write_text(f'>{acc}\n{protein}\n')
    res = subprocess.check_output(['exonerate','--model','protein2genome','--bestn','1',
            '--showalignment','no','--showsugar','no','--showvulgar','yes',pf,qf],text=True)
    (args.work/(locus+'.vulgar')).write_text(res)
    models = [s.split() for s in res.splitlines() if s.startswith('vulgar:')]
    if len(models)!=1:
        return prefix+hit+['',0,0,'no_unique_model'],[],[]
    strand,exons,introns,codons,issues = parse_alignment(models[0],query,protein)
    if strand!=('+' if int(frame)>0 else '-'):
        issues.add('strand_disagreement')
    if not codons:
        issues.add('no_supported_codons')
    status = ','.join(sorted(issues)) if issues else 'mapped'
    intervals=[]
    for kind,groups in [('coding_exon',exons),('intron',introns)]:
        for number,coords in enumerate(groups,1):
            lo,hi=min(coords),max(coords)
            motif, junction_note = '.', '.'
            if kind == 'intron':
                intron = query[lo:hi+1]
                if strand == '-':
                    intron = intron.translate(COMP)[::-1]
                motif = intron[:2] + '-' + intron[-2:]
                flags = []
                if motif not in ('GT-AG', 'GC-AG', 'AT-AC'):
                    flags.append('unusual_splice')
                if len(intron) <= 30:
                    flags.append('short_intron')
                junction_note = ','.join(flags) or 'typical_motif'
            intervals.append([locus,rep,acc,strand,kind,number,lo+1,hi+1,columns[lo],columns[hi],status,motif,junction_note])
    mapped=[[locus,strand,*[columns[j] for j in t]] for t in codons] if not issues else []
    return prefix+hit+[strand,len(exons),len(mapped),status],intervals,mapped


p=argparse.ArgumentParser(description=__doc__)
p.add_argument('alignments',type=Path)
p.add_argument('proteome',type=Path,help='Uncompressed NCBI GCF_040938575.1 protein FASTA')
p.add_argument('output',type=Path)
p.add_argument('work',type=Path)
p.add_argument('--threads',type=int,default=4)
args=p.parse_args()
assert hashlib.sha256(args.proteome.read_bytes()).hexdigest()=='c1a04af1d5e3c161b7717ba36f2e1fc90771dc35e9326c5b73ecb1276ef15123'
args.work.mkdir(exist_ok=True,parents=True)
args.output.mkdir(exist_ok=True,parents=True)
paths=sorted(args.alignments.glob('L*.fasta.gz'),key=lambda f:int(f.name[1:].split('.')[0]))
if not paths:
    p.error('No merged locus FASTAs in input folder')
with ThreadPoolExecutor(max_workers=args.threads) as pool:
    queries=dict(pool.map(representative,paths))
print('Prepared',len(queries),'representative alleles',flush=True)
q=args.work/'queries.fa'
with q.open('w') as f:
    for locus,(_,seq,_,_) in queries.items():
        f.write(f'>{locus}\n{seq}\n')
db=args.work/'axolotl'
subprocess.run(['makeblastdb','-in',args.proteome,'-dbtype','prot','-out',db],check=True,stdout=subprocess.DEVNULL)
results=args.work/'blastx.tsv'
subprocess.run(['blastx','-query',q,'-db',db,'-num_threads',str(args.threads),'-evalue','1e-5',
    '-max_target_seqs','8','-outfmt','6 qseqid sseqid pident evalue qframe bitscore','-out',results],check=True)
hits=defaultdict(list)
for r in csv.reader(results.open(),delimiter='\t'):
    hits[r[0]].append(r)
print('BLASTX matches for',len(hits),'loci',flush=True)
proteins,titles={},{}
for record in args.proteome.read_text().split('>')[1:]:
    header,*seq=record.splitlines()
    acc,_,title=header.partition(' ')
    proteins[acc]=''.join(seq)
    titles[acc]=title
with (args.output/'proteins.tsv').open('w') as summ,(args.output/'features.tsv').open('w') as feats,gzip.open(args.output/'codons.tsv.gz','wt') as cd,ThreadPoolExecutor(max_workers=args.threads) as pool:
    writers=[csv.writer(f,delimiter='\t',lineterminator='\n') for f in (summ,feats,cd)]
    writers[0].writerow('locus representative alignment_width accession protein blast_identity_pct blast_evalue blast_bits strand coding_exons supported_codons status'.split())
    writers[1].writerow('locus representative accession strand feature number allele_start allele_end alignment_start alignment_end status splice_motif junction_note'.split())
    writers[2].writerow('locus strand codon_position_1 codon_position_2 codon_position_3'.split())
    for i,(info,features,triplets) in enumerate(pool.map(annotate,queries),1):
        writers[0].writerow(info)
        writers[1].writerows(features)
        writers[2].writerows(triplets)
        if i%50==0 or i==len(queries):
            print('Annotated',i,'of',len(queries),flush=True)
