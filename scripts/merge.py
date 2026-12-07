"""Merge the two original aligned batches and project GSM24116 from CadesCove."""
import argparse
import csv
import gzip
import hashlib
import subprocess
import tarfile
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from profiles import records, consensus


DNA = np.frombuffer(b'ACGT', dtype='S1')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sequence_id(header):
    specimen, _, rest = header.partition('_')
    allele = rest.rsplit('_', 1)[-1]
    if allele not in ('seq1', 'seq2'):
        raise ValueError(header)
    return specimen + '_' + allele


def project(names, matrix, source, work):
    """Align consensus profiles, then check shared alleles in the resulting coordinates."""
    other, cm = records(source)
    focal = cm[other.index('GSM24116')]
    shared = sorted(set(names) & set(other))
    if not shared:
        raise ValueError('No common alleles with CadesCove')
    a = matrix[[names.index(k) for k in shared]]
    b = cm[[other.index(k) for k in shared]]
    profiles = b'>merged\n'+consensus(a)+b'\n>cades\n'+consensus(b)+b'\n'
    aln = subprocess.check_output(['mafft','--quiet','--nuc','--globalpair','--maxiterate','1000','-'],
                                  input=profiles, cwd=work)
    labels, cols = records(aln)
    assert labels == ['merged','cades']
    left, right = cols[0] != b'-', cols[1] != b'-'
    assert left.sum() == matrix.shape[1] and right.sum() == cm.shape[1]
    # Shared unambiguous base calls verify locus identity, orientation and coordinates.
    ix, iy = np.cumsum(left)-1, np.cumsum(right)-1
    both = left & right
    aa, bb = a[:, ix[both]], b[:, iy[both]]
    valid = np.isin(aa, DNA) & np.isin(bb, DNA)
    concordance = (aa[valid] == bb[valid]).mean() if valid.any() else 0
    if concordance < .95:
        raise ValueError(f'CadesCove shared-allele concordance {concordance:.4f}')
    row = np.full(len(left), b'-', dtype='S1')
    row[right] = focal
    # Only new columns with an observed GSM24116 nucleotide need to be inserted.
    keep = left | ~np.isin(row,[b'-',b'N',b'?'])
    merged = np.full((len(names), keep.sum()), b'-',dtype='S1')
    merged[:,left[keep]] = matrix
    assert row[keep].tobytes().translate(None,b'N-?') == focal.tobytes().translate(None,b'N-?')
    return merged, row[keep], concordance, int(valid.sum())


def merge(job):
    locus, pair, cades = job
    paths = [args.source / batch / 'TrimmedAlignments' / (pair[batch]+'.fasta') for batch in ('T582','T613')]
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        data = subprocess.check_output(['mafft-profile', *paths], cwd=work, stderr=subprocess.DEVNULL)
        original, matrix = records(data)
        names = list(map(sequence_id, original))
        assert len(set(names)) == len(names)
        # Every input record, including all-missing alleles, must survive the profile merge.
        start = 0
        hashes = []
        for path in paths:
            raw = path.read_bytes()
            hashes.append(digest(raw))
            ids, seq = records(raw)
            assert ids == original[start:start+len(ids)]
            for old,new in zip(seq,matrix[start:start+len(ids)]):
                assert old.tobytes().replace(b'-',b'') == new.tobytes().replace(b'-',b'')
            start += len(ids)
        assert start == len(names)
        matrix, focal, agreement, comparable = project(names, matrix, cades, work)
        focal_bases = len(focal.tobytes().translate(None,b'-N?'))
        fasta = bytearray()
        for name, row in zip(names,matrix):
            fasta.extend(b'>'+name.encode()+b'\n'+row.tobytes()+b'\n')
        if focal_bases:
            fasta.extend(b'>GSM24116\n'+focal.tobytes()+b'\n')
        dest=args.output/'alignments'/(locus+'.fasta.gz')
        dest.write_bytes(gzip.compress(bytes(fasta),compresslevel=6,mtime=0))
        metadata = (locus, pair['T582'],pair['T613'],*hashes,len(names),focal_bases,matrix.shape[1],
                    comparable,round(agreement,6),digest(fasta))
        return metadata, dict(zip(names, original))


p=argparse.ArgumentParser(description=__doc__)
p.add_argument('source',type=Path)
p.add_argument('matches',type=Path)
p.add_argument('cades',type=Path)
p.add_argument('output',type=Path)
p.add_argument('--threads',type=int,default=4)
p.add_argument('--loci',nargs='+',help='Optional locus IDs for a subset run in a separate output directory')
args=p.parse_args()
args.source=args.source.resolve()
(args.output/'alignments').mkdir(exist_ok=True,parents=True)
groups=defaultdict(list)
for r in csv.DictReader(args.matches.open(),delimiter='\t'):
    if r['group'].isdigit():
        groups['L'+r['group']].append(r)
with tarfile.open(args.cades) as archive:
    jobs=[]
    for locus,candidates in groups.items():
        if args.loci and locus not in args.loci:
            continue
        pair=max(candidates,key=lambda r: float(r['bits'] or 0))
        if pair['strand']!='+':
            raise ValueError(f'{locus} requires orientation review')
        jobs.append((locus,pair,archive.extractfile(locus+'.fasta').read()))
headers={}
with (args.output/'loci.tsv').open('w') as f, ThreadPoolExecutor(max_workers=args.threads) as pool:
    out=csv.writer(f,delimiter='\t',lineterminator='\n')
    out.writerow('locus T582 T613 sha256_T582 sha256_T613 batch_allele_records GSM24116_called alignment_columns shared_base_comparisons shared_agreement fasta_sha256'.split())
    for i,(row,labels) in enumerate(pool.map(merge,jobs),1):
        for key,value in labels.items():
            if key in headers and headers[key]!=value:
                raise ValueError('Inconsistent source label '+key)
            headers[key]=value
        out.writerow(row)
        f.flush()
        if i%25==0 or i==len(jobs):
            print('Merged',i,'of',len(jobs),flush=True)
with (args.output/'sequence-ids.tsv').open('w') as f:
    out=csv.writer(f,delimiter='\t',lineterminator='\n')
    out.writerow(['tip','specimen','source_header'])
    for key,source in sorted(headers.items()):
        out.writerow([key,key.split('_')[0],source])
    out.writerow(['GSM24116','GSM24116','GSM24116'])
