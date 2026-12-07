"""Merge the two original AHE alignment batches and drop excluded specimens."""
import argparse
import csv
import gzip
import hashlib
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from profiles import records, consensus


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sequence_id(header):
    specimen, _, rest = header.partition('_')
    allele = rest.rsplit('_', 1)[-1]
    if allele not in ('seq1', 'seq2'):
        raise ValueError(header)
    return specimen + '_' + allele


def join_l151(left, right):
    """Anchor the unique exact overlap between T582 L109 and T613 L129."""
    overlap = 127
    a, b = consensus(left), consensus(right)
    anchor = a[-overlap:]
    if (len(anchor) != overlap or set(anchor) - set(b'ACGT')
            or anchor != b[:overlap] or a.count(anchor) != 1 or b.count(anchor) != 1):
        raise ValueError('L151 source profiles do not have the expected unique overlap')
    return np.vstack((
        np.pad(left, ((0, 0), (0, len(b) - overlap)), constant_values=b'-'),
        np.pad(right, ((0, 0), (len(a) - overlap, 0)), constant_values=b'-'),
    ))


def merge(job):
    locus, pair = job
    batches = ('T582', 'T613')
    paths = [args.source / batch / 'TrimmedAlignments' / (pair[batch]+'.fasta') for batch in batches]
    raw = [path.read_bytes() for path in paths]
    sources = [records(data) for data in raw]
    if locus == 'L151':
        expected = ('T582_PyronDesmog810_L109', 'T613_Pyron_Desmognathus_L129')
        if tuple(pair[batch] for batch in batches) != expected:
            raise ValueError('Unexpected source pair for the L151 overlap')
        return write_merge(locus, pair, raw, sources,
                           sources[0][0] + sources[1][0],
                           join_l151(sources[0][1], sources[1][1]), 'exact_overlap')
    with tempfile.TemporaryDirectory() as td:
        work = Path(td)
        data = subprocess.check_output(['mafft-profile', *paths], cwd=work, stderr=subprocess.DEVNULL)
        original, matrix = records(data)
    return write_merge(locus, pair, raw, sources, original, matrix, 'mafft_profile')


def write_merge(locus, pair, raw, sources, original, matrix, method):
    names = list(map(sequence_id, original))
    if len(set(names)) != len(names):
        raise ValueError(f'{locus} has duplicate allele IDs')
    start = 0
    for ids, source in sources:
        end = start + len(ids)
        if ids != original[start:end]:
            raise ValueError(f'{locus} changed source allele IDs or order')
        for old, new in zip(source, matrix[start:end]):
            if old.tobytes().replace(b'-', b'') != new.tobytes().replace(b'-', b''):
                raise ValueError(f'{locus} changed an ungapped allele')
        start = end
    if start != len(names):
        raise ValueError(f'{locus} changed the number of records')
    # Drop excluded specimens after the merge, then any columns left with only gaps.
    keep = np.array([name.split('_')[0] not in excluded for name in names])
    if len(names) - keep.sum() != 2 * len(excluded):
        raise ValueError(f'{locus} does not have two allele records for every excluded specimen')
    names = [name for name, k in zip(names, keep) if k]
    original = [header for header, k in zip(original, keep) if k]
    matrix = matrix[keep]
    filled = (matrix != b'-').any(axis=0)
    matrix = matrix[:, filled]
    fasta = b''.join(b'>' + name.encode() + b'\n' + row.tobytes() + b'\n'
                     for name, row in zip(names, matrix))
    dest = args.output / 'alignments' / (locus + '.fasta.gz')
    dest.write_bytes(gzip.compress(fasta, compresslevel=6, mtime=0))
    metadata = (locus, pair['T582'], pair['T613'], *(digest(data) for data in raw),
                len(names), matrix.shape[1], int((~filled).sum()), method, digest(fasta))
    return metadata, dict(zip(names, original))


p=argparse.ArgumentParser(description=__doc__)
p.add_argument('source',type=Path)
p.add_argument('matches',type=Path)
p.add_argument('output',type=Path)
p.add_argument('--exclude',type=Path,help='TSV with a specimen column of specimens to drop')
p.add_argument('--threads',type=int,default=4)
p.add_argument('--loci',nargs='+',help='Optional locus IDs for a subset run in a separate output directory')
args=p.parse_args()
args.source=args.source.resolve()
excluded=set()
if args.exclude:
    excluded={r['specimen'] for r in csv.DictReader(args.exclude.open(),delimiter='\t')}
(args.output/'alignments').mkdir(parents=True)
groups=defaultdict(list)
for r in csv.DictReader(args.matches.open(),delimiter='\t'):
    if r['group'].isdigit():
        groups['L'+r['group']].append(r)
jobs=[]
for locus,candidates in groups.items():
    if args.loci and locus not in args.loci:
        continue
    pair=max(candidates,key=lambda r: float(r['bits'] or 0))
    if pair['strand']!='+':
        raise ValueError(f'{locus} requires orientation review')
    jobs.append((locus, pair))
headers={}
with (args.output/'loci.tsv').open('w') as f, ThreadPoolExecutor(max_workers=args.threads) as pool:
    out=csv.writer(f,delimiter='\t',lineterminator='\n')
    out.writerow('locus T582 T613 sha256_T582 sha256_T613 allele_records alignment_columns dropped_gap_columns join_method fasta_sha256'.split())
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
