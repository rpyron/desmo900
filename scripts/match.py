"""Compare batch consensus sequences and report candidates in the supplied key."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile
from profiles import records, consensus

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('source', type=Path)
p.add_argument('output', type=Path)
args = p.parse_args()
with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    for batch in ('T582', 'T613'):
        with (work / batch).open('wb') as out:
            for f in sorted((args.source / batch / 'TrimmedAlignments').glob('*.fasta')):
                names, matrix = records(f.read_bytes())
                out.write(b'>' + f.stem.encode() + b'\n' + consensus(matrix) + b'\n')
    results = subprocess.check_output(['blastn', '-query', work/'T582', '-subject', work/'T613',
        '-dust', 'no', '-evalue', '1e-20', '-outfmt',
        '6 qseqid sseqid pident length qlen slen qstart qend sstart send bitscore']).decode()
hits = {}
for row in csv.reader(results.splitlines(), delimiter='\t'):
    a,b,ident,length,ql,sl,qs,qe,ss,se,score = row
    key = a,b
    if key not in hits or float(score) > hits[key][0]:
        hits[key] = float(score), round(float(ident),2), round((int(qe)-int(qs)+1)/int(ql),3), round((abs(int(se)-int(ss))+1)/int(sl),3), ('+' if int(se)>int(ss) else '-')
with args.output.open('w') as f:
    out = csv.writer(f, delimiter='\t', lineterminator='\n')
    out.writerow(['group','T582','T613','bits','identity_pct','T582_coverage','T613_coverage','strand'])
    groups = list(csv.reader((args.source/'desmo900_loci.csv').open()))[1:]
    known=set()
    for group,*stems in groups:
        for a in (s for s in stems if s.startswith('T582')):
            for b in (s for s in stems if s.startswith('T613')):
                known.add((a,b))
                out.writerow([group,a,b,*hits.get((a,b),('','',0,0,''))])
    for (a,b),h in sorted(hits.items()):
        if (a,b) not in known and h[1]>=90 and min(h[2:4])>=0.7:
            out.writerow(['outside_key',a,b,*h])
