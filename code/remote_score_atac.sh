#!/bin/bash
# DNA route two: six ATAC-seq runs of PRJDB41032 (RNA run DRR991591 = KRAS G12C tumor). Per run and pooled:
# published MC38 panel (mutant sites / covered sites) and mutant/total reads at the seven driver positions.
cd /srv/c290
for r in $(cat sel/atac_runs.txt); do cat counts_atac/$r.meta; done | cut -c1-80
SITES="Kras:34:T Kras:37:C Trp53:725:T Trp53:734:T Trp53:508:T Trp53:533:C Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts_atac sel/atac_runs.txt out/sites7_atac.tsv $SITES
python3 -u -c '
import csv, collections, sys
sys.path.insert(0, "/srv/c290/code")
from pathlib import Path
from score_runs import load_panel, genotype
bad=set(l.strip() for l in open("/srv/c290/panels/mut_in_ref.txt") if l.strip())
panel=load_panel(Path("/srv/c290/panels/mc38_kmers.tsv"), bad)
pooled={}
for run in [l.strip() for l in open("/srv/c290/sel/atac_runs.txt")]:
    c={}
    for line in open("/srv/c290/counts_atac/%s.tsv" % run):
        n,k=line.rstrip("\n").split("\t"); c[k]=c.get(k,0)+int(n); pooled[k]=pooled.get(k,0)+int(n)
    a,m=genotype(panel,c); print(run,"published MC38 panel: mutant sites",m,"of covered",a)
a,m=genotype(panel,pooled); print("POOLED six runs, published MC38 panel: mutant sites",m,"of covered",a)
tot=collections.defaultdict(lambda:[0,0])
for r in csv.DictReader(open("/srv/c290/out/sites7_atac.tsv"),delimiter="\t"):
    k="%s c.%s>%s"%(r["gene"],r["cds_pos"],r["alt"]); tot[k][0]+=int(r["mut"]); tot[k][1]+=int(r["mut"])+int(r["ref"])
    print(r["run"],k,"mutant reads",r["mut"],"of",int(r["mut"])+int(r["ref"]))
print("POOLED six runs:")
for k,v in tot.items(): print("  ",k,"mutant reads",v[0],"of",v[1])
'
echo ATAC_SCORED
