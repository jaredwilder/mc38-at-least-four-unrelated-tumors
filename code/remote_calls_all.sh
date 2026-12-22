#!/bin/bash
# all 240 MC38 studies: read the named driver positions (now including the Kras G13R set) and call each study's tumor
cd /srv/c290
mkdir -p drv_b1
for r in $(cat sel/mc38_b1.txt); do
  [ -e drv_b1/$r.drvreads ] && continue
  if [ -e counts/$r.drvreads ]; then ln -sf /srv/c290/counts/$r.drvreads drv_b1/$r.drvreads
  elif [ -e counts_drv/$r.drvreads ]; then ln -sf /srv/c290/counts_drv/$r.drvreads drv_b1/$r.drvreads; fi
done
SITES="Kras:34:T Kras:37:C Trp53:725:T Trp53:734:T Trp53:508:T Trp53:533:C Trp53:788:T Apc:556:T Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv drv_b1 sel/mc38_b1.txt out/sites9_b1.tsv $SITES
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts sel/mc38_b2.txt out/sites9_b2.tsv $SITES
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts sel/mc38_b3.txt out/sites9_b3.tsv $SITES
python3 -u code/tumor_calls_all.py out/tumor_calls_240.csv out/studies_first80_fulldepth.csv:out/sites9_b1.tsv out/studies_81_160.csv:out/sites9_b2.tsv out/studies_161_240.csv:out/sites9_b3.tsv
sha256sum out/tumor_calls_240.csv
echo CALLS_DONE
