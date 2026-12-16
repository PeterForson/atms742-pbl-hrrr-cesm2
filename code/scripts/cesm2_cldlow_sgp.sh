#!/bin/bash
# Extract CESM2 daily low cloud (CAM CLDLOW, raw case ...historical.011 = CMIP6 r11i1p1f1)
# at the SGP column for 2000-2014. Run on Derecho:  bash ~/scripts/cesm2_cldlow_sgp.sh
module load nco
csv=/glade/collections/cmip/catalog/intake-esm-datastore/catalogs/campaign-cesm2-cmip6-timeseries.csv.gz
files=$(zcat $csv | grep "^historical" | grep ",CLDLOW," | grep "historical.011" | grep "day_1" | awk -F, '{print $8}' | grep -E "\.(200|201)[0-9]")
if [ -z "$files" ]; then echo "No daily CLDLOW for member 011 in the raw CESM2 catalog -- nothing to extract"; exit 0; fi
out=/glade/derecho/scratch/$USER/cesm2_sgp; mkdir -p $out
for f in $files; do
  echo "[$(date +%H:%M:%S)] $(basename $f)"
  ncks -O -d lat,36.607 -d lon,262.512 -v CLDLOW,time_bnds $f $out/tmp_$(basename $f) 2>/dev/null || \
  ncks -O -d lat,36.607 -d lon,262.512 -v CLDLOW $f $out/tmp_$(basename $f)
done
ncrcat -O $out/tmp_*CLDLOW*.nc $out/CLDLOW_day_CESM2_011_SGP.nc && rm $out/tmp_*CLDLOW*.nc
ncdump -h $out/CLDLOW_day_CESM2_011_SGP.nc | grep -E "currently|CLDLOW:units|CLDLOW:long_name"
echo done
