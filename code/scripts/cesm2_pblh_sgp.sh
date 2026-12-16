#!/bin/bash
module load nco
raw=/glade/campaign/collections/cmip/CMIP6/timeseries-cmip6/b.e21.BHIST.f09_g17.CMIP6-historical.011/atm/proc/tseries/day_1
out=/glade/derecho/scratch/$USER/cesm2_sgp; mkdir -p $out
for f in $raw/*.cam.h1.PBLH.20[01]*.nc; do
  echo "[$(date +%H:%M:%S)] $(basename $f)"
  ncks -O -d lat,36.607 -d lon,262.512 $f $out/tmp_$(basename $f)
done
ncrcat -O $out/tmp_*cam.h1.PBLH*.nc $out/PBLH_day_CESM2_011_SGP.nc && rm $out/tmp_*cam.h1.PBLH*.nc
ncdump -h $out/PBLH_day_CESM2_011_SGP.nc | grep -E "currently|lat =|lon =|PBLH:long_name|PBLH:units"
echo done
