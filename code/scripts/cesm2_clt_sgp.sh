#!/bin/bash
module load nco
base=/glade/collections/cmip/CMIP6/CMIP/NCAR/CESM2/historical
out=/glade/derecho/scratch/$USER/cesm2_sgp; mkdir -p $out
echo "members with 3hr clt: $(ls -d $base/*/3hr/clt 2>/dev/null | awk -F/ '{print $(NF-2)}' | tr '\n' ' ')"
m=r11i1p1f1; [ -d $base/$m/3hr/clt ] || m=$(ls -d $base/*/3hr/clt | head -1 | awk -F/ '{print $(NF-2)}')
echo "using member: $m"
for f in $base/$m/3hr/clt/gn/latest/clt_3hr_*.nc; do
  ey=$(basename $f .nc | sed 's/.*-\([0-9]\{4\}\).*/\1/'); [ "$ey" -lt 2001 ] && continue
  echo "[$(date +%H:%M:%S)] $(basename $f)"
  ncks -O -d lat,36.607 -d lon,262.512 $f $out/tmp_$(basename $f)
done
ncrcat -O $out/tmp_clt_3hr_*.nc $out/clt_3hr_CESM2_${m}_SGP.nc && rm $out/tmp_clt_3hr_*.nc
ncdump -h $out/clt_3hr_CESM2_${m}_SGP.nc | grep -E "currently|lat =|lon ="
echo "done"
