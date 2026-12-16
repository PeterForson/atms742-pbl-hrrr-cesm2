#!/bin/bash
module load wgrib2 2>/dev/null
day=$1; run=${2:-12}; pt="-lon 262.512 36.607"
out=/glade/derecho/scratch/$USER/hrrr/$day; mkdir -p $out
base=https://storage.googleapis.com/high-resolution-rapid-refresh/hrrr.$day/conus
get_fields() {
  curl -sS "$1.idx" | awk -F: -v re="$2" '{s[NR]=$2; l[NR]=$0}
    END{for(i=1;i<=NR;i++) if(l[i]~re) print s[i]"-"((i<NR)?s[i+1]-1:"")}' |
  while read r; do curl -sS -r "$r" "$1" >> "$3"; done
}
for fxx in $(seq -w 0 12); do
  c=$out/cld_f${fxx}_SGP.txt; k=$out/tke_f${fxx}_SGP.txt
  if [ -s $c ] && [ -s $k ]; then continue; fi
  g1=$out/tmp_cld.grib2; g2=$out/tmp_tke.grib2; rm -f $g1 $g2
  get_fields "$base/hrrr.t${run}z.wrfsfcf${fxx}.grib2" ':(TCDC|LCDC|MCDC|HCDC):' $g1
  get_fields "$base/hrrr.t${run}z.wrfnatf${fxx}.grib2" ':TKE:[0-9]+ hybrid level:' $g2
  [ -s $g1 ] && [ -s $g2 ] || { echo "$day f$fxx: download failed"; exit 1; }
  wgrib2 $g1 -s $pt > $c; wgrib2 $g2 -s $pt > $k; rm $g1 $g2
  echo "[$(date +%H:%M:%S)] $day f$fxx: $(wc -l < $c) cloud, $(wc -l < $k) TKE fields"
done
