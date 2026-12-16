#!/bin/bash
# Usage: bash -l hrrr_sgp_day.sh YYYYMMDD [run_hour]
# HRRRv4 at ARM SGP C1: native-level profiles + surface fields, f00-f12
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
  sfc_txt=$out/sfc_f${fxx}_SGP.txt; nat_txt=$out/nat_f${fxx}_SGP.txt
  if [ -s $sfc_txt ] && [ -s $nat_txt ]; then echo "f$fxx: already done"; continue; fi
  t0=$SECONDS; g1=$out/tmp_sfc_f$fxx.grib2; g2=$out/tmp_nat_f$fxx.grib2; rm -f $g1 $g2
  get_fields "$base/hrrr.t${run}z.wrfsfcf${fxx}.grib2" \
    ':(HPBL:surface|HGT:surface|PRES:surface|(TMP|SPFH):2 m above|(UGRD|VGRD):10 m above)' $g1
  get_fields "$base/hrrr.t${run}z.wrfnatf${fxx}.grib2" \
    ':(HGT|TMP|SPFH|UGRD|VGRD|PRES):[0-9]+ hybrid level:' $g2
  if [ ! -s $g1 ] || [ ! -s $g2 ]; then echo "f$fxx: download failed, stopping"; exit 1; fi
  wgrib2 $g1 -s $pt > $sfc_txt; wgrib2 $g2 -s $pt > $nat_txt; rm $g1 $g2
  hpbl=$(grep ":HPBL:" $sfc_txt | sed 's/.*val=//')
  echo "[$(date +%H:%M:%S)] $day ${run}z f$fxx: HPBL = $hpbl m, $(wc -l < $sfc_txt) sfc + $(wc -l < $nat_txt) nat fields, $((SECONDS-t0)) s"
done
echo "[$(date +%H:%M:%S)] finished $day"
