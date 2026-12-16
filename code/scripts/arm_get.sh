#!/bin/bash
# Usage: bash arm_get.sh DATASTREAM YYYY-MM-DD YYYY-MM-DD
source ~/.arm_credentials
ds=$1; s=$2; e=$3; out=/glade/derecho/scratch/$USER/arm/$ds; mkdir -p $out
q="https://adc.arm.gov/armlive/query?user=${ARM_USER}:${ARM_TOKEN}&ds=${ds}&start=${s}&end=${e}&wt=json"
files=$(curl -s "$q" | grep -oE '"[^"]+\.(cdf|nc)"' | tr -d '"'); n=$(echo "$files" | grep -c .)
echo "[$(date +%H:%M:%S)] $ds $s..$e: $n files on server"
[ "$n" -eq 0 ] && { echo "  server said: $(curl -s "$q" | head -c 200)"; exit 0; }
got=0; for f in $files; do
  [ -s "$out/$f" ] || curl -s -o "$out/$f" "https://adc.arm.gov/armlive/saveData?user=${ARM_USER}:${ARM_TOKEN}&file=${f}"
  [ -s "$out/$f" ] && got=$((got+1)); done
echo "[$(date +%H:%M:%S)] $ds $s..$e: $got/$n downloaded"
