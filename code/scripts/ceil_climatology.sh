#!/bin/bash
for y in $(seq 2001 2014); do bash ~/scripts/arm_get.sh sgpceilC1.b1 $y-06-01 $y-08-31; done
/glade/u/apps/derecho/25.10/opt/view/bin/python ~/scripts/ceil_hourly.py
