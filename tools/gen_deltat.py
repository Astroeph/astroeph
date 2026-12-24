#!/usr/bin/env python3
"""Generates src/generated/deltat_table.rs (monthly measured ΔT) from the IERS EOP C04 series.

Usage: python3 -I tools/gen_deltat.py eopc04.1962-now src/generated/deltat_table.rs
Source: https://hpiers.obspm.fr/iers/eop/eopc04/ (IERS EOP 20 C04).
ΔT = 32.184 s + (TAI − UTC) − (UT1 − UTC); prints a jump check (a jump
larger than a few ms would mean a wrong TAI − UTC row).
"""
import sys
eop, out = sys.argv[1], sys.argv[2]
# TAI-UTC: (mjd_start, a, mjd_ref, rate)
DRIFT = [(37300,1.4228180,37300,0.001296),(37512,1.3728180,37300,0.001296),
 (37665,1.8458580,37665,0.0011232),(38334,1.9458580,37665,0.0011232),
 (38395,3.2401300,38761,0.001296),(38486,3.3401300,38761,0.001296),
 (38639,3.4401300,38761,0.001296),(38761,3.5401300,38761,0.001296),
 (38820,3.6401300,38761,0.001296),(38942,3.7401300,38761,0.001296),
 (39004,3.8401300,38761,0.001296),(39126,4.3131700,39126,0.002592),
 (39887,4.2131700,39126,0.002592)]
LEAP=[(41317,10),(41499,11),(41683,12),(42048,13),(42413,14),(42778,15),(43144,16),(43509,17),(43874,18),(44239,19),(44786,20),(45151,21),(45516,22),(46247,23),(47161,24),(47892,25),(48257,26),(48804,27),(49169,28),(49534,29),(50083,30),(50630,31),(51179,32),(53736,33),(54832,34),(56109,35),(57204,36),(57754,37)]
def dat(mjd):
    v=None
    for s,a,r,k in DRIFT:
        if mjd>=s: v=a+(mjd-r)*k
    for s,a in LEAP:
        if mjd>=s: v=a
    return v
rows=[]
for line in open(eop):
    if line.startswith('#') or not line.strip(): continue
    f=line.split()
    y,m,d=int(f[0]),int(f[1]),int(f[2]); mjd=float(f[4]); ut1=float(f[7])
    rows.append((y,m,d,mjd,32.184+dat(mjd)-ut1))
# jump check: daily differences
import statistics
diffs=[(rows[i+1][3],rows[i+1][4]-rows[i][4]) for i in range(len(rows)-1)]
big=[(m,dd) for m,dd in diffs if abs(dd)>0.004]
print("max daily change", max(abs(dd) for _,dd in diffs), "count>4ms", len(big), big[:10])
monthly=[r for r in rows if r[2]==1]
with open(out,'w') as o:
    o.write("// @generated from IERS EOP 20 C04 (UT1-UTC, daily, 0h UTC) and the TAI-UTC table.\n")
    o.write("// Delta T = 32.184 s + (TAI-UTC) - (UT1-UTC), sampled on the 1st of each month.\n")
    o.write("// Regenerate with the script described in docs/SOURCES.md; do not edit by hand.\n\n")
    o.write("/// (MJD of the 1st of the month at 0h UTC, Delta T in units of 0.1 ms).\n")
    o.write("pub(crate) const MEASURED: &[(u32, i32)] = &[\n")
    for y,m,d,mjd,dt in monthly:
        o.write(f"    ({int(mjd)}, {round(dt*1e4)}), // {y}-{m:02d}\n")
    o.write("];\n")
print(len(monthly), monthly[0], monthly[-1])
