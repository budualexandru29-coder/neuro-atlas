"""Stelele din fundal: stele reale din jurul centrului galactic, din catalogul XHIP / Hipparcos, așa cum este distribuit de d3-celestial (BSD, npm).
Folosire: python3 -I stele.py <d3-celestial/data/stars.8.json> <date/ambient/stele.bin>
Pentru fiecare stea: x, y (int16, proiecție stereografică, 1 = 60° de la centrul galactic, x spre longitudinea galactică mică), magnitudine și B-V (uint8)."""
import json, sys, math
import struct

def galactic(ra, de):
    ra, de = math.radians(ra), math.radians(de); ap, dp, l0 = math.radians(192.85948), math.radians(27.12825), math.radians(122.93192)
    b = math.asin(math.sin(de) * math.sin(dp) + math.cos(de) * math.cos(dp) * math.cos(ra - ap))
    return l0 - math.atan2(math.cos(de) * math.sin(ra - ap), math.sin(de) * math.cos(dp) - math.cos(de) * math.sin(dp) * math.cos(ra - ap)), b

s = []
for f in json.load(open(sys.argv[1]))['features']:
    p = f['properties']; l, b = galactic(*f['geometry']['coordinates']); c = math.cos(b) * math.cos(l)
    if c < math.cos(math.radians(64)) or p['mag'] > 7.4: continue
    k = 1 / (1 + c) / math.tan(math.radians(30)); bv = float(p['bv'] or .6)
    s.append((-math.cos(b) * math.sin(l) * k, math.sin(b) * k, p['mag'], min(2, max(-.4, bv))))
s.sort(key=lambda a: a[2])
open(sys.argv[2], 'wb').write(b''.join(struct.pack('<hhBB', round(x * 20000), round(y * 20000), round((m + 2) * 25), round((v + .4) * 100)) for x, y, m, v in s)); print(len(s), 'stele')
