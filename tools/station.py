"""Regenerate the offline current map from the saved 170 MHz phasors."""
from pathlib import Path
import csv
import json
import math

root = Path(__file__).resolve().parents[1]
with (root / 'validation/LOFAR-port-currents.csv').open() as source:
    ports = list(csv.DictReader(source))
assert [int(p['port']) for p in ports] == list(range(1, 1537))
assert abs(sum(float(p['accepted_power_mW']) for p in ports) - 29.892286) < 1e-5

# Match ComputeElementPositions_48Tiles.m and the two feeds per element.
elements = []
for sx, sy in [(1, 1), (-1, 1), (-1, -1), (1, -1)]:
    for tx in range(4):
        for ty in range(4 if tx < 2 else 2):
            for j in range(16):
                x = sx * (0.7 + 5.15 * tx + 1.25 * (j % 4))
                y = sy * (0.7 + 5.15 * ty + 1.25 * (j // 4))
                start = 2 * len(elements)
                pair = ports[start:start + 2]
                currents = [1000 * math.hypot(float(p['current_real_A']),
                                               float(p['current_imag_A'])) for p in pair]
                elements.append([round(x, 2), round(y, 2), *currents])
assert len(elements) == 768
(root / 'docs/station.js').write_text(
    'const elements = ' + json.dumps(elements, separators=(',', ':')) + ';\n',
    encoding='utf-8')
