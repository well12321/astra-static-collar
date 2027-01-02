"""Draw two of the reception curves in Astra 08 with the standard library.

Run with python -B guide/plot_response.py from the repository root.
No interpolation, fitting, filtering or experimental data are used.
"""
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / 'astra-08' / 'results' / 'reception_peaks.csv'
COLORS = {'retained': '#ffb36a', 'removed': '#70e0d6'}
series = {key: [] for key in COLORS}
with DATA.open(encoding='utf-8', newline='') as handle:
    for row in csv.DictReader(handle):
        if row['case'] in series:
            series[row['case']].append((float(row['period']), float(row['T'])))
for values in series.values():
    assert [x for x, y in values] == [i + 0.5 for i in range(320)]
    assert all(math.isfinite(y) and 0 <= y <= 60 for x, y in values)

s = ['<svg xmlns="http://www.w3.org/2000/svg" width="1140" height="524" viewBox="0 0 1140 524" role="img" aria-labelledby="title desc">',
     '<title id="title">Astra 08 | Sensitivity of transit time at exact resonance</title>',
     '<desc id="desc">Dimensionless maximum absolute odd response per period. At period 320, retained energy gives 55.8812 and removal at first reception gives 0.2173. These are theoretical model outputs.</desc>',
     '<rect width="1140" height="524" fill="#081925"/>',
     '<g font-family="DejaVu Sans,Arial,sans-serif">']
def label(x, y, text, size=18, color='#aec8d4', bold=False, anchor='start'):
    s.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}" text-anchor="{anchor}">{text}</text>')

label(36, 40, 'ASTRA   /   08      +      TWO DELAYS AT EXACT RESONANCE', 15, '#70e0d6', True)
label(36, 85, 'How much does a later light signal respond?', 32, '#f1f6f8', True)
label(36, 117, 'Peak absolute transit-time derivative per period   /   odd component   /   model units', 18)
X = lambda x: 90 + 720*x/320
Y = lambda y: 424 - 270*y/60
for y in range(0, 61, 10):
    s.append(f'<path d="M90 {Y(y)}H810" stroke="#355162" stroke-width="1"/>')
    label(74, Y(y)+6, str(y), 17, anchor='end')
for x in range(0, 321, 40):
    s.append(f'<path d="M{X(x)} 424v6" stroke="#90a6b6"/>')
    label(X(x), 454, str(x), 16, anchor='middle')
label(450, 494, 'Elapsed periods', 18, anchor='middle')
for key, values in series.items():
    points = ' '.join(f'{X(x):.3f},{Y(y):.3f}' for x, y in values)
    color = COLORS[key]
    style = ' stroke-dasharray="8 5"' if key == 'removed' else ''
    s.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-linejoin="round" stroke-width="3.3"{style}/>')
    x, y = values[-1]
    s.append(f'<circle cx="{X(x)}" cy="{Y(y)}" r="5" fill="{color}"/>')
    a = 195 if key == 'retained' else 365
    title = 'Retained' if key == 'retained' else 'Removed on arrival'
    label(852, a, title, 19, color, True)
    label(852, a+50, f'{y:.4f}', 42, '#f1f6f8', True)
    label(852, a+78, 'Period 320', 17)
s.append('</g></svg>')
(HERE / 'response.svg').write_bytes(('\n'.join(s)+'\n').encode('utf8'))
