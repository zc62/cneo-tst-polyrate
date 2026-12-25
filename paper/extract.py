"""Extract rates and reaction paths from completed Gaussrate and MSTor jobs."""
import argparse
import csv
from pathlib import Path
import re
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
for name in ('cneo', 'dft', 'mst', 'results'):
    parser.add_argument(name, type=Path)
parser.add_argument('--cc', type=Path, help='separate CCSD(T) output directory')
args = parser.parse_args()
rate, mst, out = args.cneo, args.mst, args.results
cc = args.cc
if cc is None and (args.dft / 'H2+D/g16_CC_freq_scale_HHOOK').is_dir():
    cc = args.dft
out.mkdir()


def rows(lines):
    return [tuple(map(float, line.split())) for line in lines if line.strip()]


def partition(folder, number, filename="mstor.out"):
    data = (mst / folder / filename).read_text()
    part = re.split(r'Partition function of structure\s+' + str(number) + r'\b', data)[1]
    return rows(part.splitlines()[3:43])


def geometry(folder, text, name, root):
    dest = out / name
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        raw = Path(tmp) / 'path.xyz'
        subprocess.run([sys.executable, Path(__file__).resolve().parent.parent / 'bridge/extract_xyz.py',
                        root / folder, raw], check=True, stdout=subprocess.DEVNULL)
        lines = raw.read_text().splitlines(True)
    blocks = [lines[i:i+9] for i in range(0, len(lines), 9)]
    saddle = text.split('Initial saddle point geometry')[1].split(
        'Geometry optimized using Gaussian (angstrom)')[1].splitlines()[4:11]
    blocks.append(['7\n', 's =   0.0        V =   0.0\n'] +
                  [a + ' ' + ' '.join(line.split()[1:]) + '\n'
                   for a, line in zip('HCHHHOH', saddle)])
    blocks.sort(key=lambda b: float(b[1].split()[2]))
    dest.write_text(''.join(''.join(b) for b in blocks))
cases = {16: 'H2+D/cneo_mn15_superfine', 24: 'D2+H/cneo_mn15_superfine'}
for start, species, suffix in [(43, 'CH4', ''), (45, 'CH4', '_epc'), (54, 'CD4', '')]:
    for j, rot in enumerate(['eclipsed', 'staggered']):
        cases[start+j] = f'{species}+OH/cneo_{rot}_superfine_harmonic{suffix}'

combined = {}
table = []
for i, folder in cases.items():
    stem = 'h3tr1' if i < 40 else 'ch4ohtr7'
    text = (rate / folder / (stem+'.fu6')).read_text()
    body = text.split('Forward rates (cm**3/molecule-sec)')[1]
    data = [(t, tst, cvt) for t, tst, _, _, cvt in rows(body.splitlines()[5:45])]
    if len(data) != 40:
        raise ValueError(folder)
    factor = [1.] * len(data)
    if i >= 40:
        parent = Path(folder).parent
        paired = parent / ('cneo_epc_mstor' if i in (45, 46) else 'cneo_mstor')
        order = (mst/paired/'order.txt').read_text().splitlines()
        index = order.index(Path(folder).name.split('_')[1]) + 1
        pair = partition(paired, index)
        harmonic = pair if index == 1 else partition(paired/'reference', 1)
        if [r[0] for r in harmonic] != [r[0] for r in pair] or [r[0] for r in pair] != [r[0] for r in data]:
            raise ValueError('Temperature mismatch')
        values = [(a[0], a[2], b[3]) for a, b in zip(harmonic, pair)]
        factor = [tor/ho for _, ho, tor in values]
        if i not in (45, 46):
            geometry(folder, text, folder[:3] + 'OH_cneo_' + Path(folder).name.split('_')[1] + '_harmonic.xyz', rate)
    key = folder.split('/')[0] + ('_epc' if folder.endswith('_epc') else '')
    for (t, tst, cvt), f in zip(data, factor):
        table.append([i, t, tst, cvt, f])
        a, b = combined.get((key, t), (0., 0.))
        combined[key, t] = a+tst*f, b+cvt*f

with (out/'raw.csv').open('w') as stream:
    writer = csv.writer(stream)
    writer.writerow(['SI_cell','T_K','TST','CVT','SS_T_over_SS_HO'])
    writer.writerows(table)
with (out/'rates.csv').open('w') as stream:
    writer = csv.writer(stream)
    writer.writerow(['system','T_K','TST','CVT'])
    for (system,t), (a,b) in combined.items():
        writer.writerow([system,t,a,b])
# Conventional jobs use separate SCT tables.
jobs = [(14, 'H2+D/g16_CC_freq_scale_HHOOK', 0, 0),
       (15, 'H2+D/g16_mn15_superfine_0.976', 0, 0),
       (22, 'D2+H/g16_CC_freq_scale', 0, 0),
       (23, 'D2+H/g16_mn15_superfine_0.976', 0, 0)]
for start, system in [(41,'CH4'), (52,'CD4')]:
    for j, (rot, h, d) in enumerate([('eclipsed','952','983'), ('staggered','939','964')]):
        scales = ['973', h] if system == 'CH4' else ['973', d, h]
        for index, scale in enumerate(scales):
            prefix = 'SRP_' if index else ''
            folder = f'{system}+OH/g16_m08hx_{rot}_superfine_{prefix}0.{scale}_harmonic'
            jobs.append((start+j, folder, index, len(scales)))

conventional = []
reactant_modes = []
for i, folder, index, count in jobs:
    if i in (14, 22) and cc is None:
        continue
    rate = cc if i in (14, 22) else args.dft
    stem = 'ch4ohtr7' if count else 'h3tr1'
    text = (rate / folder / (stem+'.fu6')).read_text()
    body = text.split('Forward rates (cm**3/molecule-sec)')[1]
    main = rows(body.splitlines()[5:45])
    sct = rows(body.split('TST/SCT     CVT/SCT')[1].splitlines()[2:42])
    if [x[0] for x in main] != [x[0] for x in sct]:
        raise ValueError('SCT temperature mismatch')
    data = [(a[0], a[1], a[4], b[2]) for a, b in zip(main, sct)]
    if len(data) != 40:
        raise ValueError(folder)
    factors = [1.]*40
    if count:
        ho = partition(folder, 1)
        tor = partition(folder, 1, 'mstor_ms.out')
        if not [a[0] for a in ho] == [a[0] for a in tor] == [a[0] for a in data]:
            raise ValueError('MSTor temperature mismatch')
        values = [(a[0], a[2], b[3]) for a,b in zip(ho, tor)]
        factors = [tor/ho for _,ho,tor in values]
        modes = re.findall(r'^ +Mode +[1-9] +\S+ +\S+ +(\d+\.\d+)', text, re.M)
        if len(modes) < 10:
            raise ValueError(folder)
        reactant_modes.append([folder,*modes[:10]])
        if index == 1:
            rot = Path(folder).name.split('_')[2]
            suffix = folder.split('_superfine_')[1]
            name = f'{folder[:3]}OH_dft_{rot}_{suffix}.xyz'
            geometry(folder, text, name, rate)
    conventional.extend([i, folder, *row, f] for row, f in zip(data, factors))
with (out/'conventional.csv').open('w') as stream:
    writer = csv.writer(stream)
    writer.writerow(['SI_cell','case','T_K','TST','CVT','CVT_SCT','SS_T_over_SS_HO'])
    writer.writerows(conventional)

with (out/"modes.csv").open("w") as stream:
    csv.writer(stream).writerows(reactant_modes)

