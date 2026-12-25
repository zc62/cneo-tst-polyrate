"""Compute a CNEO TST rate with two methane transition structures and MSTor."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from hess import saddle
from mstor import pair_rates

BRIDGE = Path(__file__).resolve().parent
ROTAMERS = ('eclipsed', 'staggered')


def gaussrate(directory):
    with (directory/'console').open('w') as log:
        subprocess.run([os.environ['GAUSSRATE']], cwd=directory, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    text = (directory/'poly.fu6').read_text()
    if 'END OF POLYRATE LONG OUTPUT' not in text or 'ZPE is disabled' not in text:
        raise RuntimeError(f'Check console and poly.fu6 in {directory}')
    return text


def table(text, marker, temps, column):
    block = re.split(marker, text, maxsplit=1)[1]
    values = []
    for line in block.splitlines():
        fields = line.split()
        if not fields or not re.fullmatch(r'[0-9]+[.][0-9]+', fields[0]):
            if values:
                break
            continue
        value = float(fields[column])
        if (len(values) >= len(temps) or abs(float(fields[0])-temps[len(values)]) > .0051
                or not math.isfinite(value) or value <= 0):
            raise ValueError(f'Unexpected row after {marker}: {line}')
        values.append(value)
        if len(values) == len(temps):
            return values
    raise ValueError(f'Missing data after {marker}')


def polyrate(template, directory, temps):
    directory.mkdir()
    deck = (template/'ch4ohtr7.dat').read_text()
    # Keep the original stationary points, symmetry and isotope definitions.
    rates = deck.split('*RATE')[1].split('  TEMP')[0]
    rates = rates[rates.index('  SIGMAF'):].replace('  CVT', '  NOCVT')
    deck = deck.split('*PATH')[0] + '*RATE\n' + rates + '  TEMP\n' + grid(temps) + '  END\n'
    (directory/'poly.fu5').write_text(deck)
    for unit in range(70, 76):
        text = (template/f'ch4ohtr7.{unit}').read_text()
        (directory/f'esp.fu{unit}').write_text(text.replace(' GRRESTART', ' NOGRRESTART'))
    shutil.copy(BRIDGE/'shuttle', directory)
    text = gaussrate(directory)
    return table(text, 'Forward rates', temps, 1), saddle(directory/'TS.FChk')


def grid(temps):
    return ''.join(f'{t}\n' for t in temps)


def main():
    parser = argparse.ArgumentParser(prog="./run.sh", description=__doc__)
    parser.add_argument('reaction', choices=['CH4+OH', 'CD4+OH'])
    parser.add_argument('output', type=Path, help='new working directory')
    parser.add_argument('--ts-optimizer', choices=('geometric', 'qsdopt'),
                        default=os.environ.get('TS_OPTIMIZER', 'geometric'),
                        help='saddle search solver (default: geometric)')
    parser.add_argument('--temperatures', type=float, nargs='+', default=[298.15], metavar='K')
    args = parser.parse_args()
    if args.ts_optimizer not in ('geometric', 'qsdopt'):
        parser.error('TS_OPTIMIZER must be geometric or qsdopt')
    temps = args.temperatures
    if not all(math.isfinite(t) and t > 0 for t in temps) or temps != sorted(set(temps)):
        parser.error('Use positive, increasing temperatures in kelvin.')
    for name in ('GAUSSRATE', 'MSTOR'):
        exe = os.environ.get(name, '')
        if not Path(exe).is_absolute() or not shutil.which(exe):
            parser.error(f'Set {name} to an absolute executable path.')
    root = BRIDGE.parent/'inputs'/args.reaction
    out = args.output.resolve()
    out.mkdir(parents=True)
    print('TS optimizer:', args.ts_optimizer, flush=True)
    os.environ.update(TS_OPTIMIZER=args.ts_optimizer, BRIDGE=str(BRIDGE), METHOD='cneo',
                      PYTHON=sys.executable,
                      PYSCF_TMPDIR=str(out), TMPDIR=str(out))
    rates, structures = {}, {}
    for rot in ROTAMERS:
        print(f'{args.reaction}  {rot}  {out/rot}', flush=True)
        template = root/f'cneo_{rot}_superfine_harmonic'
        rates[rot], structures[rot] = polyrate(template, out/rot, temps)
    order, pair, reference = pair_rates(root/'cneo_mstor', out/'pair', structures, temps)
    ho = {r: table(source, r'Partition function of structure\s+1\b', temps, 2)
          for r, source in zip(order, (pair, reference))}
    tor = {r: table(pair, rf'Partition function of structure\s+{j}\b', temps, 3)
           for j, r in enumerate(order, 1)}
    with (out/'rates.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['T_K', 'TST_eclipsed', 'TST_staggered', 'factor_eclipsed',
                         'factor_staggered', 'TST_MSTor'])
        for i, t in enumerate(temps):
            raw = [rates[r][i] for r in ROTAMERS]
            factors = [tor[r][i]/ho[r][i] for r in ROTAMERS]
            k = sum(a*b for a, b in zip(raw, factors))
            writer.writerow([t, *raw, *factors, k])
            print(f'{t:g} K   k(TST + MSTor) = {k:.6g} cm^3 molecule^-1 s^-1')
    print(out/'rates.csv')


if __name__ == '__main__':
    main()
