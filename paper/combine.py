"""Reconstruct published rate curves from the extracted tables."""
import csv
import math
from pathlib import Path
import sys

if len(sys.argv) != 2:
    sys.exit('usage: combine.py RESULTS_DIR')
root = Path(sys.argv[1])
inputs = Path(__file__).resolve().parent.parent / 'inputs'
temperatures = [float(t) for t in (inputs/'H2+D/cneo_mn15_superfine/h3tr1.dat').read_text()
                .split('  TEMP\n')[1].split('  END')[0].split()]
if len(temperatures) != 40:
    raise ValueError('Expected 40 temperatures')
data = {round(t,2): {'T_K':t} for t in temperatures}
systems = {'H2+D':'d_h2_cneo', 'D2+H':'h_d2_cneo', 'CH4+OH':'ch4oh_cneo_nocorr_mst',
           'CD4+OH':'cd4oh_cneo_mst', 'CH4+OH_epc':'ch4oh_cneo_epc17_2_mst'}
with (root/'rates.csv').open() as stream:
    for row in csv.DictReader(stream):
        for method in ('TST','CVT'):
            data[float(row['T_K'])][systems[row['system']]+'_'+method.lower()] = float(row[method])


def logq(modes, t):
    ratios = [v/(0.6950302506112777*t) for v in modes]
    return sum(-x/2 - math.log1p(-math.exp(-x)) for x in ratios)


freq = {}
for line in (root/'modes.csv').read_text().splitlines():
    folder, *values = line.split(',')
    freq[folder] = list(map(float, values))
with (root/'conventional.csv').open() as stream:
    for row in csv.DictReader(stream):
        target = data[float(row['T_K'])]
        cell = int(row['SI_cell'])
        folder = row['case']
        for method in ('TST','CVT','CVT_SCT'):
            key = method.lower().replace('_','')
            value = float(row[method])
            if cell < 40:
                prefix = {14:'d_h2_cc',15:'d_h2_dft',22:'h_d2_cc',23:'h_d2_dft'}[cell]
                target[prefix+'_'+key] = value
                continue
            value *= float(row['SS_T_over_SS_HO'])
            suffix = 'std'
            if 'SRP' in folder:
                if method != 'CVT_SCT':
                    continue
                scale = folder.split('SRP_')[1].split('_')[0]
                std = folder.replace('SRP_'+scale,'0.973')
                t = target['T_K']
                value *= math.exp(logq(freq[folder],t)-logq(freq[std],t))
                suffix = 'hsrp' if cell >= 52 and scale in ('0.952','0.939') else 'srp'
            name = folder[:3].lower()+'oh_dft_mst_'+key+'_'+suffix
            target[name] = target.get(name,0.)+value

for row in data.values():
    for method in ['tst','cvt']:
        row['KIE_cneo_'+method] = row['ch4oh_cneo_nocorr_mst_'+method]/row['cd4oh_cneo_mst_'+method]
    for method in ['tst_std','cvt_std','cvtsct_std','cvtsct_srp','cvtsct_hsrp']:
        row['KIE_dft_'+method] = row['ch4oh_dft_mst_'+method.replace('hsrp','srp')]/row['cd4oh_dft_mst_'+method]
with (root/'combined.csv').open('w') as stream:
    writer = csv.DictWriter(stream, fieldnames=next(iter(data.values())).keys())
    writer.writeheader()
    writer.writerows(data.values())
