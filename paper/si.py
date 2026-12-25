"""Fetch ACS SI or regenerate plots from the checksum-verified publisher notebook."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import urllib.request
import zipfile

files = {
    'ct4c01521_si_001.pdf': ('51519856', '8d3e1afc765b25d59d680c349b684fd4f8e6fedab91e259ffb682b97ec3cb014'),
    'ct4c01521_si_002.zip': ('51519859', '61653ab8716ad15051bfa4f2ff142fc8402b7f97e06dbb8f8bd796cae56c679c'),
}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('directory', type=Path)
parser.add_argument('--plots', action='store_true', help='execute the official notebook in a new plots directory')
args = parser.parse_args()
root = args.directory.resolve()
root.mkdir(parents=True, exist_ok=True)
for name, (fid, digest) in files.items():
    path = root / name
    data = path.read_bytes() if path.exists() else urllib.request.urlopen(
        'https://ndownloader.figshare.com/files/' + fid, timeout=90).read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise SystemExit('Unexpected SHA256 for ' + name)
    if not path.exists():
        path.write_bytes(data)
    print(name, digest, flush=True)

dest = root / 'plots' if args.plots else root
if args.plots:
    dest.mkdir()
with zipfile.ZipFile(io.BytesIO(data)) as archive:
    for member in archive.namelist():
        if member.startswith('ipynb_SI/') and not member.endswith('/'):
            target = dest / member
            if target.exists() and target.read_bytes() != archive.read(member):
                raise SystemExit(f'Local changes in {target}')
            archive.extract(member, dest)

if args.plots:
    os.chdir(dest / 'ipynb_SI')
    os.environ['MPLBACKEND'] = 'Agg'
    namespace = {'__name__': '__main__'}
    for i, cell in enumerate(json.loads(Path('CNEO-TST.ipynb').read_text())['cells']):
        if cell['cell_type'] == 'code':
            code = ''.join(cell['source']).replace('usetex=True', 'usetex=False')
            if i == 29:
                namespace['plt'].close('all')
            exec(compile(code, f'ACS cell {i}', 'exec'), namespace)
            if i == 29:
                import matplotlib.pyplot as plt
                for n in plt.get_fignums():
                    plt.figure(n).savefig(f'figure-{n}.pdf')
    import numpy as np
    import re

    rates = {'T_K': namespace['T']}
    for key, value in namespace.items():
        if re.fullmatch(r'(d_h2|h_d2)_(dft|cc|cneo)_(tst|cvt|cvtsct)|c[hd]4oh_.*_mst_.*', key):
            rates[key] = value
    for suffix in ('tst', 'cvt'):
        rates['KIE_cneo_'+suffix] = (rates['ch4oh_cneo_nocorr_mst_'+suffix] /
                                     rates['cd4oh_cneo_mst_'+suffix])
    for suffix in ('tst_std', 'cvt_std', 'cvtsct_std', 'cvtsct_srp'):
        rates['KIE_dft_'+suffix] = (rates['ch4oh_dft_mst_'+suffix] /
                                    rates['cd4oh_dft_mst_'+suffix])
    rates['KIE_dft_cvtsct_hsrp'] = (rates['ch4oh_dft_mst_cvtsct_srp'] /
                                    rates['cd4oh_dft_mst_cvtsct_hsrp'])
    ea = {'T_K': namespace['T_evaluate']}
    ea.update((k, v) for k, v in namespace.items() if k.startswith('ea_'))
    for name, table in [('SI-rates', rates), ('SI-Ea', ea)]:
        np.savetxt(name+'.csv', np.column_stack(list(table.values())),
                   delimiter=',', header=','.join(table), comments='')
