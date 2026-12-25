"""Prepare downstream jobs from the same electronic calculations used for rates."""
from pathlib import Path
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT/'inputs'
BRIDGE = ROOT/'bridge'
sys.path.insert(0, str(BRIDGE))
from hess import KCAL, coordinates, geometry, saddle
from mstor import dft_rates, pair_rates

ROT = ('eclipsed', 'staggered')


def standard(dft, species, rot):
    return dft/(species+'+OH')/f'g16_m08hx_{rot}_superfine_0.973_harmonic'


def epc(template, directory):
    # GHOOK supplies gradients, so calculate the numerical Hessian separately.
    work = directory/'epc_freq'
    work.mkdir()
    xyz = coordinates((directory/'TS-opt.FChk').read_text())
    (work/'TS.gjf').write_text(geometry((template/'TS.gjf.in').read_text(), xyz))
    with (work/'TS.log').open('w') as log:
        subprocess.run([sys.executable, BRIDGE/'g16_to_pyscf.py', 'TS.gjf', 'cneo-epc'],
                       cwd=work, stdout=log, check=True)
    shutil.copyfile(work/'Test.FChk', directory/'TS.FChk')


def mst(out, cneo, dft):
    for species in ('CH4', 'CD4'):
        reaction = species + '+OH'
        root = INPUTS/reaction
        for template in sorted(root.glob('cneo*mstor')):
            suffix = '_epc' if template.name == 'cneo_epc_mstor' else ''
            structures = {}
            for rot in ROT:
                job = cneo/reaction/f'cneo_{rot}_superfine_harmonic{suffix}'
                structures[rot] = saddle(job/'TS.FChk')
            pair_rates(template, out/reaction/template.name, structures)

        # Frequency scaling is postprocessing. Use the same electronic gap
        # for standard and SRP runs of a given isotope.
        energies = {rot: saddle(standard(dft, species, rot)/'TS.FChk')[0] for rot in ROT}
        for template in sorted(root.glob('g16_m08hx_*_harmonic')):
            rot = template.name.split('_')[2]
            gap = (energies[rot] - min(energies.values())) * KCAL
            job = dft/reaction/template.name
            dft_rates(template, out/reaction/template.name, saddle(job/'TS.FChk'), gap)


def hdcpt2(out, dft):
    for template in sorted((INPUTS/'HDCPT2').iterdir()):
        case = template.name
        if case == 'OH':
            source = standard(dft, 'CH4', 'eclipsed')/'R2.FChk'
        elif case in ('CH4', 'CD4'):
            source = standard(dft, case, 'eclipsed')/'R1.FChk'
        else:
            source = standard(dft, case[:3], case.split('_')[1])/'TS.FChk'
        xyz = coordinates(source.read_text())
        work = out/'HDCPT2'/case
        work.mkdir(parents=True)
        shutil.copy(BRIDGE/'mg3s.gbs', work)
        for name in ('m08hx', 'mpw1k'):
            deck = work/(name+'.gjf')
            deck.write_text(geometry((template/(name+'.gjf.in')).read_text(), xyz))
            log = work/(name+'.log')
            with deck.open() as inp, log.open('w') as stream:
                subprocess.run(['g16'], cwd=work, stdin=inp, stdout=stream, check=True,
                               env=dict(os.environ, GAUSS_SCRDIR=str(work)))
            if 'Normal termination' not in log.read_text():
                raise RuntimeError(f'Check {log}')


if __name__ == '__main__':
    action = {'mst': mst, 'epc': epc, 'hdcpt2': hdcpt2}[sys.argv[1]]
    action(*(Path(arg).resolve() for arg in sys.argv[2:]))
