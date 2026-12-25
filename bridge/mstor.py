"""Run a CNEO saddle pair and obtain the unweighted SS-HO for structure 2."""
import os
import re
import subprocess
from hess import KCAL, geometry, write_hess


def run(directory, stem='mstor'):
    output = directory / (stem + '.out')
    with (directory/(stem + '.inp')).open() as inp, output.open('w') as log:
        subprocess.run([os.environ['MSTOR']], cwd=directory, stdin=inp,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    text = output.read_text()
    if 'End of MSTor output' not in text:
        raise RuntimeError(f'Incomplete MSTor calculation. Check {output}')
    return text


def run_pair(directory):
    # Structure 1 already has energy zero. Structure 2 needs its own zero
    # for the harmonic denominator, while both SS-T values come from the pair.
    header, _, second = (directory/'mstor.inp').read_text().split('$STRUCTURE')
    header = re.sub(r'nstr\s+2\b', 'nstr    1', header)
    second = re.sub(r'^\s*2\b', ' 1', second)
    second = re.sub(r'energy[^\n]*', 'energy   0.0', second)
    second = re.sub(r'(mtor\s+)6\b', r'\g<1>3', second)
    _, _, hess = (directory/'hess.dat').read_text().split('$HESS')
    ref = directory/'reference'
    ref.mkdir()
    (ref/'mstor.inp').write_text(header + '$STRUCTURE' + second)
    (ref/'hess.dat').write_text('$HESS 1\n' + hess.split('\n', 1)[1])
    return run(directory), run(ref)


def render(template, directory, structures, gaps, temps=None, stem='mstor'):
    text = (template/(stem + '.inp.in')).read_text()
    header, *blocks = text.split('$STRUCTURE')
    if len(blocks) != len(structures) or len(gaps) != len(blocks):
        raise ValueError(template)
    if temps is not None:
        header = header.split('$TEMP')[0] + '$TEMP\n' + ''.join(f'{t}\n' for t in temps) + 'END\n\n'
    for block, (_, xyz, _), gap in zip(blocks, structures, gaps):
        block = geometry(block, xyz).replace('@ENERGY@', f'{gap:.12g}')
        header += '$STRUCTURE' + block
    (directory/(stem + '.inp')).write_text(header)


def pair_rates(template, directory, structures, temps=None):
    directory.mkdir(parents=True)
    order = sorted(structures, key=lambda key: structures[key][0])
    pair = [structures[key] for key in order]
    gap = (pair[1][0] - pair[0][0])*KCAL
    render(template, directory, pair, [0, gap], temps)
    write_hess(directory/'hess.dat', pair)
    (directory/'order.txt').write_text('\n'.join(order) + '\n')
    return order, *run_pair(directory)


def dft_rates(template, directory, structure, gap):
    directory.mkdir(parents=True)
    write_hess(directory/'hess.dat', [structure])
    for stem, energy in [('mstor', 0), ('mstor_ms', gap)]:
        render(template, directory, [structure], [energy], stem=stem)
        run(directory, stem)
