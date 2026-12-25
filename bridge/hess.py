"""Read Gaussian or bridge formatted checkpoints for downstream calculations."""
import math
import re

BOHR = 0.529177210903  # angstrom
KCAL = 627.509474      # kcal/mol per hartree


def field(text, label, size=None):
    match = re.search(r'^' + re.escape(label) + r'\s+[IR]\s+(.+)$', text, re.M)
    if not match:
        raise ValueError(f'Checkpoint missing {label}')
    if size is None:
        values = [match[1].strip()]
    else:
        if not re.fullmatch(r'N=\s*' + str(size), match[1].strip()):
            raise ValueError(f'Expected {size} values for {label}')
        # A Gaussian FChk can have additional arrays after the force constants.
        values = text[match.end():].split(None, size)[:size]
    data = [float(x.replace('D', 'E')) for x in values]
    if len(data) != (size or 1) or not all(map(math.isfinite, data)):
        raise ValueError(f'Invalid {label}')
    return data if size else data[0]


def coordinates(text):
    n = int(field(text, 'Number of atoms'))
    return [x * BOHR for x in field(text, 'Current cartesian coordinates', 3*n)]


def saddle(path):
    text = path.read_text()
    xyz = coordinates(text)
    if len(xyz) != 21:
        raise ValueError(f'Expected a seven-atom saddle in {path}')
    return field(text, 'Total Energy'), xyz, field(text, 'Cartesian Force Constants', 231)


def geometry(template, xyz):
    if template.count('@XYZ@') * 3 != len(xyz):
        raise ValueError('Coordinate count does not match input template')
    coords = iter(xyz)
    return re.sub('@XYZ@', lambda _: '  '.join(f'{next(coords):.11f}' for _ in range(3)), template)


def write_hess(path, structures):
    with path.open('w') as out:
        for index, (_, _, values) in enumerate(structures, 1):
            if index > 1:
                print(file=out)
            print('$HESS', index, file=out)
            for start in range(0, 231, 3):
                print(*values[start:start+3], file=out)
            print('END', file=out)
