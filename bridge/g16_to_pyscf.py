from pathlib import Path
MG3S = str(Path(__file__).with_name("mg3s_for_pyscf.gbs"))
import sys
import numpy as np
from pyscf.data.elements import ELEMENTS
from pyscf import dft, gto, neo
from pyscf.gto.basis import parse_gaussian
from pyscf.lib import logger
from ts_optimizer import optimize_ts

def make_mf(atoms, charge, spin, unit, basis, xc, grid, cneo, epc=None):
    """Set up the PySCF method for all Gaussrate requests."""
    if cneo:
        mol = neo.M(atom=atoms, basis=basis, nuc_basis='pb4f1',
                    charge=charge, spin=spin, quantum_nuc=['H'], unit=unit)
        mf = neo.CDFT(mol, xc=xc, epc=epc)
        mf.components['e'].grids.atom_grid = grid
    else:
        mol = gto.M(atom=atoms, basis=basis, charge=charge, spin=spin, unit=unit)
        mf = dft.UKS(mol) if spin else dft.RKS(mol)
        mf.xc = xc
        mf.grids.atom_grid = grid
    if spin:
        mf.init_guess = 'huckel'
    mf.max_cycle = 200 if epc else 100
    mf.conv_tol = 1e-11
    mf.conv_tol_grad = 1e-7
    return mf


def gradients(mf, epc):
    gradient = mf.Gradients()
    if epc:
        # The original epc calculations used grid response for electronic XC alone.
        gradient.components['e'].grid_response = True
    else:
        gradient.grid_response = True
    return gradient


def epc_hessian(gradient, symbols):
    """Differentiate forces for the standalone epc MSTor frequency request."""
    from ase import Atoms
    from ase.calculators.calculator import Calculator, all_changes
    from ase.units import Bohr, Hartree
    from ase.vibrations import Vibrations

    scanner = gradient.as_scanner()
    mol = gradient.mol

    class Forces(Calculator):
        implemented_properties = ['forces']

        def calculate(self, atoms, properties, system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            displaced = mol.set_geom_(atoms.positions, unit='Angstrom', inplace=False)
            _, grad = scanner(displaced)
            if not scanner.converged:
                raise RuntimeError('SCF failed at an epc displacement')
            self.results['forces'] = -grad * Hartree / Bohr

    atoms = Atoms(symbols, mol.atom_coords(unit='Angstrom'), calculator=Forces())
    vib = Vibrations(atoms, delta=0.01)
    vib.run()
    # ASE indexes (atom, xyz, atom, xyz), PySCF uses (atom, atom, xyz, xyz).
    return vib.get_vibrations().get_hessian().transpose(0, 2, 1, 3) * Bohr**2 / Hartree


def is_int(string):
    try:
        int(string)
        return True
    except ValueError:
        return False

# from examples/scf/17-stability.py
def stable_opt_internal(mf):
    log = logger.new_logger(mf)
    if hasattr(mf, 'components'):
        mf_elec = mf.components['e']
    else:
        mf_elec = mf
    mo1, _, stable, _ = mf_elec.stability(return_status=True)
    cyc = 0
    while (not stable and cyc < 10):
        log.note('Try to optimize orbitals until stable, attempt %d' % cyc)
        dm1 = mf_elec.make_rdm1(mo1, mf_elec.mo_occ)
        mf = mf.run(dm1)
        mo1, _, stable, _ = mf_elec.stability(return_status=True)
        cyc += 1
    if not stable:
        log.note('Stability Opt failed after %d attempts' % cyc)
    return mf

def main():

    input_fname = sys.argv[1]

    with open(input_fname, 'r') as f:
        lines = f.readlines()
        reading_methods = False
        reading_name = False
        reading_charge_spin = False
        reading_xyz = False
        method_found = False
        grid_found = False
        xc = None
        basis = None
        charge = 0
        spin = 0
        atom_grid = (99, 974)
        symbols = []
        positions = []
        need_force = False
        need_hessian = False
        need_opt = False
        opt_ts = False
        unit = 'ang'
        masses = []
        for line in lines:
            line_cp = line
            line = line.split()
            if len(line) > 0 and line[0][0] == '#':
                reading_methods = True
            if reading_methods:
                if 'force'.casefold() in line_cp.casefold():
                    need_force = True
                    print('Calculating force')
                if 'freq'.casefold() in line_cp.casefold():
                    need_force = True
                    need_hessian = True
                    print('Calculating hessian')
                if 'opt'.casefold() in line_cp.casefold():
                    need_force = True
                    need_opt = True
                    print('Optimizing geometry')
                    for seg in line:
                        if 'opt'.casefold() in seg.casefold():
                            options = seg.split('(')[-1].split(')')[0].split(',')
                            for x in options:
                                if 'ts'.casefold() == x.casefold():
                                    opt_ts = True
                                    print('Searching for TS')
                if 'unit'.casefold() in line_cp.casefold():
                    for seg in line:
                        if 'unit'.casefold() in seg.casefold():
                            unit = seg.split('=')[1]
                            if unit.upper().startswith('AU'):
                                unit = 'bohr'
                if len(line) == 0:
                    reading_methods = False
                    reading_name = True
                    continue
                if not method_found:
                    # can start with #xc/basis or #p xc/basis
                    if '/' in line[0]:
                        seg = line[0].split('#')[1].split('/')
                        xc = seg[0]
                        basis = seg[1]
                        method_found = True
                    elif len(line) > 1 and '/' in line[1]:
                        seg = line[1].split('/')
                        xc = seg[0]
                        basis = seg[1]
                        method_found = True
                    else:
                        print(lines, file=sys.stderr)
                        raise RuntimeError(input_fname+': Where is xc/basis info?')
                if not grid_found:
                    # find grid info
                    for seg in line:
                        if 'grid'.casefold() in seg.casefold():
                            grid = seg.split('=')[-1].split(')')[0]
                            if 'superfine' in grid.lower():
                                atom_grid = {
                                            'H' : (175, 974),
                                            'C' : (250, 974),
                                            'N' : (250, 974),
                                            'O' : (250, 974),
                                            'F' : (250, 974),
                                            'Cl' : (250, 974),
                                        }
                            else:
                                if len(grid) < 5:
                                    print(lines, file=sys.stderr)
                                    raise RuntimeError(input_fname+': Grid specification '+
                                                       grid+' seems to be wrong')
                                atom_grid = (int(grid[:-3]), int(grid[-3:]))
                            print('Grid read:', atom_grid)
                            grid_found = True
            if reading_name:
                if len(line) == 0:
                    reading_name = False
                    reading_charge_spin = True
                    continue
            if reading_charge_spin:
                if len(line) < 2:
                    print(lines, file=sys.stderr)
                    raise RuntimeError(input_fname+
                                       ': Line does not have charge and spin info')
                charge = int(line[0])
                spin = int(line[1]) - 1
                reading_charge_spin = False
                reading_xyz = True
                continue
            if reading_xyz:
                if len(line) == 0:
                    reading_xyz = False
                    break
                # The hydrogen exchange decks also use one- and two-atom Z-matrices.
                if len(line) == 1 and not symbols:
                    line += ['0', '0', '0']
                elif len(line) == 3 and len(symbols) == 1 and line[1] == '1':
                    line = [line[0], '0', '0', line[2]]
                if len(line) < 4:
                    print(lines, file=sys.stderr)
                    raise RuntimeError(input_fname+
                                       ': Line does not have symbol + xyz info')
                if '(' in line[0]:
                    symbol = line[0].split('(')[0]
                    nuc_settings = line[0].split('(')[1].split(')')[0].split(',')
                    for x in nuc_settings:
                        if 'iso'.casefold() in x.casefold():
                            mass = float(x.split('=')[1])
                            masses.append(mass)
                else:
                    symbol = line[0]
                    masses.append(0.0) # no Iso is specified, keep a note of that
                if is_int(symbol):
                    symbol = ELEMENTS[int(symbol)]
                symbols.append(symbol)
                positions.append((float(line[1]), float(line[2]), float(line[3])))

        running_cneo = (len(sys.argv) >= 3 and 'neo'.casefold() in sys.argv[2].casefold()) # keyword cneo
        dft_ene_only = (len(sys.argv) >= 3 and 'ene'.casefold() in sys.argv[2].casefold()) # keyword dftene/dft_ene
        if dft_ene_only: # This run is a supplemental run to provide dft energy to cneo calculations
            if need_opt:
                raise RuntimeError('DFT ene runs should not occur in geometry optimization runs. '+
                                   'Use CNEO optimized geometry to get DFT energies.')
            need_force = False
            need_hessian = False

        if xc is None or basis is None:
            print(lines, file=sys.stderr)
            raise RuntimeError(input_fname+': No xc/basis info')
        if len(symbols) == 0 or len(positions) == 0:
            print(lines, file=sys.stderr)
            raise RuntimeError(input_fname+': xyz is empty')
        print('Input geometry:', symbols, positions)
        print('Isotope mass (0 means default mass):', masses)
        if 'H' not in symbols:
            running_cneo = False
        atom_pyscf = []
        for symbol, xyz, mass in zip(symbols, positions, masses, strict=True):
            # Isotope labels select nuclear masses in the Yang group PySCF fork.
            if running_cneo and symbol == 'H':
                if abs(mass-2.0) < 0.02:
                    symbol = 'H+'  # D
                elif abs(mass-0.11) < 0.02:
                    symbol = 'H*'  # Mu
                elif abs(mass-4.11) < 0.02:
                    symbol = 'H#'  # HeMu
                elif abs(mass-1.0) >= 0.02 and abs(mass) >= 0.02:
                    raise ValueError(f'Unrecognized hydrogen isotope mass {mass}')
            atom_pyscf.append([symbol, list(xyz)])
        print('Pyscf atom:')
        for x in atom_pyscf:
            print(x)

        if xc.casefold() == 'M08-HX'.casefold() or \
                xc.casefold() == 'M08HX'.casefold() or \
                xc.casefold() == 'M08_HX'.casefold():
            xc = 'HYB_MGGA_X_M08_HX, MGGA_C_M08_HX'
        print('Unit:', unit)
        print('Basis:', basis)
        print('Charge:', charge)
        print('Spin:', spin)
        print('Functional:', xc)
        print('Grid to be used:', atom_grid)
        if basis.lower() == 'gen':
            if not any(x.strip().lower() == '@mg3s.gbs' for x in lines):
                raise ValueError("Only GEN with @mg3s.gbs is supported")
            basis = 'MG3S'
        # read MG3S basis
        if basis.casefold() == 'MG3S'.casefold():
            print('Reading MG3S basis for H, C, N, O, and F.')
            basis = {
                        'H' : parse_gaussian.load(MG3S, 'H'),
                        'C' : parse_gaussian.load(MG3S, 'C'),
                        'N' : parse_gaussian.load(MG3S, 'N'),
                        'O' : parse_gaussian.load(MG3S, 'O'),
                        'F' : parse_gaussian.load(MG3S, 'F'),
                        'Cl' : parse_gaussian.load(MG3S, 'Cl'),
                    }
        epc = '17-2' if running_cneo and sys.argv[2].lower() == 'cneo-epc' else None
        mf = make_mf(atom_pyscf, charge, spin, unit, basis, xc, atom_grid, running_cneo, epc)
        gradient = None
        hessian = None
        mf.scf()
        if spin != 0:
            mf = stable_opt_internal(mf)
        if need_force or need_opt:
            grad_obj = gradients(mf, epc)
            gradient = grad_obj.kernel()
        if need_opt:
            iiter = 0
            if spin != 0:
                niter = 5
            else:
                niter = 1
            minimum_tol = 2e-6 if epc else 1e-6
            threshold = minimum_tol
            while abs(gradient).max() > threshold and iiter < niter:
                if epc:
                    threshold = 5e-6
                iiter += 1
                if iiter > 1:
                    print('stability is an issue, go back')
                if opt_ts:
                    mf.reset(optimize_ts(grad_obj, 4e-6 if epc else 1e-6, numerical=bool(epc)))
                else:
                    mol_eq = grad_obj.optimizer(solver='geomeTRIC').kernel({'convergence_gmax':minimum_tol})
                    mf.reset(mol_eq)
                print("Optimized geo:")
                print(mf.mol.atom_coords(unit='Angstrom'))
                mf.scf()
                if spin != 0:
                    mf = stable_opt_internal(mf)
                grad_obj = gradients(mf, epc)
                gradient = grad_obj.kernel()
        if running_cneo:
            if not mf.converged:
                raise RuntimeError("SCF did not converge")
            if need_opt and abs(gradient).max() > threshold:
                raise RuntimeError("Geometry optimization did not converge")
        if need_hessian:
            if epc:
                hessian = epc_hessian(grad_obj, symbols)
            else:
                hessian = mf.Hessian().set(grid_response=True).kernel()
        with open('Test.FChk', 'w') as f2:
            f2.writelines(['Number of atoms                            I                ',
                           str(mf.mol.natm), '\n'])
            f2.writelines(['Charge                                     I                ',
                           str(charge), '\n'])
            f2.writelines(['Multiplicity                               I                ',
                           str(spin+1), '\n'])
            f2.writelines(['Total Energy                               R     ',
                           str(mf.e_tot), '\n'])
            coords = mf.mol.atom_coords().ravel()
            f2.writelines(['Current cartesian coordinates              R   N=          ',
                           str(coords.size), '\n'])
            for i in range(0, coords.size, 5):
                line = []
                for j in range(i, i+5):
                    if j < coords.size:
                        line.append(str(coords[j]))
                        line.append(' ')
                if len(line) > 0:
                    if line[-1] == ' ':
                        line.pop()
                    line.append('\n')
                    f2.writelines(line)
            if gradient is not None:
                print("Gradient:")
                print(gradient)
                gradient = gradient.ravel()
                f2.writelines(['Cartesian Gradient                         R   N=          ',
                               str(gradient.size), '\n'])
                for i in range(0, gradient.size, 5):
                    line = []
                    for j in range(i, i+5):
                        if j < gradient.size:
                            line.append(str(gradient[j]))
                            line.append(' ')
                    if len(line) > 0:
                        if line[-1] == ' ':
                            line.pop()
                        line.append('\n')
                        f2.writelines(line)
            if hessian is not None:
                natm = hessian.shape[0]
                hess = []
                for i in range(natm):
                    for x in range(3):
                        for j in range(i):
                            hess.append(hessian[i,j,x,:])
                        for y in range(x+1):
                            hess.append(hessian[i,i,x,y])
                hess = np.concatenate(hess, axis=None)
                f2.writelines(['Cartesian Force Constants                  R   N=          ',
                               str(hess.size), '\n'])
                for i in range(0, hess.size, 5):
                    line = []
                    for j in range(i, i+5):
                        if j < hess.size:
                            line.append(str(hess[j]))
                            line.append(' ')
                    if len(line) > 0:
                        if line[-1] == ' ':
                            line.pop()
                        line.append('\n')
                        f2.writelines(line)

if __name__=='__main__':
    main()
