# CNEO-TST with PySCF and Polyrate

Calculate chemical reaction rate constants using constrained nuclear-electronic orbital transition state theory (CNEO-TST) with PySCF and Polyrate.

This repository provides a PySCF interface to Gaussrate, patches to Polyrate and Gaussrate for CNEO calculations, and example workflows for TST and canonical variational transition state theory (CVT). It also supports conventional DFT calculations.

Start with [one reaction](#run-one-reaction) or use the [inputs and workflows from the original CNEO-TST publication](paper/README.md).

## Run one reaction

PySCF optimizes the stationary points. Polyrate computes the TST rate for each transition structure, eclipsed and staggered. MSTor supplies the torsional corrections applied before summing the two contributions. This workflow skips reaction-path integration. It generates `hess.dat`, saddle geometries and relative energies from the current calculation. See [checkpoint handling](bridge/README.md#from-a-checkpoint-to-mstor).

Use a compute allocation with the [Yang group PySCF](https://github.com/theorychemyang/pyscf) environment active, including `pyscf.neo` and [geomeTRIC](https://github.com/leeping/geomeTRIC). Set the absolute paths to patched Gaussrate and MSTor. See [building Gaussrate](#building-gaussrate) for the one-time build.

```bash
export GAUSSRATE=/absolute/path/to/gaussrate.exe
export MSTOR=/absolute/path/to/mstor.exe
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1
mkdir -p "$HOME/scratch"
work=$(mktemp -d "$HOME/scratch/cneo.XXXXXXXX")
./run.sh CH4+OH "$work/ch4"
```

The default temperature is **298.15 K**. The last column of `$work/ch4/rates.csv`, **TST_MSTor**, is the forward rate in cm³ molecule⁻¹ s⁻¹. The runner also prints it. Each calculation needs a new output directory. Set `PYTHON` to a Python executable if your environment uses a different command from `python3`.

```bash
./run.sh CD4+OH "$work/cd4" --temperatures 250 298.15 350 500
```

To change the PySCF setup, edit `make_mf` in [bridge/g16_to_pyscf.py](bridge/g16_to_pyscf.py).

## Transition-state search

PySCF uses geomeTRIC for minima and saddle points by default. The saddle search starts with a PySCF Hessian. To use the original [QSDopt](https://github.com/pyscf/qsdopt) saddle search, enable that extension and select it explicitly.

```bash
./run.sh CH4+OH "$work/ch4-qsd" --ts-optimizer qsdopt
```

The runner stops if the selected optimizer reports nonconvergence. Check the optimizer output in each conformer’s `console` and `pyscf.log` before retrying.

## Check the calculation

**You are responsible for checking SCF convergence.** The PySCF bridge deliberately allows some steps to continue when a tight tolerance is narrowly missed. It checks final SCF convergence for CNEO, but conventional DFT lacks that check. Open-shell orbital stability failures can also be logged without stopping either workflow.

* Review `eclipsed/pyscf.log` and `staggered/pyscf.log` for SCF and stability warnings before using the rates. For unattended runs, add checks in [the bridge](bridge/g16_to_pyscf.py) that enforce your acceptance criteria.
* In each `poly.fu6` check the saddle’s imaginary mode, the transfer geometry and the forward TST table. Confirm the two optimizations reached distinct torsional structures.
* `TS.FChk` holds the seven-atom Hessian used in `pair/hess.dat`. The runner builds `pair/mstor.inp` and `pair/hess.dat` in order of increasing saddle energy. Inspect the energy gap in kcal/mol and the corresponding `mstor.out` tables.
* Check for `ZPE is disabled` in the CNEO output. Polyrate uses `NOZPE` to avoid adding harmonic zero-point energy again.

## Why the MSTor inputs differ

MSTor applies one `freqscale` in `$GENERAL` to every structure in a run. **CNEO** uses 1.0 for both transition structures, so they can share one input. **Conventional DFT with SRP** uses a different frequency scale for each structure. For CH₄ + OH, the eclipsed structure needs 0.952 and the staggered structure needs 0.939. A paired run would apply the same factor to both. The DFT workflow therefore keeps separate MSTor inputs in each conformer directory, including the standard 0.973 runs for consistency.

The extra CNEO run in `pair/reference/` serves a different purpose. Each correction in `rates.csv` divides the torsional partition function (SS-T) by the harmonic partition function (SS-HO) evaluated at zero relative energy. The paired run supplies both numerators and the denominator for structure 1. For structure 2, using the paired SS-HO would cancel its Boltzmann weight in the ratio. The runner therefore recalculates its SS-HO at zero relative energy, then sums the two corrected TST rates.

## Building Gaussrate

Configure [Polyrate 17-C](https://comp.chem.umn.edu/polyrate/) and then [Gaussrate 17-B](https://comp.chem.umn.edu/gaussrate/) in its `gaussrate17-B` subdirectory for a serial build. Obtain [MSTor 2023](https://comp.chem.umn.edu/mstor/) separately. The script checks the original sources, patches a new copy and builds with GNU Fortran, LAPACK and BLAS.

```bash
./build.sh /absolute/path/to/configured/polyrate17 "$HOME/cneo-build"
export GAUSSRATE="$HOME/cneo-build/exe/gaussrate.exe"
```

See [AGENTS.md](AGENTS.md) for the source checks, compiler options and optional debug patches.

## Paper and attribution

The [paper workflow](paper/README.md) covers CVT, hydrogen exchange, conventional DFT, CCSD(T), epc17-2, anharmonic corrections, isotope effects and the official supporting information. It also explains how to run the full temperature grid.

The methane inputs adapt the University of Minnesota Gaussrate 17-B `testrun/ch4oh/ch4ohtr7` example. They retain its atom mapping, OH doublets and forward symmetry factor. Changes include the geometry, electronic method, grid, internal coordinates and CNEO treatment. The [Gaussrate license](licenses/Gaussrate-LICENSE.txt) accompanies the upstream material.

Zehua Chen, Jingjing Zheng, Donald G. Truhlar and Yang Yang, [Constrained Nuclear-Electronic Orbital Transition State Theory Using Energy Surfaces with Nuclear Quantum Effects](https://doi.org/10.1021/acs.jctc.4c01521), J. Chem. Theory Comput. (2025). See Sections 5.1–5.5.

## License

The [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE) covers original contributions to this repository. Third-party material retains its upstream terms, including the [Gaussrate license](licenses/Gaussrate-LICENSE.txt).
