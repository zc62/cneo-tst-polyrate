# PySCF interface

`shuttle` passes the Gaussrate request and one of `cneo`, `cneo-epc` or `dft` to [g16_to_pyscf.py](g16_to_pyscf.py). It saves pyscf.log and fchk.log. With the Gaussian backend the same shuttle calls g16 directly. CNEO treats H/D quantum mechanically with PB4F1. Conventional DFT uses RKS or UKS, with isotope masses handled by Polyrate. Both use MN15/MG3S for hydrogen exchange and M08-HX/MG3S for methane. The DFT reader maps `GEN` with `@mg3s.gbs` to the bundled PySCF basis and accepts the single-atom and diatomic Z-matrix forms used here. The SuperFine grid has 175 radial shells on H and 250 on C/O with 974 angular points before pruning. SCF convergence targets are 1e−11 for energy and 1e−7 for the gradient.

Edit `make_mf` in that script to change the PySCF setup. Preserve the isotope labels and input units.

## MG3S basis

See the University of Minnesota [basis set downloads](https://comp.chem.umn.edu/basissets/basis.cgi) for MG3S (MG3 semidiffuse). The Gaussian decks use [mg3s.gbs](mg3s.gbs). The PySCF reader uses [mg3s_for_pyscf.gbs](mg3s_for_pyscf.gbs), which removes the leading hyphens on the element headers and retains the same exponents and coefficients.

## Saddle search

[ts_optimizer.py](ts_optimizer.py) calls the PySCF geomeTRIC solver with `transition=True`. Standard CNEO and conventional PySCF DFT supply an analytic initial Hessian. For epc17-2, geomeTRIC builds the initial Hessian by finite differences of gradients. Select the original QSDopt search with `TS_OPTIMIZER=qsdopt`. Only that selection imports QSDopt. The minima still use geomeTRIC.

## epc17-2

Use `./paper/run.sh cneo` for the reference epc cases. The two CH₄ + OH folders ending in `_epc` select `cneo-epc`. The adapter allows 200 SCF cycles, uses 2e−6 for minima and 4e−6 for the saddle optimization, and applies grid response to electronic XC. The Gaussrate decks use `HESSCAL GHOOK` to differentiate gradients. The paper runner fills `TS.gjf.in` from the optimized `TS-opt.FChk` and runs a separate frequency calculation in `epc_freq/`. Only this step needs [ASE Vibrations](https://ase-lib.org/ase/vibrations/modes.html). It differentiates forces at displacements of ±0.01 Å.

## From a checkpoint to MSTor

Gaussrate replaces `Test.FChk` at every electronic request. The [shuttle](shuttle) keeps the optimized reactants from units 71 and 72 and the optimized saddle from unit 75. For methane with `HESSCAL HHOOK`, it saves the first seven-atom Hessian requested on unit 81 after saddle optimization as `TS.FChk`, before the path starts. In the epc cases, the numerical frequency calculation supplies `TS.FChk`.

Both workflows use [hess.py](hess.py) to read the total energy, Cartesian coordinates and 231 lower-triangular Cartesian force constants for each seven-atom saddle. [mstor.py](mstor.py) writes the Hessian blocks in the same order as the structures in `mstor.inp`. Coordinates are converted from bohr to Å and relative energies from hartree to kcal/mol. The templates preserve the isotope masses. Frequency scaling happens in MSTor.

Keep the calculation directories together with their checkpoints until the downstream steps finish. The last `Test.FChk` in a CVT run can belong to a path point.
