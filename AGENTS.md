# Agent guide for CNEO TST

Read [README.md](README.md) for the software links, cases, output columns and scientific interpretation. The release is a single snapshot. All paths below start at the repository root. Use a new private scratch directory for runs and temporary files. Treat inputs as immutable.

Run calculations and numerical tests on compute nodes only. On Slurm use an allocation or srun. Keep routine tests to one small case with a one-minute time limit. Keep temporary files in a private scratch directory.

## Primary workflow

Use geomeTRIC for PySCF saddle searches by default. Keep QSDopt optional and explicitly selected. Use `./run.sh CH4+OH NEW_DIR` or `./run.sh CD4+OH NEW_DIR` with the installed PySCF environment. For method experiments edit `make_mf` in [bridge/g16_to_pyscf.py](bridge/g16_to_pyscf.py). Preserve the reference inputs. Keep TST-only mode, NOCVT and NOZPE. Confirm the new calculation supplies each saddle Hessian, the paired energy gap and the correct isotope masses. Use the [paper workflow](paper/README.md) for batch reproduction.

## Preserve MSTor frequency scales and energy references

* MSTor reads one `freqscale` per run from `$GENERAL`. Keep CNEO structures paired (`nstr 2`, `mtor 6`) because both use 1.0.
* Keep DFT conformers separate (`nstr 1`). SRP requires different scales for the eclipsed and staggered saddles. Merging them would overwrite one of the two scales. Check that `mstor.inp` and `mstor_ms.inp` both match the conformer’s Polyrate `FREQSCALE`. The standard 0.973 jobs follow the same layout for consistency. See the [scale table](paper/README.md#mstor-frequency-scaling).
* Verify each factor as SS-T at the conformer’s relative energy divided by SS-HO at zero relative energy. In CNEO, take both SS-T values and the first SS-HO from the pair. Generate the second SS-HO in `reference/` to avoid cancelling its Boltzmann weight. Store only paired CNEO inputs. For DFT, take SS-HO from `mstor.out` and SS-T from `mstor_ms.out`.

## Upstream and patch order

1. Obtain Polyrate 17-C and Gaussrate 17-B from Minnesota. The archived releases used for comparison are listed below. Configure Polyrate first and install Gaussrate inside it as gaussrate17-B. Select the serial build, which adds the GREXE target in src/Makefile.
2. Run `./build.sh "$POLY" "$work/build"`. It copies Fortran sources to a new directory and stages the five Gaussrate files from gaussrate17-B/source in src. It checks the eight affected source hashes against [base.sha256](patches/base.sha256). If any differ, inspect the version and whether local edits were already applied. Avoid forcing hunks. In particular Gaussrate configure recopies hooks_gr.F and can erase a patch applied too early.
3. The script runs `git apply --check` and `git apply` on [production.patch](patches/production.patch) from the staged root. For manual use, run those same commands with absolute patch paths after staging.
4. Build serially in src. The wrapper appends `$(LDLIBS)` to the GREXE link recipe and supplies F77C and CC as make overrides. This replaces the original site's hard-coded compiler and library locations. The tested build used gfortran 13.2.0 -std=legacy, gcc and LP64 LAPACK/BLAS. The historical compiler version is unknown. For the original sequential MKL choice set `LDLIBS="-L$MKLROOT/lib/intel64 -lmkl_gf_lp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl"` and expose the corresponding runtime libraries. Preserve object-before-library order and avoid integer-size promotion. The old code emits some legacy argument-rank warnings. Rebuild in a new directory when changing flags.
5. Check the serial executable at build/exe/gaussrate.exe with the README workflow. The distributed Polyrate and Gaussrate source trees stay untouched. Only the installed copy in src is used by this build.

| Distribution archive | SHA-256 |
|---|---|
| polyrate17C_20190728_withSSQRRK_20190110.tar.gz | `6624f18daa38ead68f9590e9c1c33c27467450b9b2e6ab880db74009f0b9528e` |
| gaussrate17-B.tar.xz | `c36f0f17e7e5b4ca6dd0f8a24274fa0babc57be92b3ba4f9b40dfc6c620c1195` |

### What changes

* aamod.f90 and interface.F add izpe, default enabled, and parse NOZPE under *GENERAL. The interface also corrects the SDEBG2 error label. Check for `ZPE is disabled` in CNEO output and its absence in conventional runs.
* polyrr.F and polysz.F cancel harmonic zero-point terms in the free energy calculation and prevent their addition to the adiabatic energy where appropriate. Retain thermal vibrational terms. Never add NOZPE to conventional, CCSD(T) or MSTor inputs.
* energetics.F restores DX after derv24. intbsv2.F uses the correct leading dimension, LAPACK DGESDD and BLAS DSCAL/DGEMM for the MTINV2 pseudoinverse. Preserve the existing singular-value threshold. The active caller in intbsv1.F is distinct from a commented alternative to MATINV.
* hooks_gr.F routes the saddle through optimization, prints isotope masses in generated calculator requests and stops scanning a completed Hessian record once the required data have been found. The shared PySCF and Gaussian shuttle lives in bridge/. The original shared cluster paths and destructive job cleanup have been replaced by isolated case directories.

### Optional diagnostics

```bash
F77C='gfortran -g -std=legacy' ./build.sh "$POLY" "$work/debug" matrix-debug rate-debug
GAUSSRATE="$work/debug/exe/gaussrate.exe" ./run.sh CH4+OH "$work/debug-free"
grep -m 3 'PREFAC=' "$work/debug-free/eclipsed/poly.fu6"
```

Either patch can be selected alone. [matrix-debug.patch](patches/matrix-debug.patch) restores the VECCON, MTINV2, singular value and inverse checks. It writes large arrays and uses scratch storage. [rate-debug.patch](patches/rate-debug.patch) recovers the temporary polyrr.F writes of T, PREFAC, DG, RT and C0. In the tested GNU build unit 6 goes to poly.fu6, including the WRITE(*) lines. Both patches compiled together and emitted diagnostics. Keep them out of production.

## Run checks

* Check SCF convergence and orbital stability in each `pyscf.log` before accepting rates. The bridge deliberately tolerates some missed thresholds to avoid aborting a run over a small residual. Only CNEO enforces final SCF convergence, and either PySCF workflow can continue after a stability warning. Flag unresolved failures to the user. For unattended runs, apply the user's acceptance criteria explicitly.
* Default DFT uses PySCF RKS/UKS. Preserve conventional ZPE and SCT with either backend. Only CNEO uses NOZPE. Keep CCSD(T) and HDCPT2 on Gaussian.
* Use the current Yang group PySCF fork. Check the [bridge notes](bridge/README.md) before changing epc or Hessian handling.
* A Fortran STOP can return success after an error. Check the long output terminator, ZPE setting, forward tables and MSTor completion. Preserve the isotope masses, ordering and temperature grid.
* For the paper only, run paper/extract.py then paper/combine.py as shown in paper/README.md. Expect 40 rows, 25 rates (31 with CCSD(T)) and seven KIEs. For comparison, paper/si.py --plots executes the downloaded notebook and writes SI-rates.csv. Match temperatures and column names.
* Keep generated outputs, restarts, SI downloads, binaries and job logs outside the repository. Track starting geometries, method parameters and `.in` templates. Generate `hess.dat`, optimized geometries and energy offsets from fresh checkpoints. Preserve the unit 75 saddle and first seven-atom Hessian before the path replaces `Test.FChk`. The epc Hessian comes from the separate numerical frequency step. See [checkpoint handling](bridge/README.md#from-a-checkpoint-to-mstor).
