# Reproducing CNEO transition state theory

Zehua Chen, Jingjing Zheng, Donald G. Truhlar and Yang Yang, [Constrained Nuclear-Electronic Orbital Transition State Theory Using Energy Surfaces with Nuclear Quantum Effects](https://doi.org/10.1021/acs.jctc.4c01521), J. Chem. Theory Comput. (2025). See Sections 5.1–5.5.

This repository contains the calculation inputs, Polyrate and Gaussrate patches, PySCF interface and analysis scripts for D + H₂, H + D₂, CH₄ + OH and CD₄ + OH. Gaussrate uses PySCF by default for both CNEO and conventional DFT. The published conventional calculations used Gaussian 16, which remains an option for DFT and is required here for CCSD(T) and HDCPT2. See [AGENTS.md](../AGENTS.md) for patch details and optional debug builds.

## 1. Prepare a private working directory

Run the commands from the repository root with Bash on Linux. Create the scratch parent first if needed. Reuse the work path across allocations on the same machine.

```bash
umask 077
mkdir -p "$HOME/scratch"
work=$(mktemp -d "$HOME/scratch/cneo.XXXXXXXX")
export TMPDIR="$work" PYSCF_TMPDIR="$work"
sha256sum -c paper/inputs.sha256
ulimit -s unlimited
```

Use the active PySCF environment and executables from the [single-reaction guide](../README.md). Run all commands from the repository root. These batch jobs use the published method settings, including the SRP frequency scales. The CNEO epc frequency calculations also require ASE. Use the main runner for new method experiments.

PySCF saddle searches default to geomeTRIC. To use the original QSDopt searches, enable the [QSDopt extension](https://github.com/pyscf/qsdopt) and set `export TS_OPTIMIZER=qsdopt` before the runs. Unset it to restore geomeTRIC. Gaussian jobs use their own optimizers.

For Gaussian jobs initialize [Gaussian 16](https://gaussian.com/gaussian16/) (C.01 in this work) with g16 on PATH. Allow up to 32 cores and 10 GB of Gaussian memory plus overhead.

## 2. Run and extract

The following workflow runs without Gaussian. Each command creates a new directory. Complete the CNEO and DFT calculations before running MSTor. The original `g16_*` input directory names are retained for both DFT backends.

```bash
./paper/run.sh cneo "$work/cneo"       # 8 CNEO rate jobs
./paper/run.sh dft "$work/dft"         # 12 conventional DFT rate jobs
./paper/run.sh mst "$work/mst" "$work/cneo" "$work/dft"
python3 paper/extract.py "$work/cneo" "$work/dft" "$work/mst" "$work/results"
python3 paper/combine.py "$work/results"
```

The [preparation script](prepare.py) reads the saved saddle checkpoints from the two run directories. It fills the MSTor geometry and energy placeholders in `.inp.in` templates and writes `hess.dat`. To move calculations between machines, preserve the directory structure and `TS.FChk` files. HDCPT2 also needs `R1.FChk` and `R2.FChk` from the standard eclipsed DFT jobs. If you omit the run directories, the runner looks for sibling directories named `cneo` and `dft`.

**Read `$work/results/combined.csv`** for 25 rate curves in cm³ molecule⁻¹ s⁻¹ and seven dimensionless kinetic isotope effects at 40 temperatures. The same directory holds individual contributions in `raw.csv` and `conventional.csv`, CNEO sums in `rates.csv`, scaled reactant frequencies in `modes.csv` and eight XYZ paths.

### Optional Gaussian and profile calculations

To switch DFT to Gaussian 16, set `export DFT_BACKEND=g16` before running `dft` or `500K`. Use new output directories when switching. Set `DFT_BACKEND=pyscf` to return to the default. CNEO always uses PySCF.

```bash
./paper/run.sh 500K "$work/free"          # D + H₂ profiles, CNEO and DFT

# These jobs require Gaussian 16 and can run on a separate machine.
./paper/run.sh hdcpt2 "$work/anharmonic" "$work/dft"
./paper/run.sh cc500K "$work/ccfree"      # D + H₂ profile, CCSD(T)
./paper/run.sh cc "$work/cc"              # two CCSD(T) rate jobs
python3 paper/extract.py "$work/cneo" "$work/dft" "$work/mst" "$work/full" --cc "$work/cc"
python3 paper/combine.py "$work/full"
```

The full table contains 31 rate curves and seven isotope effects. For an all-Gaussian conventional run, `./paper/run.sh g16 "$work/g16"` runs DFT and CCSD(T) together. Use `"$work/g16"` in place of `"$work/dft"` for MSTor, HDCPT2 and extraction, and omit `--cc`.

The 500 K run replaces 505.18134715025906 K in both temperature lists. For Figures 5 and 7, the extractor takes geometries from the CNEO and harmonic DFT SRP rate jobs. The official notebook uses the XYZ files distributed with the SI.

The launcher maps .dat to poly.fu5 and .70–.75 to esp.fu70–75. It sets NOGRRESTART in the working copy. Gaussrate invokes `shuttle` and reads `Test.FChk`. Inspect convergence and the transition-state imaginary mode. See the [bridge notes](../bridge/README.md) for PySCF, epc17-2 and regenerating MSTor inputs.

## 3. Locate results in the calculations

Cell numbers are zero-based in the downloaded notebook. Inputs are grouped by reaction under `inputs/`.

| Cells | Inputs or SI source | Quantity |
|---|---|---|
| 7–10, 14–17 | `H2+D/cneo_mn15_superfine` for 9 and 16, sibling g16_CC_freq_scale_HHOOK and g16_mn15_superfine_0.976 for 7–8 and 14–15 | D + H₂ reaction profile, 500 K free energy and rates |
| 22–25 | `D2+H/cneo_mn15_superfine` for 24, sibling g16_CC_freq_scale and g16_mn15_superfine_0.976 for 22–23 | H + D₂ rates |
| 29–33 | Methane reactant modes, HDCPT2 inputs and SI literature | Frequencies, harmonic and anharmonic ZPE, SRP factors |
| 41–47 | `CH4+OH/cneo_{eclipsed,staggered}_superfine_harmonic` for 43–44, suffix `_epc` for 45–46 | CH₄ + OH standard and epc17-2 rates |
| 48–50 | Notebook numerical derivative and spline | Activation energy from −R d ln k / d(1/T) |
| 52–56, 58 | `CD4+OH/cneo_{eclipsed,staggered}_superfine_harmonic` for 54–55 | CD₄ + OH rates and CH₄/CD₄ rate ratios |
| 61–65 | Four CNEO paths and four harmonic DFT SRP paths | Distances and C–H/D–O angles, Figures 5 and 7 |

* Read `Forward rates` in `poly.fu6` (also copied as `h3tr1.fu6` or `ch4ohtr7.fu6`). For these CNEO jobs take columns 1, 2 and 5 for T, TST and CVT. The short `poly.fu15` summary rounds more heavily. For conventional jobs take the same columns and column 3 from the first forward TST/SCT and CVT/SCT table. Avoid the SCTnt and reverse tables.
* In the D + H₂ long output find `VMEP` and `Va^G`, then the 500 K `s        delta G` table in the separate run. For methane, `bridge/extract_xyz.py` emits nonzero path frames in calculation order and appends to its destination. The extractor uses a fresh file, adds the optimized saddle in Å and sorts by s. The notebook uses a placeholder V = 0 at s = 0. The XYZ comment coordinate is in bohr. Multiply s by 0.529177249 for Å.
* Read CH₄, CD₄ and OH frequencies from the first reactant `Mode` tables in the eclipsed jobs.
* The G16 launcher calls g16 on standard input, uses FCHK in the routes and expects Test.FChk. Hydrogen exchange uses CCSD(T)/aug-cc-pVTZ (0.987, Force(EnOnly) and IOP(2/18=9) on the relevant Hessian routes) and MN15/MG3S (0.976). Preserve each .70–.75 deck and isotope mass map. Conventional jobs retain ZPE and use SCT.
* The HDCPT2 runner fills the Gaussian templates from the 0.973 DFT geometries and runs m08hx.gjf first, then mpw1k.gjf in the same directory. Keep m08hx.chk for ReadDifferentHarmonic. The second job uses MPWPW91 with IOp(3/76=0572004280) and PT2Model=HDCPT2. In mpw1k.log read the cm⁻¹ Harmonic and Total Anharm entries under Anharmonic Zero Point Energy. Multiply their anharmonic/harmonic ratio by 0.984 for each TS and round to three decimals.

### MSTor frequency scaling

MSTor applies the `freqscale` in `$GENERAL` to the whole run. CNEO can pair the two conformers because they share a scale. The DFT SRP factors differ by conformer, so each needs a separate run. The standard DFT jobs use the same separate layout for consistency.

| Calculation | Eclipsed | Staggered |
|---|---:|---:|
| CNEO, including epc17-2 | 1.0 | 1.0 |
| Standard DFT | 0.973 | 0.973 |
| CH₄ + OH DFT SRP | 0.952 | 0.939 |
| CD₄ + OH DFT SRP | 0.983 | 0.964 |
| CD₄ + OH with CH₄ SRP factors for the isotope-effect comparison | 0.952 | 0.939 |

At each temperature, sum **kᵢ × SS-Tᵢ / SS-HOᵢ** over conformers for each rate theory. SS-T includes the conformer’s relative-energy weight. Evaluate SS-HO at zero relative energy so that the weight survives division.

* **CNEO.** The paired templates are in `CH4+OH/cneo_mstor`, `CH4+OH/cneo_epc_mstor` and `CD4+OH/cneo_mstor`. Read both SS-T values and the lower-energy SS-HO from `mstor.out`. The runner records the conformer order in `order.txt` and generates `reference/mstor.out` for the higher-energy SS-HO.
* **Conventional DFT.** In each `g16_m08hx_*_harmonic` directory, the two inputs share `hess.dat` and the same conformer-specific scale. Read SS-HO from `mstor.out` (`mtor 3`, zero energy) and SS-T from `mstor_ms.out` (`mtor 6`). The energy offset for each conformer comes from the two standard DFT saddle energies for that isotope. All SRP runs use this same electronic energy difference. For each SRP contribution multiply the rate by the reactant ratio qvib(SRP)/qvib(0.973) before summing, following cells 39, 41–42 and 52–53. The paths use RODS, modified Page–McIver integration, 1 amu scaling, 0.002 Å steps and Hessians every ninth step.

## 4. Get the official SI and reproduce the plots

The [ACS guide](https://doi.org/10.1021/acs.jctc.4c01521.s001) and [ACS ZIP](https://doi.org/10.1021/acs.jctc.4c01521.s002) contain the instructions, notebook and paths. The downloader checks both files by SHA-256. Plotting requires NumPy, SciPy, Matplotlib and SymPy.

```bash
python3 paper/si.py "$work/si"
# Optional. Execute the publisher's notebook using its published data.
python3 paper/si.py "$work/si" --plots > "$work/notebook.txt"
```

Open `$work/si/ipynb_SI/CNEO-TST.ipynb` from its own directory for interactive use. The original requests LaTeX. The headless runner disables external TeX, saves both additional frequency plots, and exports `SI-rates.csv` (including KIEs) and `SI-Ea.csv` (kcal/mol) beside the PDFs under `$work/si/plots/ipynb_SI/`. Use a new plots directory. Compare the rate columns by name with `combined.csv`. Experimental and literature data come from the SI.

## Attribution

**Example credit.** The methane inputs were adapted from the University of Minnesota Gaussrate 17-B `testrun/ch4oh/ch4ohtr7` example. Comparing the original in gaussrate17-B.tar.xz and the selected CH₄ eclipsed .dat after whitespace normalization gives 93 matching lines out of 116 original nonblank lines, including 58 consecutive lines. The atom map, transferred H at position 3, OH doublets with a 0.000637887 hartree splitting and forward symmetry factor 12 are shared. Changes include geometries, method, grid, nonlinear 2–3–6 bend, redundant torsions, path extent, temperature grid and NOZPE. The H₃ decks retain the Gaussrate h3tr1 naming. Credit the original programs and the paper when reusing this work. See the [upstream Apache License](../licenses/Gaussrate-LICENSE.txt) for the Gaussrate material. No third-party executables or complete upstream source trees are included.
