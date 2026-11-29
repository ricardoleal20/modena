# B10 FCC aluminium reference

The first B10 reference domain is elemental FCC aluminium. Use Quantum ESPRESSO 7.6 with the SSSP 1.2 PBE precision PAW pseudopotential for Al. The isolated macOS arm64 binary from conda-forge has SHA-256 `bcee9f494548b1c08121b736cbd0dd307cb75074898476ffebc1f04f6ae460ae`. Use the SSSP file matching MD5 `cfc449ca30b5f3223ec38ddd88ac046d` and SHA-256 `fd7b78921e6d0939095b681c328732668eaefd1dee6882fdbc03be463550cc97`. The identically named copy served by the general QE pseudopotential catalog has different bytes. [Quantum ESPRESSO 7.6](https://github.com/QEF/q-e/releases/tag/qe-7.6) · [Materials Cloud SSSP 1.2](https://archive.materialscloud.org/records/dx741-aqf15)

## Runtime preflight

The first calculation used a four-atom conventional cell at 4.05 Å with one Al displaced by `(0.035, -0.020, 0.010)` Å. The settings were 30/240 Ry, shifted 6³ k-points, Fermi-Dirac smearing with width 0.015 Ry and an SCF threshold of 1e-9 Ry. Both one-rank Open MPI and direct singleton PWscf reached successful completion in eight SCF iterations. The first run reported free energy −158.01694933 Ry and SCF residual below 2.6e-11 Ry. The nonzero first force component was −0.00603229 Ry/Bohr, and compression-positive pressure was −4.10 kbar. Raw decks, output, XML and the exact conda package manifest are retained under `target/b10-evidence/qe76-smoke/` in the primary worktree. These settings are used for the runtime check only.

## Convergence matrix

Use two conventional four-atom cells. The first has an FCC lattice constant of 4.05 Å. The second has a 1% xy shear and the same small first-atom displacement used above. Use spin-unpolarized PBE, a neutral cell, the same 0.015 Ry Fermi-Dirac smearing and half-grid offsets in all three reciprocal directions. Use independent SCF runs with no reused charge density. Record the complete input, output and XML with hashes for both structures and every candidate:

| Case | Wavefunction cutoff (Ry) | Charge cutoff (Ry) | Cubic k-grid | SCF threshold (Ry) |
| --- | ---: | ---: | ---: | ---: |
| High comparison | 60 | 480 | 10³ | 1e-10 |
| Wavefunction | 45 | 480 | 10³ | 1e-10 |
| Charge density | 60 | 360 | 10³ | 1e-10 |
| k-grid | 60 | 480 | 8³ | 1e-10 |
| Coarse k-grid | 60 | 480 | 6³ | 1e-10 |
| SCF threshold | 60 | 480 | 10³ | 1e-8 |

For each row measure its difference from the high comparison for both structures. The limits are 1 meV/atom for the absolute free-energy difference, 0.01 eV/Å for the largest force component and 0.1 GPa for the largest stress component. The coarse k-grid measures sensitivity. Failure at the adjacent resolution identifies an unresolved axis. Validate stress sign and energy-force consistency against two-sided finite differences before using any candidate as a label.

The twelve registered calculations at `686d9f9` completed successfully. Each adjacent-resolution test passed. At 8³ the largest differences from 10³ were 0.1815 meV/atom, 0.001245 eV/Å and 0.07840 GPa across the two structures. At 6³ the free-energy differences reached 7.680 and 7.797 meV/atom, and the perturbed-cell stress difference reached 0.1395 GPa. The raw record is `target/b10-evidence/qe76-convergence-686d9f9/`.

## Combined settings and independent derivatives

Check the combined lower-cost setting of 45/360 Ry, 8³ and SCF threshold 1e-8 Ry against the existing high comparison. Use both structures and the original 1 meV/atom, 0.01 eV/Å and 0.1 GPa limits.

For force and stress use the sheared displaced cell and SSSP PAW settings 45/360 Ry, 8³ and SCF threshold 1e-10 Ry. Compare the first atom's x force to the negative central free-energy derivative at displacements of 0.005 Å and 0.0025 Å. Compare the tensile xx stress to the central affine free-energy derivative divided by cell volume at strain increments 0.002 and 0.001. Both increments must agree with the direct outputs within 0.003 eV/Å and 0.08 GPa respectively. Record an explicit failure if a basis-grid crossing at either increment prevents agreement.

All eleven jobs at `4126d1e` completed. The combined candidate passed both high-reference comparisons. The direct force was −0.152838 eV/Å and the two finite differences were −0.152815 and −0.152813 eV/Å. The direct tensile stress was 0.443254 GPa and the finite differences were 0.437312 and 0.437743 GPa. The raw input, XML, output and verification report are in `target/b10-evidence/qe76-derivatives-4126d1e/`.

The parser retains QE's variational, smeared Helmholtz free energy and the internal energy separately. The forces and stress accompany the free energy. Output forces are in eV/Å and stress in GPa with tension positive. The original QE XML uses Hartree and Bohr and reports compression-positive stress. [PW input documentation](https://www.quantum-espresso.org/Doc/INPUT_PW.html)

## First labelled dataset

`bench/b10_al_dataset.py` freezes 28 independent four-atom configurations and their SHA-256 identities before starting QE. Use the combined 45/360 Ry, 8³, 1e-8 Ry setting for all primary labels. The eight training structures use hydrostatic or shear families. Eight calibration structures use orthorhombic distortion. Eight test structures combine diagonal and shear distortion. Four separate shift cases exercise stronger compression, dilation, shear and displacement. Groups and coordinate-generation seeds are exclusive across splits.

Repeat three selected structures at the high settings to check transfer of the convergence limits to the dataset. Use the large mixed test, compression and large-displacement cases. Preserve failed comparisons and retain candidate or high settings explicitly in every label's provenance. The initial convergence geometries stay separate from the training, calibration and test structures.

## Conservative baseline and uncertainty

Fit a 16-member bootstrap ensemble of radial pair models. Use 18 Gaussian basis functions centered from 2.2 to 5.6 Å, width 0.22 Å, with a smooth 5.8 Å cutoff and a per-atom energy offset. Enumerate all periodic images within the cutoff. Derive force and tensile strain features by differentiating the same free-energy model. Independently check the analytic force and stress features using central differences.

Fit only the training split with weighted ridge least squares. The observable scales are 0.005 eV per atom, 0.04 eV/Å per force component and 0.25 GPa per stress component. Bootstrap whole structures with seed 913 and keep the calibration split external to fitting. Use the maximum component residual relative to ensemble spread as the structure score. Fix nominal joint coverage at 80% and compute the finite-sample conformal quantile across the eight calibration structures. Measure empirical joint coverage and per-structure errors on the separate test and shift splits.

Retain the DFT validation results alongside the model fit. The model is a small-domain aluminium baseline for testing selection and calibration behavior.

`bench/b10_al_acquisition.py` tests one gated update against a separate pool of four unlabelled configurations. Evaluate the maximum component interval width in units of the observable budget. A value above one pauses the surrogate and selects that candidate for QE. Freeze the selection and its predicted widths before labelling. Run both the main and high QE settings on the selected geometry. On agreement, append the candidate to training, recalibrate on the unchanged calibration split and reevaluate the independent test and shift splits. The selected configuration may return to the surrogate only when its recalibrated interval meets the uncertainty budget.
