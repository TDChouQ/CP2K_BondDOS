# What to Add to the CP2K Input

Applies to CP2K 2026.2 and later. See `docs/en/tutorial.md` for the full workflow. Every item below has been run with CP2K 2026.2 (including what happens if you leave it out).

> For ordinary Γ-point calculations without `&KPOINTS` (including large OT supercells or direct diagonalization), see **"5. Γ-Point Mode (No &KPOINTS, Including OT)"** at the end. Sections 1–4 cover the general k-point / `.mokp` workflow with `&KPOINTS`.

Approach: modify three places in your **single-point energy input after geometry optimization** (`RUN_TYPE ENERGY`), all inside `&FORCE_EVAL / &DFT`. Running `python main.py template --uks --smear --mesh 3 3 3` prints this snippet directly; `examples/cp2k_input/` contains two complete, runnable examples.

## 1. Three Required Additions

### (1) `&KPOINTS` (required even for Γ-point runs)

```text
&KPOINTS
  SCHEME MONKHORST-PACK 3 3 3      ! Use SCHEME GAMMA for a Γ-point-only large supercell
  SYMMETRY F                       ! Default; do not enable point-group symmetry reduction
&END KPOINTS
```

* **Without `&KPOINTS`, no `.mokp` file is written**, and the KS matrix becomes `…KS_SPIN_1-1_0.csr` with no k-point index, which the k-point workflow cannot use.
* For even meshes (such as 4 4 4), add `GAMMA_CENTERED T`. Otherwise the mesh omits the Γ point, and symmetry-equivalent bonds in fcc or hexagonal lattices give slightly different values (about 3% difference measured for Si 4×4×4; identical once added).
* For projected bands, use a denser k mesh: "(k points) × (cell edge)" should ideally reach 15 Å or more, e.g., 5×5×5 for a 3 Å primitive cell.
* `FULL_GRID T` is optional: CP2K keeps only half the k points by default (time-reversal reduction), and BondDOS unfolds them automatically.
* Leave `WAVEFUNCTIONS` at its default (`COMPLEX`). Γ-point runs with `REAL` can also be read.
* **Known issue in conda-forge CP2K 2026.2**: real-valued diagonalization (`WAVEFUNCTIONS REAL`, or ordinary Γ-point runs without `&KPOINTS`, including OT with `FULL_ALL` preconditioning) can segfault inside ELPA (`elpa_autotune`) even for systems as small as 8 Si atoms. Add `PREFERRED_DIAG_LIBRARY SCALAPACK` inside `&GLOBAL` to avoid it; the complex k-point path is unaffected.

### (2) `&SCF`: Diagonalization and Enough Virtual Orbitals

```text
&SCF
  ADDED_MOS 50                     ! Adjust for your system; see below
  &DIAGONALIZATION
  &END DIAGONALIZATION
  &MIXING
    METHOD BROYDEN_MIXING
    ALPHA 0.2
  &END MIXING
  ! Add for metals or narrow-gap magnetic oxides:
  ! &SMEAR ON
  !   METHOD FERMI_DIRAC
  !   ELECTRONIC_TEMPERATURE [K] 300
  ! &END SMEAR
&END SCF
```

* k-point calculations cannot use OT and must use diagonalization.
* `MO_KP` **exports only orbitals that exist in the SCF**; there is no `NLUMO` keyword. `ADDED_MOS` determines how high above the Fermi energy the COHP/PDOS curves extend: for antibonding states up to about 5 eV above E_F, use roughly 3–5 virtual orbitals per atom; `ADDED_MOS -1` exports all orbitals (feasible for small systems, largest files).
* After loading, BondDOS checks "Top exported orbital occ."; a value other than 0 means `ADDED_MOS` is too small and occupied states may be missing.
* UKS, Fermi smearing, and `FIXED_MAGNETIC_MOMENT` are all supported.

### (3) Two Print Sections in `&DFT / &PRINT`

```text
&PRINT                             ! If &PRINT already exists, place both sections inside it instead of adding a second &PRINT
  &MO_KP ON
    FILENAME ./cohp_mo
    AO_EXPORT_TYPE OVERLAP_MATRIX  ! Required
    NDIGITS 12
    UNIT ANGSTROM
  &END MO_KP
  &KS_CSR_WRITE ON
    FILENAME ./cohp_ks
  &END KS_CSR_WRITE
&END PRINT
```

**Do not put comments on the same line as `FILENAME`**: CP2K treats everything after `!` as part of the filename (producing names like `cohp_mo!->…mokp`).

You can also copy `examples/cp2k_input/bonddos_print.inc` into your calculation folder and add `@INCLUDE 'bonddos_print.inc'` inside `&PRINT`.

| Keyword | Required | Notes (consequence of omitting it) |
|---|---|---|
| `&MO_KP ON` | **Yes** | Writes `.mokp`: k points, eigenvalues, occupations, MO coefficients (`ON` can be omitted, but keeping it is recommended) |
| `AO_EXPORT_TYPE OVERLAP_MATRIX` | **Yes** | Default is `GTO_BASIS`, which omits S(k), preventing COOP, COBI, charges, atomic PDOS, and the E_cov gauge (BondDOS can reconstruct S only if `ADDED_MOS -1` exported all orbitals) |
| `&KS_CSR_WRITE ON` | **Yes (for COHP)** | Writes H(k) for each spin and k point (written with or without `ON`, though keeping it is recommended). Without it, COOP, COBI, charges, and PDOS still work, but COHP does not |
| `NDIGITS 12` | Recommended | Default 9 works (tested); 12–14 gives tighter consistency checks with slightly larger files |
| `UNIT ANGSTROM` | Optional | Default is Bohr; BondDOS reads both |
| `FILENAME` | Optional | Defaults to `<PROJECT>-1_0.mokp` and `<PROJECT>-KS_SPIN_1_K_1-1_0.csr` |
| `REAL_SPACE F`, `BINARY F` | Keep default | `REAL_SPACE T` (real-space matrix) and `BINARY T` (binary format) are not supported |
| `UPPER_TRIANGULAR` | Either | Both `F` (default) and `T` are detected automatically |
| `&EACH` / `ADD_LAST` | Not needed | Single-point runs write once after SCF ends by default |

### Optional: Native CP2K DOS/PDOS (for the First Page of BondDOS)

```text
&DOS
  DELTA_E 0.0003674932             ! Hartree, about 0.01 eV
  NLUMO 50
  &CURVE
    ENERGY_UNIT EV
    ENERGY_ZERO FERMI
    &BROADEN
      TYPE GAUSSIAN
      WIDTH [eV] 0.10              ! FWHM
    &END BROADEN
  &END CURVE
  &PDOS
    COMPONENTS F                   ! T: decompose into px/py/pz, dxy…
  &END PDOS
&END DOS
```

Output is grouped by KIND. To inspect the PDOS of individual atoms, you do not need to split KINDs; use the "Charges and PDOS" page or the `pdos` command (needs only `.mokp`).

Tested behavior of `&DOS` options (CP2K 2026.2):

| Setting | Observed behavior |
|---|---|
| k-point calculations | Writes only broadened curves `*-k<n>_curve-1.pdos`; no raw orbital-by-orbital files |
| `&LDOS`, `&R_LDOS` (atom-list projection) | **Ignored by CP2K in k-point runs** (warning printed in output); works only in Γ-point runs without `&KPOINTS` (`*-list1-1.pdos`). Use BondDOS for per-atom PDOS in k-point runs |
| Closed-shell (RKS) curve intensity | Counts 1 state per orbital (excluding spin degeneracy). Atomic PDOS computed by BondDOS from `.mokp` includes both spins and is exactly twice as large (verified pointwise to 10⁻⁹); pass `--scale 2` to `dos` to match |
| `ENERGY_ZERO` | `FERMI` / `HOCO` / `ABSOLUTE` / `AUTO` are all supported and interconvertible. When the two UKS spin channels have different Fermi energies, CP2K zeroes all curves at the higher one |
| `ENERGY_UNIT` | Default is `HARTREE`; `EV` is recommended, and both are supported |
| `TYPE` | `GAUSSIAN`, `LORENTZIAN`, and `PSEUDO_VOIGT` are all supported (Lorentzian has long tails, so its window integral is slightly below the state count) |
| `MP_GRID n n n` | Computes DOS/PDOS on the specified MP mesh (k-point runs only; tested); does not affect `.mokp` |
| `NLUMO` | With diagonalization, CP2K automatically raises `ADDED_MOS` to `NLUMO`; with OT (Γ point only), virtual orbitals are computed after SCF |
| `APPEND T` | Appends a block at each geometry-optimization step; BondDOS reads the last block |

## 2. Files to Hand to BondDOS

```text
cohp_mo-1_0.mokp                      1 file
cohp_ks-KS_SPIN_1_K_1-1_0.csr …       1 per k point; UKS also writes KS_SPIN_2_…
*.pdos / *.dos                        Optional, for the first page
```

Put `.mokp` and all `.csr` files in the same folder. In the window, open the "k-point COHP" page, select `.mokp` and the folder, and click "Load and check". On the command line, run `python main.py cohp cohp.in` (see `cohp.in.example`).

Approximate file sizes (text format, `NDIGITS 14`):

| System | `.mokp` | All `.csr` |
|---|---|---|
| Si primitive cell, 2 atoms, 3×3×3, 26 AO | 2 MB | 1.6 MB |
| MnO primitive cell, 2 atoms, UKS, 3×3×3, 39 AO | 6 MB | 7 MB |
| Si 54-atom supercell, Γ point, 702 AO / 228 MO | 19 MB | 28 MB |
| MnO 54-atom supercell, UKS, Γ point, 1053 AO / 501 MO | 62 MB | 134 MB |

File size scales roughly as (k points) × (spins) × (AOs) × (exported MOs). For systems with around a hundred atoms or more, use the Γ point (PAIR mode) and keep `ADDED_MOS` modest.

## 3. Checks to Verify After Loading

"Load and check" (or `python main.py cohp cohp.in --check`) should pass every check:

| Check | If it fails |
|---|---|
| `MO normalization max\|C†SC−I\|` | `NDIGITS` is too small, or `.mokp` is incomplete |
| `Eigenproblem max\|HC−SCε\|/max\|ε\| (Ha)` | `.csr` and `.mokp` are not from the same run (old files were left behind) |
| `Top exported orbital occ.` | `ADDED_MOS` is too small |
| k mesh | Warning about symmetry reduction -> set `SYMMETRY F`; warning that Γ is missing -> add `GAMMA_CENTERED T` or use an odd mesh |
| Phase convention check | Should report "consistent" |

## 4. Common Situations

* **Do not enable these outputs during geometry optimization (`GEO_OPT` / `CELL_OPT`)**: optimize first, then run a separate `RUN_TYPE ENERGY` single-point calculation on the final structure. During optimization, CP2K writes a full file set at every step (`cohp_mo-1_0.mokp`, `-1_1.mokp`, …, and the same for `.csr`), creating huge, cluttered folders. If you already have such a folder, select the last `.mokp`; BondDOS matches the corresponding `.csr` set automatically using HC = SCε.
* **Resolving one specific bond in a small cell** (IMAGE mode) requires multiple k points (at least 3×3×3) and a k-mesh convergence check. A Γ-point large supercell gives only the sum over all periodic images of A–B (PAIR mode); when the supercell is large enough, the two agree.
* **Surfaces and 2D systems**: use 1 k point along the non-periodic direction (e.g., 3 3 1), and leave "Periodicity" at XYZ in BondDOS.
* **Basis sets**: minimal-basis projection (for comparing with LOBSTER) requires CP2K's MOLOPT basis sets; other GTH basis sets support only the direct AO representation.
* **DFT+U and hybrid functionals**: H(k) already includes these contributions, so the workflow is unchanged (hybrid functionals have not been tested separately).

---

## 5. Γ-Point Mode (No `&KPOINTS`, Including OT)

If your calculation is an ordinary Γ-point run without `&KPOINTS` (for example, a large supercell using **OT**, or an existing run where `&KPOINTS` was omitted), you do not need to rerun with `SCHEME GAMMA`. Add these three print sections under `&DFT / &PRINT` (see `examples/cp2k_input/gamma_ot.inp` and `bonddos_print_gamma.inc`, or run `python main.py template --gamma`):

```text
&GLOBAL
  PREFERRED_DIAG_LIBRARY SCALAPACK    ! Avoids ELPA segfault on real Γ-point runs in conda-forge CP2K
&END GLOBAL

&PRINT
  &KS_CSR_WRITE ON
    FILENAME ./cohp_ks
    REAL_SPACE F
    BINARY F
  &END KS_CSR_WRITE
  &S_CSR_WRITE ON
    FILENAME ./cohp_s
    REAL_SPACE F
    BINARY F
  &END S_CSR_WRITE
  &MO ON
    FILENAME ./cohp_mo
    ADD_LAST NUMERIC                  ! Required with &EACH below under diagonalization, else every SCF step writes a MOLog
    EIGENVALUES T
    OCCUPATION_NUMBERS T
    COEFFICIENTS T
    NDIGITS 12
    MO_INDEX_RANGE 1 2
    &EACH
      QS_SCF 0
    &END EACH
  &END MO
&END PRINT
```

* **Why add `&EACH / QS_SCF 0` and `ADD_LAST NUMERIC`**: OT writes `.MOLog` once after SCF converges by default, but diagonalization writes `*_1.MOLog`, `*_2.MOLog`, … at every SCF step unless restricted. With these two settings (tested with both OT and diagonalization in CP2K 2026.2), both methods write only the final `cohp_mo-1_0.MOLog`. Even if an older folder contains multiple `*_N.MOLog` files, BondDOS picks the final one automatically.
* **Choosing between the two workflows**:
  * Small cell where you need to resolve a specific periodic-image bond (IMAGE mode) -> use the **k-point + `.mokp` workflow** in Sections 1–3.
  * Large supercell (PAIR mode is sufficient), **OT** is required, or you already have a Γ-point run without `&KPOINTS` -> use **Γ-point mode** (no `ADDED_MOS` needed; BondDOS solves the generalized eigenproblem for H and S and handles integer or Fermi–Dirac occupations automatically).
* **Recommended OT preconditioner**: `PRECONDITIONER FULL_SINGLE_INVERSE` (`FULL_ALL` can still hit the ELPA issue in conda-forge CP2K).
* **Files to hand to BondDOS**: `*-S_SPIN_1-1_0.csr`, `*-KS_SPIN_{1,2}-1_0.csr`, `*.MOLog`, `.inp` (or `.restart` / `.xyz` with `Lattice`), and optionally the main CP2K `.out` file (automatically provides electron counts, UKS spin electrons, smearing temperature, and reference Fermi energy). Switch to the **"Γ-point mode"** page in the window and select that folder.
