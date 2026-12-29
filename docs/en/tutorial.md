# CP2K BondDOS Tutorial

A complete walkthrough from a CP2K input file to COHP curves, bond-strength tables, atomic PDOS, d-band centers, and charges. All numbers below were computed with CP2K 2026.2 on the bundled example (`examples/cp2k_input/MnO_uks_smear.inp`, ferromagnetic MnO), so you can repeat every step and check your results.

14 sections: 1 Installation · 2 CP2K calculation · 3 Checking the data · 4 COHP/COOP/COBI · 5 Atomic PDOS, band centers, and charges · 6 Native CP2K DOS/PDOS · 7 Windows GUI · 8 Using the results · 9 pymatgen / LobsterPy · 10 Troubleshooting · 11 Command quick reference · 12 Γ-point mode · 13 Bands, coordination, and comparison (v2.0) · 14 Examples

---

> Ordinary Γ-point calculations without `&KPOINTS` (including **OT** and large supercells) use a separate entry point; see **"12 Γ-Point Mode (No `&KPOINTS`, Including OT)"** near the end. Sections 2–7 cover the general k-point / `.mokp` workflow with `&KPOINTS`.

## 1 Installation

The software ships in two forms with the same features:

| Platform | Form | How to install |
|---|---|---|
| Windows | GUI `CP2K_BondDOS.exe` | Download from the [release page](https://github.com/TDChouQ/CP2K_BondDOS/releases) and double-click to run; or build it yourself with `build_windows.bat` |
| Windows | CLI `cp2k-bonddos.exe` | Download from the release page and run in PowerShell or cmd; intended for scripts and AI agents |
| Linux / macOS / cluster | **Headless CLI** | Choose any of the three options below |

Three ways to install the headless Linux version:

```bash
# Option A: pip install (recommended). Depends only on numpy and matplotlib; provides `cp2k-bonddos`
pip install git+https://github.com/TDChouQ/CP2K_BondDOS

# Option B: run directly from source without installing
git clone https://github.com/TDChouQ/CP2K_BondDOS && cd CP2K_BondDOS
pip install -r requirements-cli.txt
python main.py --version            # use `python main.py <subcommand> ...` for all commands below

# Option C: single-file executable (~35 MB; no Python required on the target machine)
bash build_linux.sh                 # produces dist/cp2k-bonddos, portable to compatible Linux systems
```

Commands below are written as `cp2k-bonddos ...`; with Option B use `python main.py ...`, and on Windows use `.\cp2k-bonddos.exe ...` (the GUI `CP2K_BondDOS.exe` has no console output).

**Language**: both the GUI and CLI support Chinese and English. Click the language button at the bottom left of the window to switch while keeping loaded data and settings; on first launch, the system language is chosen. On the command line, pass `--lang en` or set the environment variable `BONDDOS_LANG=en`.

On headless machines, running without arguments prints the help text. To use the GUI on a Linux desktop, run `pip install PySide6-Essentials` and then launch `cp2k-bonddos` with no arguments.

---

## 2 Step 1: CP2K Calculation

Make three additions to a single-point energy input **after geometry optimization**. The quickest way is to have the tool print the snippet:

```bash
cp2k-bonddos template --uks --smear --mesh 3 3 3
```

The three sections are (see `docs/en/cp2k_input.md` for full details and what happens when any option is omitted):

```text
&KPOINTS                         ! (1) Required even for Γ-point runs (SCHEME GAMMA)
  SCHEME MONKHORST-PACK 3 3 3    !     Add GAMMA_CENTERED T for even meshes
  SYMMETRY F
&END KPOINTS

&SCF                             ! (2) Diagonalization (OT cannot be used with k points) + virtual orbitals
  ADDED_MOS 20
  &DIAGONALIZATION
  &END DIAGONALIZATION
&END SCF

&PRINT                           ! (3) Place inside your existing &DFT/&PRINT section
  &MO_KP ON
    FILENAME ./cohp_mo
    AO_EXPORT_TYPE OVERLAP_MATRIX
    NDIGITS 12
  &END MO_KP
  &KS_CSR_WRITE ON
    FILENAME ./cohp_ks
  &END KS_CSR_WRITE
&END PRINT
```

Note: do not put comments on the same line as `FILENAME`; CP2K treats them as part of the filename.

Run the bundled example:

```bash
mkdir mno && cd mno
cp <repo-dir>/examples/cp2k_input/* .
mpirun -np 4 cp2k.psmp -i MnO_uks_smear.inp -o MnO_uks_smear.out
```

Files relevant to BondDOS after the run finishes:

```text
cohp_mo-1_0.mokp                         k points, eigenvalues, occupations, MO coefficients, S(k)
cohp_ks-KS_SPIN_1_K_1-1_0.csr …          H(k), one per spin and k point (2×14 here)
MnO_uks-ALPHA_k1_curve-1.pdos …          Native CP2K PDOS by KIND (k1 = 1st KIND = Mn)
MnO_uks-curve-1.dos                      Native CP2K total DOS
```

The `.mokp` and all `.csr` files must come from the same calculation and sit in the same folder; remove old files before rerunning.

---

## 3 Step 2: Check the Data

Create a configuration file `cohp_MnO_uks.in` (already included in the example):

```text
MOKP = cohp_mo-1_0.mokp
KS_DIR = .
BOND = 1 2 ALL ORB           # All equidistant nearest bonds between atoms 1 and 2, with orbital decomposition
AUTO_BONDS = 1.5 2.5         # Also automatically search all bonds within 1.5–2.5 Å
EMIN_EV = -15
EMAX_EV = 10
OUTPUT_PREFIX = results_MnO_uks/CP2K
```

Check the data without computing curves:

```bash
cp2k-bonddos cohp cohp_MnO_uks.in --check
```

```text
System: Mn1 O1  atoms 2  AO 39  MO 33  k points 27 (mesh 3×3×3)  spins 2  H: KS_CSR_WRITE
Energy zero: 10.473958 eV (Fermi energy from occupations (f=1/2))
  [OK] S(k) Hermiticity max|S−S†|: 1.000e-13
  [OK] S(k) min eigenvalue: 1.347e-02
  [OK] S(k) condition number: 5.022e+02
  [OK] MO normalization max|C†SC−I|: 8.099e-12
  [OK] Eigenproblem max|HC−SCε|/max|ε| (Ha): 2.659e-12
  [OK] Tr(PH) − Σwfε (eV): -4.705e-12
  [OK] Electron count Σ w·f: 2.100e+01
  [OK] Top exported orbital occ.: 3.230e-311
  [OK] k-mesh aliasing max|S̃_μμ(0)−1|: 5.108e-05
  Phase convention check: score(+)=204 score(−)=1.85e+03 consistent
  Warning: k mesh was time-reversal reduced (14 k points); unfolded to full mesh 3×3×3 (27 k points)
```

Meaning of each check and what to change if `[!!]` appears:

| Check | Meaning | If it fails |
|---|---|---|
| MO normalization | C†SC should equal the identity | `NDIGITS` is too small, or `.mokp` is truncated |
| Eigenproblem | HC = SCε | `.csr` and `.mokp` are not from the same run; remove old files and rerun |
| Electron count | Σ w·f should equal the valence electron count | Incomplete files; set `ELECTRONS = 21` in the config to verify |
| Top exported orbital occ. | Should be 0 | `ADDED_MOS` is too small |
| k-mesh aliasing | Should be much less than 1 | k mesh is too coarse (at least 3×3×3 for small cells) |
| Phase convention check | Should be "consistent" | Send the report to the developer |

The warnings here are informational: CP2K saves only half the k points by default and BondDOS unfolds them automatically; the O atom lies exactly at fractional coordinate 0.5, so its periodic-image assignment was resolved automatically.

---

## 4 Step 3: COHP / COOP / COBI

```bash
cp2k-bonddos cohp cohp_MnO_uks.in --plot
```

```text
COHP gauge: ECOV
   1 Mn1–O2 [0 0 -1]    d=2.2225 Å  COHP=-1.3961  COOP=0.1604  COBI=0.3003  ok
   2 Mn1–O2 [0 -1 0]    d=2.2225 Å  COHP=-1.3971  COOP=0.1604  COBI=0.3003  ok
   … (6 equivalent Mn–O bonds in total)
Wrote 19 files to results_MnO_uks
Plot -> results_MnO_uks/CP2K_COHP.png
```

The three printed numbers are **integrals** (summed over occupied states, both spins combined): ICOHP (eV; more negative means stronger bonding), ICOOP (electrons), and ICOBI (bond order). The brackets show the lattice translation of atom 2, distinguishing periodic images of the same atom pair.

![−COHP curve of MnO](../images/MnO_COHP.png)

The figure above is `CP2K_COHP.png` produced directly by `--plot`: the top panel shows −COHP (positive is bonding, negative is antibonding) and the bottom panel shows its integral. Solid and dashed curves denote spin up and spin down, respectively. From −7 to −4 eV below the Fermi energy are Mn–O bonding states; the spin-up channel has occupied antibonding states from −2 to 0 eV (e_g* of high-spin d⁵), so spin-up ICOHP (−0.27 eV) is much smaller in magnitude than spin-down ICOHP (−1.13 eV).

### 4.1 Bond Syntax

| Syntax | Meaning |
|---|---|
| `BOND = 1 2` | Nearest single bond between atoms 1 and 2 |
| `BOND = 1 2 ALL` | All equidistant nearest periodic images (6 in MnO) |
| `BOND = 1 2 -1 0 0` | Explicit lattice translation |
| `BOND = 1 2 PAIR` | Sum over all periodic images between 1 and 2; the only mode for Γ-point large supercells |
| Append `ORB` | Perform orbital decomposition for this bond |
| `AUTO_BONDS = 1.5 2.5` | Automatically search all bonds in this distance range |
| `AUTO_BONDS = 1.5 2.5 Mn O` | Automatically search Mn–O bonds only |

Atom indices follow the order in `&COORD` in the CP2K input, starting from 1.

### 4.2 Other Settings

| Keyword | Default | Notes |
|---|---|---|
| `COHP_BASIS` | `AO` | `MINIMAL` projects onto the minimal basis, closest to LOBSTER and recommended for literature comparisons (Methods 2.7); `LOWDIN` is orthogonalized (inflated ICOHP, qualitative only) |
| `COHP_GAUGE` | `ECOV` | Covalent bond energy gauge, independent of the zero of the potential; `RAW` uses unmodified H (not recommended) |
| `ORBITAL_RESOLUTION` | `L` | Orbital decomposition level: `L` (s/p/d), `LM` (px, dxy, …), `SHELL`, or `AO` |
| `FWHM_EV` | 0.2355 | Gaussian broadening FWHM; affects only curves, not integrals |
| `EMIN_EV` / `EMAX_EV` / `DE_EV` | −15 / 10 / 0.01 | Energy range and step size of the curves |
| `EF_EV` | `auto` | Energy zero: `auto`, `hoco`, `midgap`, `fermi`, or an explicit Fermi energy from CP2K output (eV) |
| `PERIODIC` | `XYZ` | Usually leave unchanged |
| `LOBSTER_FILES` | `T` | Whether to write LOBSTER-format files as well |
| `ORIGIN_FILES` | `F` | Whether to write extra text files ready for direct import into Origin |

See `cohp.in.example` for a complete configuration file.

### 4.3 Output Files

| File | Contents | Typical use |
|---|---|---|
| `*_bonds.csv` | Bond length, spin-resolved ICOHP/ICOOP/ICOBI, and status for each bond | Bond-strength table in a paper |
| `*_COHP_curves.csv` (same for COOP, COBI) | Curves and cumulative integrals for each bond | Replotting in Origin, etc. |
| `*_orbital_integrals.csv` | Orbital-pair contributions for bonds marked `ORB` | Identifying which orbitals form the bond |
| `*_charges.csv`, `*_grosspop.csv` | Mulliken/Löwdin charges, magnetic moments, orbital populations | |
| `*_atom_pdos.csv` | Per-atom PDOS decomposed into px, dxy, … | |
| `*_summary.txt` | Results summary and methods paragraph (Chinese and English) | First draft for a manuscript; fill in bracketed placeholders yourself |
| `*_origin_*.txt` | Curve data with separate name, unit, and comment rows (`--origin`) | Drag directly into Origin |
| `*_report.json` | All settings, check results, and integrals | Archiving and reproducibility |
| `*_COHP.png`, etc. | Written with `--plot`; one curve per symmetry-equivalent bond | Quick inspection |
| `COHPCAR.lobster` (9 files) + `POSCAR` | LOBSTER format | Input for pymatgen / LobsterPy (Section 9) |

Orbital decomposition for this example (`*_orbital_integrals.csv`, bond 1, eV):

| Mn orbital – O orbital | Spin up | Spin down |
|---|---|---|
| s – p | −0.174 | −0.031 |
| p – p | −0.119 | +0.009 |
| d – p | **+0.072** | **−0.607** |

Mn 3d–O 2p is strongly bonding in the spin-down channel and net antibonding in the spin-up channel, matching the high-spin Mn²⁺ picture.

In the status column of the results table: `ok` is normal; `gamma` means only 1 k point along that direction (normal for the vacuum direction of a 2D system); `nyquist` means the translation is half the k mesh, so R and −R are aliased; `aliased` means the translation exceeds what the k mesh can resolve, so the bond is skipped and you need a denser k mesh.

---

## 5 Step 4: Atomic PDOS, Band Centers, and Charges

This step needs only `.mokp` (no `.csr`) and **does not require splitting atoms into separate KINDs in CP2K**:

```bash
cp2k-bonddos pdos cohp_mo-1_0.mokp \
    --group "Mn: Mn" --group "O: O" --resolution l \
    --emin -10 --emax 5 \
    --out pdos.csv --stats stats.csv --charges charges.csv --plot pdos.png
```

```text
series                    integral    center    width  occ_center  filling
Mn                         11.4912   -0.2178   3.2053     -2.7958   0.5393
Mn·d                        9.9564   -0.2796   2.9032     -2.5388   0.5584
O                           5.3977   -4.2481   2.6115     -4.7433   0.9377
O·p                         5.4062   -4.1913   2.7130     -4.7548   0.9308
…
```

![Atomic PDOS of MnO](../images/MnO_atom_pdos.png)

* `--group "name: selection"` can be repeated. Selection accepts element symbols or atom indices: `--group "surface Mn: 1-4,9"`, `--group "O near dopant: 17,23"`. If omitted, one group is created per element.
* `--resolution`: `total`, `l` (s/p/d/f), `lm` (px, dxy, dz2, …), or `shell` (basis shell).
* Table columns (within `--emin`/`--emax`, relative to the energy zero, both spins summed): `integral` is state count; `center` is band center; `width` is width; `occ_center` is the center below the energy zero; `filling` is the occupied fraction. **The `center` of `Mn·d` is the d-band center** (−0.28 eV here), and `O·p` gives the O 2p-band center (−4.19 eV). They are summed exactly over discrete levels, independent of broadening, but **depend on the energy window**, so always state the window when reporting them.
* `--plot-channels total,d` plots only the chosen channels (`d` includes all five dxy…dx2-y2 components); CSV and stats tables still include every channel.
* `--method lowdin` switches to Löwdin projection; `--occupied` weights by occupation; `--ref` changes the energy zero.
* `charges.csv`: here Mn is +0.781 and O is −0.781 (Mulliken), with magnetic moments 4.679 and 0.094 μ_B, matching CP2K's own Mulliken output to every printed digit.

---

## 6 Native CP2K DOS/PDOS Files

If you added `&DOS` to the CP2K input (see the optional part of `docs/en/cp2k_input.md`), CP2K writes PDOS files grouped by KIND. BondDOS reads them directly to plot, merge, and compute band centers:

```bash
# Plot + stats (both spins of Mn, total and d channels)
cp2k-bonddos dos MnO_uks-ALPHA_k1_curve-1.pdos MnO_uks-BETA_k1_curve-1.pdos \
    --channels total,d --emin -10 --emax 5 --stats bc.csv --plot kind_pdos.png

# Band-center table only
cp2k-bonddos band_center MnO_uks-ALPHA_k1_curve-1.pdos MnO_uks-BETA_k1_curve-1.pdos --emin -10 --emax 5

# Sum PDOS from multiple KINDs
cp2k-bonddos merge_pdos *_curve-1.pdos            # -> merged_pdos.dat
```

```text
name                 ch   spin    integral     center    width  occ_center  filling
Mn[alpha]             d  alpha      5.0415    -2.4232   1.7746     -2.4684   0.9935
Mn[beta]              d   beta      4.8926     1.8878   2.1672     -3.9001   0.0988
```

The α d band is nearly full (filling 0.99) and the β d band is nearly empty (0.10), confirming high-spin d⁵. Their state-weighted average is −0.30 eV, consistent with −0.28 eV from `.mokp` in Section 5 (the difference comes from a 0.02 eV offset in the energy zero and curve-integration precision).

A few facts about these files (all verified on CP2K 2026.2):

| Fact | Effect |
|---|---|
| `k1`, `k2` in filenames are **KIND indices**, not k points | One file covers all atoms of one KIND |
| k-point runs write only broadened `_curve` files | Broadening width is fixed at CP2K runtime; use `pdos` (Section 5) to change broadening or isolate individual atoms |
| `&LDOS` (atom-list projection) is ignored by CP2K in k-point runs | Same remedy as above |
| Closed-shell (RKS) curves count 1 state per orbital | Add `--scale 2` to include both spins; unnecessary for spin-polarized runs |
| Spin channels can have different Fermi energies in UKS | CP2K zeroes all curves at the higher one; BondDOS follows the same rule |

Common options: `--ref fermi|hoco|absolute|file` changes the energy zero; `--fwhm` affects only raw orbital-by-orbital Γ-point files (`*-k1-1.pdos`); `--merge` sums the selected files pointwise; `--occupied` shows occupied states only.

---

## 7 Windows GUI

Double-click `CP2K_BondDOS.exe`. Because it is a single-file executable that unpacks on launch, a splash image appears first, followed by an animated loading window; the main window opens after a few seconds. The first run is slightly slower while matplotlib builds its font cache. While the app is running, a CP2K BondDOS icon sits in the system tray:
- Single-click the icon to show or minimize the main window;
- The right-click menu provides "Show window / Log / Quit";
- Background tasks taking longer than 3 seconds (loading data, COHP calculations) pop up a tray notification when finished or failed if the window is not in the foreground.

Windows 11 hides new tray icons under the `^` overflow arrow by default; drag it onto the taskbar to keep it visible.

**Update notifications**: a few seconds after launch, the app queries the GitHub release page in the background (at most once every 24 hours). It reads only the latest version tag and release notes and sends no user or machine information. When a newer version is available, a banner appears at the top of the window with "Download update" (opens the browser; for the packaged build, close the old app and replace the exe), "Release notes", and "Skip this version"; if the window is in the background, the tray notifies you once. To check manually or turn off automatic checks, click "Check for updates" below the version number at the bottom left (uncheck "Check automatically at startup" in the dropdown menu), or set `BONDDOS_NO_UPDATE_CHECK=1`.

There are ten pages on the left sidebar:

1. **DOS / PDOS** (corresponds to Section 6): import `.pdos/.dos` files or an entire folder -> check datasets and orbitals -> choose the energy zero -> plot and stats table update automatically; merge and export CSV or images.
2. **k-point COHP** (Sections 3 and 4):
   1. Select `.mokp` and the KS folder -> click **Load and check** and verify all checks pass;
   2. Choose the representation (keep "Auto": the minimal basis when the projection is possible, otherwise direct AO; choose "Direct Gaussian AO" if you need COOP), "AO-COHP gauge" (direct AO only; keep the default covalent bond energy E_cov), quantities, broadening, and energy window;
   3. Type bonds in the input box (same syntax as Section 4.1, without `BOND =`) and click "Add" (or click "Pick in structure…" to jump to page 4); or enable automatic search;
   4. Click **Compute** -> select one or more bonds in the results table to view curves, sum them, or inspect orbital pairs;
   5. Below the results, the "Coordination" tab shows polyhedra and bond strengths per atom (Section 13.2), and "Summary and methods" gives copy-ready text;
   6. Click **Export all…** to write every file from Section 4.3; "Save cohp.in…" writes a config file you can rerun on Linux from the CLI.
3. **Charges and PDOS** (Section 5): load `.mokp` directly at the top (no KS folder needed); pages 2, 3, and 4 share the same loaded state. Enter one atom group per line as `name: selection` (or click "Pick in structure…").
4. **Structure / atoms**: load `.mokp` at the top, or open `.xyz` / `.inp` / `.restart` directly to view the structure and click atoms in their original file order (Section 7.1).
5. **Γ-point mode**: load calculations written without `&KPOINTS` (OT or diagonalization); see Section 12.
6. **Bands**: plot bands interpolated from an existing k-mesh run; see Section 13.1.
7. **Compare**: compare equivalent bonds across several calculations side by side; see Section 13.3.
8. **CP2K input**, 9. **Methods**, and 10. **Log**.

**Saving and restoring a session**: under "Open / Recent" at the bottom left, save the current file paths, bonds, atom groups, and plot settings to a `*.bonddos.json` session file (**Save session**). Reopening it restores the same plots and tables. You can also drag a calculation folder straight into the window or pick it from "Recent".

### Shortest Workflow for PDOS Only

If you only want atom-resolved PDOS, band centers, and Mulliken/Löwdin charges (no COHP):

1. **In CP2K, include only `&MO_KP` (`AO_EXPORT_TYPE OVERLAP_MATRIX`), `&KPOINTS`, and enough `ADDED_MOS`.** You **do not need `&KS_CSR_WRITE`**, so no large `.csr` files are written.
2. Open the GUI -> go straight to **"Charges and PDOS"** (or **"Structure / atoms"**) -> select the `.mokp` file in the **MO_KP** field at the top (leave the KS folder blank) and click **"Load"**.
3. Open **"Structure / atoms"**, click the target atoms, and click **"→ Add as PDOS group"** -> return to **"Charges and PDOS"** and click **"Compute atomic PDOS"** to generate plots and stats.

### 7.1 Picking Atoms in the Structure View

![Structure / atoms page: Mn1 and a neighboring-cell O2 selected, showing bond length and quick actions for COHP / PDOS](../images/gui_structure_en.png)

Pages 2, 3, and 4 share one data-loading bar at the top, so loading `.mokp` on any of them updates all three. To inspect geometry and atom indices alone, click **"Open structure (.mokp / .xyz / .inp)…"** on the right; it reads `.mokp`, `.xyz` (including extended XYZ `Lattice`), and CP2K `.inp` / `.restart` (`&CELL`, `&COORD` including `SCALED`, and `&TOPOLOGY COORD_FILE_NAME`). If an external structure differs from the loaded `.mokp` in atom count or element order, the app shows a prominent warning and disables the send buttons to prevent index mismatches.

| Action | Effect |
|---|---|
| Left-drag | Trackball rotation (top buttons jump to Default / Along a / Along b / Along c) |
| Right- or middle-drag | Pan view |
| Scroll wheel | Zoom |
| Left-click an atom | Toggle selection (multi-select, preserving click order; clicking the background does not clear) |
| Double-click background | Reset view |
| `Esc` or "Clear" button | Clear current selection |

**Display options, measurements, and quick actions**:

* Toolbar controls toggle label style (`Elem + ID` / `ID only` / `Hidden`), cell box, bonds, image atoms (primed labels like `Mn1'`), axes, and atom size. Under "Structure data" on the right, adjust "Bond cutoff" (0.90–1.40, default 1.15) and "Metal–metal bonds" (off by default; enable when inspecting metal clusters or alloys).
* Selecting 2 atoms shows distance in the status bar (and labels it in the view); 3 atoms shows the angle; 4 atoms shows the dihedral.
* "Selection and quick actions" provides two copy-ready formats: `1-4,9` (BondDOS syntax) and `LIST 1..4 9` (CP2K `&LDOS` / `&KIND` syntax).
* **→ Add as COHP bond**: enabled when exactly 2 atoms are selected. Automatically appends `a b` or `a b R1 R2 R3` to "Bond definition" on page 2 using the software's translation convention (deduplicated). Selecting a bond in the COHP results table highlights its two atoms in the structure view.
* **→ Add as PDOS group**: compresses selected indices into `1-4,9` format and appends the named group to the atom-group box on page 3 (image atoms map to their cell indices, deduplicated).

**Meaning of image atoms and lattice translations**:

* The view wraps all cell atoms into `[0, 1)` and draws translucent **periodic image atoms** near cell boundaries and across boundary-crossing bonds so you can click bonds across cell faces directly.
* Hovering over or selecting an image atom shows `lattice translation (R1 R2 R3)`, meaning that image is shifted by `R1·a + R2·b + R3·c` relative to the original coordinates printed in `.mokp`. When sent to COHP bond definitions, the program outputs the **translation `R_B − R_A` of atom B relative to atom A in original coordinates**, so the computed bond length always matches the distance shown in the view regardless of whether atoms lie outside `[0, 1)` in `.mokp`.

Adjusting and exporting plots: checkboxes below the plot toggle fill, vertical/horizontal energy axis, legend, grid, and E_F line; "Plot style" at the top right adjusts font sizes, line widths, y-axis limits, and title; "Export image" sets width, height (inches), and DPI before clicking "Save image…" (PNG, PDF, SVG, or TIFF).

---

## 8 Using the Results

**Which numbers can be compared directly**

* Different bonds inside the same system, or a series of systems run with the same basis set and pseudopotentials (before/after doping, charge/discharge, different facets): ICOHP, ICOBI, and ICOOP can all be compared directly.
* Comparisons with VASP+LOBSTER or literature values: use ICOBI from the **minimal basis** (differences are at most 0.09 across 8 materials). Compare ICOHP only by strength ordering, not absolute values (minimal basis is 1.06 to 1.68 times LOBSTER; direct AO is 0.25 to 0.55 times). Also, ICOHP and ICOOP in the window and CSV sum both directions (A→B and B→A), whereas LOBSTER counts one direction, so divide by 2 before comparing (`.lobster` files are already divided); ICOBI needs no conversion. See Methods 2.8 for the 10-bond benchmark.

**Choosing among the three quantities**

| Quantity | Meaning | Recommendation |
|---|---|---|
| ICOBI | Bond order (~1 for a single bond) | Most robust; preferred for cross-system comparisons |
| ICOHP (default ECOV gauge) | Covalent bond energy contribution, eV | Discussing bond strength and plotting −COHP curves |
| ICOOP | Overlap population | Qualitative check of bonding/antibonding character |

Reference values with the same basis set (PBE/DZVP-MOLOPT-SR-GTH): diamond Si–Si ICOHP −4.32 eV, ICOBI 0.95; graphene C–C −10.92 eV, 1.25; MnO Mn–O −1.40 eV, 0.30.

**Required convergence checks**

* Resolving a specific bond in a small cell requires multiple k points: test 3×3×3 -> 4×4×4 (with `GAMMA_CENTERED T`) -> 5×5×5 and check whether ICOHP stabilizes (Si: −4.32 -> −4.36 eV).
* Symmetry-equivalent bonds should agree; if not, check whether an even mesh without Γ was used.
* For systems with more than about 100 atoms, use the Γ point with `PAIR` mode; once the supercell is large enough, this equals the nearest single-bond value.

**How to describe it in a paper** (example)

> COHP and COBI were computed directly from the Kohn–Sham and overlap matrices in CP2K's Gaussian atomic-orbital basis (CP2K BondDOS), using the covalent bond energy gauge H_μν − ½(ε_μ+ε_ν)S_μν for COHP to remove the arbitrary zero of the potential in periodic systems; integrated values were obtained by summing over discrete states with the SCF occupations.

Key references: Dronskowski & Blöchl, *J. Phys. Chem.* **97**, 8617 (1993) (COHP); Müller et al., *J. Phys. Chem. C* **125**, 7959 (2021) (COBI); Börnsen et al., *J. Phys.: Condens. Matter* **11**, L287 (1999) (covalent bond energy).

---

## 9 Using pymatgen / LobsterPy

The exported LOBSTER-format files have been verified with pymatgen 2026.10 and LobsterPy 0.6.1 (both spin-polarized and non-spin-polarized runs).

```python
from pymatgen.io.lobster import Cohpcar, Icohplist, Charge, Doscar, Grosspop

cohp = Cohpcar(filename="COHPCAR.lobster")
cobi = Cohpcar(filename="COBICAR.lobster", are_cobis=True)
icohp = Icohplist(filename="ICOHPLIST.lobster").icohplist
charge = Charge(filename="CHARGE.lobster").mulliken
dos = Doscar(doscar="DOSCAR.lobster", structure_file="POSCAR").completedos
```

Automated bonding analysis with LobsterPy:

```python
from lobsterpy.cohp.analyze import Analysis
from lobsterpy.cohp.describe import Description

a = Analysis(path_to_poscar="POSCAR", path_to_icohplist="ICOHPLIST.lobster",
             path_to_cohpcar="COHPCAR.lobster", path_to_charge="CHARGE.lobster",
             which_bonds="cation-anion", cutoff_icohp=0.1)
d = Description(analysis_object=a)
print(" ".join(d.text))
d.plot_cohps(save=True, filename="lobsterpy_cohp.png", hide=True)
```

Output for this example:

```text
The compound MnO has 1 symmetry-independent cation(s) with relevant cation-anion interactions: Mn1.
Mn1 has an octahedral (CN=6) coordination environment. It has 6 Mn-O (mean ICOHP: -1.4 eV, …) bonds.
```

Notes:

* LobsterPy infers coordination environments from the bonds listed in `ICOHPLIST`, so include the entire first coordination shell with `AUTO_BONDS` before exporting (listing only one `BOND` makes it report CN=1).
* To analyze COBI instead, pass `path_to_icohplist="ICOBILIST.lobster", path_to_cohpcar="COBICAR.lobster", are_cobis=True`.
* `PAIR`-mode bonds are omitted from LOBSTER files.
* `COHPCAR`, `ICOHPLIST`, `COOPCAR`, and `ICOOPLIST` use LOBSTER's single-direction definition, which is half of the value in `*_bonds.csv`; COBI is identical in both. Files exported with v1.6.0 or earlier were not converted (twice as large); re-export them if needed.
* Every file header states that the data come from CP2K's Gaussian basis rather than a LOBSTER projection.

---

## 10 Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `.mokp` not found | Missing `&KPOINTS` (even Γ-point runs need `SCHEME GAMMA`) or missing `&MO_KP` in the CP2K input |
| Warning that S(k) is missing; COOP/COBI/charges unavailable | `AO_EXPORT_TYPE OVERLAP_MATRIX` was omitted from `&MO_KP` |
| Warning that KS files are missing; COHP unavailable | Missing `&KS_CSR_WRITE`, or `.csr` files are not in `KS_DIR` |
| "Eigenproblem" check fails | `.csr` and `.mokp` are not from the same calculation |
| "Top exported orbital occ." fails, or curves stop abruptly above E_F | Increase `ADDED_MOS` |
| Bond status is `aliased` and value is 0 | Bond exceeds what the current k mesh can resolve; use a denser k mesh or switch to `PAIR` |
| Warning that the k mesh was symmetry-reduced | `SYMMETRY T` was used in CP2K; rerun with `SYMMETRY F` |
| Symmetry-equivalent bonds differ slightly | Even k mesh lacked `GAMMA_CENTERED T`, or SCF converged to a slightly asymmetric state (differences around 10⁻³ eV are negligible) |
| ICOHP is positive or unphysically huge | `COHP_GAUGE = RAW` or `COHP_BASIS = LOWDIN` was used; switch back to defaults. Metal–metal bonds can also be positive in direct AO; switch to `COHP_BASIS = MINIMAL` |
| Basis set unrecognized; minimal basis unavailable | Minimal basis supports only CP2K MOLOPT basis sets; use `COHP_BASIS = AO` for others |
| Bands page warns that the k mesh is too coarse | Use a denser k mesh so "(k points) × (cell edge)" reaches at least 15 Å; same fix for `aliased` bonds |
| Filename becomes `cohp_mo!…` | Comment was placed on the same line as `FILENAME` in the CP2K input |
| Multiple `-1_0`, `-1_1` sets in one folder | Outputs were enabled during geometry optimization; pick the last `.mokp` and BondDOS matches its `.csr` set automatically |
| CP2K segfaults at the first SCF step (`elpa_autotune`) | ELPA bug in conda-forge CP2K during real-valued diagonalization (Γ-point runs without `&KPOINTS`); add `PREFERRED_DIAG_LIBRARY SCALAPACK` inside `&GLOBAL` |
| Files are huge or slow to load | Reduce `ADDED_MOS`; use the Γ point for large systems; omit `.csr` if you only need PDOS/charges |
| Chinese text appears as boxes on Linux | Affects only Chinese group names in plot legends; use English names in `--group` or install Noto Sans CJK fonts |

---

## 11 Command Quick Reference

```bash
cp2k-bonddos template [--uks] [--smear] [--mesh N N N] [--added-mos N] [--gamma]  # Print CP2K input snippet
cp2k-bonddos gamma-check <folder> [--electrons N] [--max-unocc-ev E]        # Check and diagonalize a Γ-point folder
cp2k-bonddos cohp cohp.in --check                                         # Check data only
cp2k-bonddos cohp cohp.in [--plot]                                        # COHP/COOP/COBI + all exports
cp2k-bonddos pdos x.mokp [--gamma] [--group "name: selection"]... [--resolution l|lm|shell|total]
                         [--method mulliken|lowdin] [--emin E --emax E] [--ref auto|…]
                         [--out a.csv] [--stats s.csv] [--charges q.csv] [--plot p.png] [--plot-channels total,d]
cp2k-bonddos dos *.pdos [--channels total,d] [--ref fermi|hoco|absolute|file] [--merge]
                        [--scale 2] [--emin E --emax E] [--out c.csv] [--stats s.csv] [--plot p.png]
cp2k-bonddos band_center *.pdos [--emin E --emax E]                       # -> band_center.dat
cp2k-bonddos merge_pdos *.pdos                                            # -> merged_pdos.dat
cp2k-bonddos env <folder> [--basis minimal] [--elements Co] [--out env.csv]         # Coordination environment
cp2k-bonddos compare <folder1> <folder2> ... [--basis minimal] [--auto 1.8 2.2] [--out c.csv] [--plot c.png]
cp2k-bonddos bands <folder> [--kpath 'G 0 0 0; X 0.5 0 0.5'] [--group Ni:d] [--bond 'Ni-O 1.8 2.3'] [--plot]
cp2k-bonddos demo <folder>                                                 # Generate synthetic demo data (not CP2K output)
cp2k-bonddos --version
```

Related docs: `docs/en/cp2k_input.md` (tested notes on every CP2K keyword) and `docs/en/methods.md` (formulas, conventions, and verification).

---

## 12 Γ-Point Mode (No `&KPOINTS`, Including OT)

Sections 2–7 require `&KPOINTS` in the CP2K input (even for Γ point only) and diagonalization. If your run **omits `&KPOINTS`** — typically a large supercell with OT or an existing plain Γ-point single-point calculation — use Γ-point mode instead. It is a separate entry point and does not affect the k-point workflow.

### 12.1 When to Use Which Workflow

| Situation | Workflow |
|---|---|
| Small cell; need to resolve individual bonds (including across cell boundaries) | k-point workflow (Sections 2–7), at least 3×3×3 |
| Large supercell, Γ point only, using OT | **Γ-point mode** |
| Large supercell, Γ point only, using diagonalization, no `&KPOINTS` | **Γ-point mode** |
| Γ point only, already ran with `&KPOINTS SCHEME GAMMA` | k-point workflow (`.mokp` already exists; open directly) |

In Γ-point mode, COHP reports the sum over all periodic images between atoms A and B (`PAIR`). In a sufficiently large supercell this equals the nearest single bond; in a small cell, one atom bonds to several periodic images of its partner and the sum cannot be separated, so use the k-point workflow.

### 12.2 What to Add to the CP2K Input

Add three sections inside `&DFT / &PRINT`. Run geometry optimization or molecular dynamics as usual, then run a single-point calculation (`RUN_TYPE ENERGY`) on the frame you want to analyze with these three sections enabled. The input is the same for OT and diagonalization.

```text
&PRINT
  &KS_CSR_WRITE ON                 ! (1) Kohn–Sham matrix H
    FILENAME ./cohp_ks
    REAL_SPACE F
    BINARY F
  &END KS_CSR_WRITE
  &S_CSR_WRITE ON                  ! (2) Overlap matrix S
    FILENAME ./cohp_s
    REAL_SPACE F
    BINARY F
  &END S_CSR_WRITE
  &MO ON                           ! (3) Orbital metadata: maps each basis function to its atom and orbital
    FILENAME ./cohp_mo
    ADD_LAST NUMERIC
    EIGENVALUES T
    OCCUPATION_NUMBERS T
    COEFFICIENTS T
    NDIGITS 12
    MO_INDEX_RANGE 1 2             ! Printing two orbitals is enough and keeps the file small
    &EACH
      QS_SCF 0                     ! Write once after SCF finishes
    &END EACH
  &END MO
&END PRINT
```

* This snippet lives in `examples/cp2k_input/bonddos_print_gamma.inc` (usable via `@INCLUDE`) and can be printed with `cp2k-bonddos template --gamma`. See `examples/cp2k_input/gamma_ot.inp` for a complete OT example (16-atom Si supercell).
* `&KPOINTS`, `&MO_KP`, and `ADDED_MOS` are **not needed**. BondDOS computes the virtual orbitals itself.
* Do not omit `&EACH / QS_SCF 0` or `ADD_LAST NUMERIC`: with diagonalization, leaving them out writes a `.MOLog` file at every SCF step. (If you already have many, BondDOS automatically uses the last one.)
* For real-valued Γ-point runs in conda-forge CP2K 2026.2, add `PREFERRED_DIAG_LIBRARY SCALAPACK` inside `&GLOBAL` and use `FULL_SINGLE_INVERSE` as the OT preconditioner to avoid the ELPA segfault.

Files relevant to BondDOS after the run finishes:

| File | Contents | Required |
|---|---|---|
| `cohp_s-S_SPIN_1-1_0.csr` | Overlap matrix S | Yes |
| `cohp_ks-KS_SPIN_1-1_0.csr` (plus `KS_SPIN_2` for UKS) | Matrix H | Yes |
| `cohp_mo-1_0.MOLog` | Mapping between basis functions and atoms | Yes |
| `xxx.inp` (or `-1.restart`, or `.xyz` with cell) | Cell vectors and atomic coordinates | Yes |
| `xxx.out` (main CP2K output) | Electron count, spin, smearing temperature | Recommended; otherwise enter electron count manually |

Leave these files in the same folder without renaming them.

### 12.3 GUI Steps

![Γ-point mode page: selecting the folder, recognized files, and data summary after loading and diagonalizing](../images/gui_gamma_en.png)

1. Open **"Γ-point mode"** on the left sidebar and click "Browse folder…" to select the calculation folder.
2. The top table lists the five file types. All four required entries should read **"✔ Found"**; missing entries turn red and show the filename pattern expected.
3. Under **"2 · Electrons, virtual states, and solver"**:
   * The top line shows the spin setting and electron count read from `.out`. If missing or you want to change it, fill in "Electron override": one number for closed-shell (e.g., `64`) or two comma-separated numbers for spin-polarized (e.g., `11,9`, α then β).
   * "Virtual cutoff" keeps all orbitals by default. For large systems, keep only orbitals up to a chosen energy (eV) above the Fermi energy to save memory.
4. Click **"Load and diagonalize"**. The app reads H and S, solves HC = SCε for all orbitals, and populates occupations from the electron count.
5. The summary and consistency checks appear on the right. Pay close attention to the last two rows: **"Max eigenvalue diff vs MOLog (Ha)"** and **"HOCO diff vs MOLog E(Fermi) (Ha)"**, which compare the computed orbital energies against CP2K's printout. Normally they are below 10⁻⁸ Hartree; larger values indicate mismatched files or a wrong electron count.
6. Use the three buttons at the bottom right to jump to the analysis pages:
   * **Go to bonding COHP →**: bonds written as `1 2` or `1 2 PAIR` are both evaluated in PAIR mode; automatic search works normally. Other settings match Section 4.
   * **Go to charges and PDOS →**: same as Section 5, with the same atom-group syntax.
   * **Go to structure →**: same as Section 7.1; selecting two atoms and clicking "→ Add as COHP bond" creates `a b PAIR`.

   A green banner on those three pages indicates "Γ-point mode data active". Loading any `.mokp` file switches back to k-point mode.

![Γ-point mode results on the COHP page: Si1–Si2 bond in the Si supercell](../images/gui_gamma_cohp_en.png)

The figure shows results for `gamma_ot.inp` (16-atom Si supercell, OT): Si1–Si2 bond length 2.327 Å, −ICOHP 12.38 eV (minimal basis, sum of both directions), ICOBI 0.99 (close to a single bond). With "Direct Gaussian AO", −ICOHP is 4.44 eV.

### 12.4 Command Line

```bash
# Check files, diagonalize, and run consistency checks
cp2k-bonddos gamma-check ./my_ot_run

# Atomic PDOS and band centers (no config file needed)
cp2k-bonddos pdos ./my_ot_run --gamma --group "Si1: 1" --group "Si: Si" --plot pdos.png --stats stats.csv

# COHP: replace MOKP = ... with GAMMA_DIR = ... in cohp.in
cp2k-bonddos cohp cohp.in
```

Minimal `cohp.in`:

```text
GAMMA_DIR = ./my_ot_run
BOND = 1 2
AUTO_BONDS = 1.5 3.0
OUTPUT_PREFIX = results/Si16
```

All other keywords (energy window, broadening, `COHP_GAUGE`, LOBSTER export, etc.) match Section 4. If electron count cannot be detected automatically, pass `--electrons 64` (or `--electrons 11,9` for spin-polarized runs) to `gamma-check` and `pdos`.

### 12.5 Reliability Check

Verified on three real CP2K 2026.2 calculations, each compared against a reference run using `&KPOINTS SCHEME GAMMA`, diagonalization, and `.mokp`:

| Calculation | Method | Max diff in bond integrals | Max diff in charges and populations |
|---|---|---|---|
| Si 16-atom supercell | OT, closed-shell | 2.0×10⁻⁶ | 3.5×10⁻⁷ |
| O₂ + H₂O box | OT, spin-polarized | 6.2×10⁻⁸ | 2.4×10⁻⁸ |
| Si 16-atom supercell | Diagonalization + 6000 K smearing | 1.1×10⁻⁶ | 2.6×10⁻⁷ |

The small differences come from SCF convergence tolerance between independent runs. All three fixtures are in `tests/fixtures/real_cp2k_2026.2/gamma_ot1..3`.

### 12.6 Notes and Troubleshooting

| Symptom | Cause and fix |
|---|---|
| S or KS row is red in the table | `&S_CSR_WRITE` / `&KS_CSR_WRITE` was missing in CP2K input, or the files are not in the selected folder |
| MOLog row is red | Missing `&MO`, or `COEFFICIENTS T` was omitted from `&MO` (basis-function labels require coefficients) |
| Structure row is red | No `.inp` / `-1.restart` / `.xyz` with cell vectors in the folder; copy the CP2K input file there |
| Electron count reported as unknown | No `.out` file; enter it manually in "Electron override" |
| Large "HOCO diff vs MOLog E(Fermi) (Ha)" | Files come from different runs, or electron count/spin is wrong; for spin-polarized runs, verify both α and β counts |
| Spin-polarized magnetic moment without smearing disagrees with CP2K | The tool fills orbitals from lowest to highest energy in each spin channel, which can differ from CP2K for tiny gaps or degeneracies. Use smearing or the k-point workflow |
| Slow loading or high memory use | Diagonalization is dense: ~5000 basis functions take several to a dozen seconds, and memory scales as the square of basis size (warning above 8000). Set "Virtual cutoff" to shrink downstream arrays |
| IMAGE mode unavailable on COHP page | Γ-point mode has only one k point, so periodic images cannot be separated; use the k-point workflow when needed |

---

## 13 Bands, Coordination, and Comparison (v2.0)

All three features reuse an existing k-point bonding calculation (Section 2 outputs) with no extra CP2K runs. The outputs below come from the example datasets in Section 14.

### 13.1 Projected Bands

```bash
cp2k-bonddos bands data/silicon --plot
```

```text
Bands: 26, 178 points, path Γ – X – U|K – Γ – L – W – X
Energy zero: 5.2653 eV (Highest occupied state (HOCO/VBM))
Estimated interpolation error (occupied bands): 0.012 eV
[total] VBM 0.000 eV at Γ; CBM 0.623 eV at (0.423 0.000 0.423); indirect band gap 0.623 eV (path points only)
```

* Without `--kpath`, a standard path is chosen automatically from crystal symmetry (running from source requires `pip install seekpath`; bundled in the executables).
* `--group Ni:d --group O:p` selects orbital weights to plot; `--bond 'Ni-O 1.8 2.3'` colors every band by that bond's COHP so bonding and antibonding states stand out immediately.
* **Check "Estimated interpolation error" first**: values above 0.05 eV trigger a warning that the k mesh is too coarse. Small cells generally need 5×5×5 or denser.
* If you have CP2K's own band-structure file, overlay it with `--compare FILE.bs` ("Overlay CP2K bands (.bs)…" in the GUI) to verify.
* In the GUI: open **"Bands"** on the left -> click **"Compute bands"** -> switch **"Color"** between orbital weights and −COHP of a bond.

### 13.2 Coordination Environment

```bash
cp2k-bonddos env data/LiCoO2 --basis minimal
```

```text
Atom    Coord.          d_avg(Å) −ICOHP avg eV  −ICOHP sum  ICOBI avg    Eff. CN     Asym.  AB share   Distort
Li1     Octahedron (6)    2.0932        1.7561      10.5364    0.0752       6.00     0.000     0.131    0.0000
Co2     Octahedron (6)    1.9211        5.3303      31.9819    0.4127       6.00     0.000     0.172    0.0000
O3      Octahedron (6)    2.0071        3.5432      21.2592    0.2440       4.78     0.245     0.152    0.0429
…
O p-band center (total): -3.735 eV (window -10 to 0 eV)
Co d-band center (total): -2.304 eV, minus p-band center 1.431 eV (window -10 to 0 eV)
```

Each O atom is surrounded by 3 Co and 3 Li atoms; because Co–O bonds are much stronger than Li–O bonds, the effective coordination number is 4.8 rather than 6. Column definitions are given in Methods 2.9.

### 13.3 Multi-Calculation Comparison

Compare before/after doping, before/after delithiation, or different k meshes:

```bash
cp2k-bonddos compare pristine doped --labels pristine doped --basis minimal --auto 1.8 2.2 --out compare.csv --plot compare.png
```

Bonds with the same element pair and lengths within 0.05 Å are grouped together, reporting count, mean bond length, −ICOHP, ICOBI, and differences relative to the first calculation. If k meshes, functionals, +U values, cutoffs, basis sets, or pseudopotentials differ across calculations, the tool warns that differences cannot be attributed purely to structure. Keep CP2K input or output files inside each folder so settings can be verified.

---

## 14 Examples

`examples/bonding/` contains 8 examples — silicon, diamond, GaN, MgO, aluminum, iron, NiO, and LiCoO₂ — with CP2K inputs, reference outputs, and a check script. Completed CP2K outputs can be downloaded from the release page so you do not need to run CP2K yourself. See `examples/bonding/README.md` for details.
