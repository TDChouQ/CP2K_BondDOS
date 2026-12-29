# CP2K BondDOS Methods

See `docs/en/cp2k_input.md` (the "CP2K input" page in the app) for what to add to your CP2K input.

The software has three parts:

1. **Density of states (DOS / PDOS)**: reads `.dos` and `.pdos` files written by CP2K `&DFT/&PRINT/&DOS` (Γ-point orbital-by-orbital files, broadened `_curve` files, k-point PDOS curves, and legacy formats).
2. **k-point bonding (COHP / COOP / COBI)**: reads `&MO_KP` (`.mokp`) and `&KS_CSR_WRITE` (`*KS_SPIN_s_K_k*.csr`) and performs bonding analysis directly in the CP2K Gaussian atomic-orbital (AO) basis.
3. **Charges and atomic PDOS**: uses the same `.mokp` file for Mulliken and Löwdin populations, atomic charges, magnetic moments, orbital populations, and **atom- and orbital-resolved k-point PDOS** (without splitting atoms into separate KINDs in CP2K).

---

## 1. Native DOS / PDOS

* In k-point calculations, CP2K 2026.2 **only outputs broadened PDOS curves** (`*-k<n>_curve-1.pdos`, titled "K-point projected DOS"); orbital-by-orbital raw PDOS files are produced only in Γ-point calculations.
* `_curve` files are already broadened with the input `WIDTH` (FWHM), so the software uses them as is; "Broadening FWHM" applies only to raw orbital-by-orbital data (check "Re-broaden already broadened curves" for extra convolution).
* `k<n>` in the filename is the **KIND index**, not the k-point index; `ALPHA/BETA` denotes the spin channel.
* Raw orbital-by-orbital data: each MO counts as 1 state; when "Weight by occupation" is checked, the curve has units of electrons/eV.
* Statistics (over window [a, b], with energies relative to the selected energy zero):

  * Integral M₀ = ∫ρ dE; center ε = ∫Eρ dE / M₀ (e.g., d-band center)
  * Width W = √(∫(E−ε)²ρ dE / M₀); skewness and kurtosis are the third and fourth standardized moments
  * Filling = integral over E ≤ 0 inside the window divided by M₀; the "E≤0 center" includes only states below the Fermi energy
  * Upper band edge ε_u: position of the maximum of the Hilbert transform of ρ(E) (the d-band upper-edge descriptor used by Vojvodic/Xin and coworkers)
  * For raw orbital-by-orbital data, statistics are summed exactly over discrete weights and **do not depend on display broadening**; curve data use trapezoidal integration.

---

## 2. k-Point COHP / COOP / COBI

### 2.1 Data and Conventions

* `.mokp`: k points and weights wₖ, eigenvalues εₙₖ (Hartree), actual CP2K occupations fₙₖ, complex MO coefficients C(k), atom-to-AO mapping, and overlap matrices S(k).
* `.csr`: k-space Kohn–Sham matrix H(k) in text format `row col real imag`.
* CP2K convention (`rskp_transform`, checked against the v2026.2 source code): H(k) = Σ_R H(R)·exp(+2πi k·R), where R is the lattice translation of the neighbor atom in CP2K **wrapped coordinates** (s − ANINT(s) along each periodic direction).
* All translations R entered by the user and printed in output tables use the **original coordinates printed in `.mokp`**; the software converts them automatically to CP2K internal wrapped coordinates.

### 2.2 Formulas († denotes conjugate transpose)

PAIR mode (sum over all periodic images of A–B):

  vₙₖ = 2·Re[ x_A,nk† · M_AB(k) · y_B,nk ]

IMAGE mode (one specific bond A(0)–B(R)):

  M̃_AB(R) = Σₖ wₖ·exp(−2πi k·R)·M_AB(k)
  vₙₖ = 2·Re[ x_A† · M̃_AB(R)·exp(+2πi k·R) · y_B ]

| Quantity | x | y | M | Notes |
|---|---|---|---|---|
| COHP (AO) | C | C | H − ½(ε_μ+ε_ν)S | Direct Gaussian AO (default of the command line and configuration files; see 2.6 for gauge, H itself for `RAW`) |
| COHP (Löwdin) | Q=S^½C | Q | S^−½ H S^−½ | Orthogonalized representation (inflated values with MOLOPT basis sets; qualitative only, see 2.6) |
| COHP (minimal basis) | c = A†SC | c | A†HA | One function per valence orbital; see 2.7 |
| COOP | C | C | S | Overlap population |
| COBI (Löwdin) | Q | Q | P^σ = Q·diag(f/g)·Q† | Wiberg-type bond index (LOBSTER COBI definition) |
| COBI (AO) | S·C | C | P^σ·S | Mayer-type bond index |

Energy-resolved spectrum and integral:

  X(E) = Σ g·wₖ·vₙₖ·G(E − εₙₖ)       (g = 2 restricted / 1 per UKS channel)
  IX = Σ wₖ·fₙₖ·vₙₖ               (fₙₖ is the actual CP2K occupation; fractional occupation supported)

* ICOHP / ICOOP / ICOBI in the report are summed exactly with the actual occupations and **do not depend on broadening, energy window, or step size**.
* The integral column in curve files (and the ICOHP column in LOBSTER files) is the cumulative integral of the curve (full-occupation capacity); for insulators, it equals the report value inside the band gap.
* Signs: negative COHP is bonding (plots show −COHP by default so bonding is positive); positive COOP and COBI are bonding.
* Units: COHP in eV/eV, ICOHP in eV; COOP in 1/eV, ICOOP in electrons; COBI is dimensionless.
* The COHP and COOP definitions above carry a factor of 2 because they sum **both directions**, A→B and B→A. LOBSTER counts only one direction, so COHP and COOP here are twice LOBSTER's values. The window, CSV, and JSON outputs use this software's definition; starting in v1.6.1, `*.lobster` files are divided by 2 to match LOBSTER (earlier versions were not converted). COBI has the same definition in both programs and needs no conversion.
* In restricted calculations, ICOBI is about 1 for an H₂-like single bond. Löwdin COBI matches LOBSTER's definition, but the different basis sets can produce different numbers; use the minimal basis (2.7) when comparing with LOBSTER.

### 2.3 Correctness Verification

The software includes a synthetic non-orthogonal tight-binding model written in the CP2K 2026.2 `.mokp` / `.csr` text format. Real-space ICOHP, ICOOP, and Mayer/Wiberg bond indices are computed independently for the same model using a **Γ-point supercell** (3×3×3), and the k-point IMAGE results agree to 10⁻⁸ in both the AO and Löwdin representations. Bond lengths and integrals remain unchanged when the original coordinates are shifted by integer lattice vectors.

When real data are loaded, the software automatically checks:

* Hermiticity, positive definiteness, and condition number of S(k); C†SC = I; HC = SCε (confirms that KS files and MO_KP come from the same SCF step); Tr(PH) = Σwfε;
* Electron count and whether the top exported orbital is empty (whether `ADDED_MOS` is large enough);
* **k-mesh aliasing metric** max|S̃_μμ(R=0) − 1|: the diagonal overlap of a normalized AO should be 1, and deviations measure how much distant images wrap back onto the cell because of the finite k mesh;
* **Phase convention check**: overlap |S̃_AB(R)| should decay with the A–B(R) distance; weighted distances under +R and −R are compared, and any inconsistency triggers a prominent warning.
* When an atom lies exactly on a ±0.5 fractional-coordinate boundary, the same overlap-decay criterion determines CP2K's internal wrap direction.

### 2.4 Periodic Images and k Mesh

* IMAGE mode requires a **full, uniformly weighted** k mesh (`FULL_GRID T`, `SYMMETRY F`). The software detects the mesh automatically from the k-point list (including shifted Monkhorst–Pack meshes).
* H̃(R) from a finite mesh is an aliased coefficient: requests with |Rᵢ| > Nᵢ/2 are rejected; |Rᵢ| = Nᵢ/2 is flagged "Nyquist"; directions with only 1 k point are flagged "Γ-folded". Check k-mesh convergence for production results.
* PAIR mode does not separate periodic images and works with a single Γ point.

### 2.5 Energy Zero

Automatic: the highest occupied state (HOCO/VBM) when there is no partial occupation, or the energy where the occupation crosses 1/2 (Fermi energy estimate) when there is partial occupation. You can also select mid-gap or enter the Fermi energy from the main CP2K output (absolute value, eV). The energy zero shifts only the horizontal axis and does not change occupations or integrals.

### 2.6 Gauge of AO-COHP (`COHP_GAUGE`, added in v1.1.0, default: ECOV)

In a non-orthogonal basis, C†HC is not shift invariant: the zero of the potential is arbitrary in periodic systems (CP2K eigenvalues are often positive, with E_F up to +10 eV), and under H → H + ΔS, ICOHP shifts by Δ·ICOOP. As a result, **both the magnitude and the sign of raw AO-COHP can be chemically meaningless** (for Mn–O in FM-MnO, raw ICOHP = +1.02 eV, which looks "antibonding"). Three gauges are provided (they apply only to the direct AO representation; the Löwdin representation is already shift invariant):

| `COHP_GAUGE` | Matrix element | Notes |
|---|---|---|
| `ECOV` (**default**) | H_μν − ½(ε_μ+ε_ν)·S_μν, ε_μ = H_μμ(R=0) = Σₖwₖ H_μμ(k) | Covalent bond energy E_cov (Börnsen–Meyer–Grotheer–Fähnle), strictly invariant under H → H + ΔS |
| `EREF` | H_μν − E_ref·S_μν | Energies referenced to the selected energy zero (E_F/HOCO), equal to ICOHP − E_ref·ICOOP |
| `RAW` | H_μν | v1.0.0 behavior; depends on the zero of the potential and should be used only to compare like bonds within the same calculation (program warns when active) |

Measured with CP2K 2026.2 (PBE/DZVP-MOLOPT-SR-GTH, 3×3×3 k mesh):

| Bond (ICOHP, eV) | RAW | ECOV | Löwdin | ICOBI (AO) |
|---|---|---|---|---|
| Si–Si (diamond) | −1.89 | −4.32 | −29.8 | 0.95 |
| C–C (graphene) | −18.46 | −10.92 | −68.8 | 1.25 |
| Mn–O (FM-MnO, UKS, sum of both spins) | +1.02 | −1.34 | −25.3 | 0.30 |

With diffuse MOLOPT functions, Löwdin ICOHP becomes very large (orthogonalized orbitals develop long-range oscillatory tails) and cannot be compared numerically with LOBSTER (minimal-basis projection). To compare bond strengths across systems, use ICOBI from the minimal basis (2.7) and keep the basis set and pseudopotentials consistent.

### 2.7 Minimal-Basis Projection (`COHP_BASIS = MINIMAL`, added in v2.0)

In CP2K's DZVP and TZVP basis sets, each valence orbital has multiple functions, and interatomic matrix elements vary with the basis set, so direct-AO ICOHP cannot be compared with the literature. Minimal-basis projection rewrites the occupied states using one function per valence orbital on each atom (for example, 1 s and 3 p functions on O), which is the same idea as LOBSTER. The procedure runs once per k point:

1. Reference orbitals B: CP2K SZV-MOLOPT functions expressed in the shells of the active basis set (coefficients are bundled with the software and cover SZV, DZVP, TZVP, and TZV2P MOLOPT basis sets for 71 elements). The basis is identified by overlaps among shells on the same atom, not by name.
2. Intrinsic atomic orbitals (IAO; G. Knizia, 2013), with S₂ = B†SB:

   C̃ = B·S₂⁻¹·B†S·C_occ (re-orthogonalized), O = C_occ·C_occ†·S, Õ = C̃·C̃†·S, A = orth[ (1 + O − Õ)·B ]

3. Evaluate in basis A: c = A†SC, H′ = A†HA, S′ = 1. COHP and COBI use the same formulas as in 2.2 in representation A.

* Filled bands are spanned exactly by A, so no electrons are lost. For metals with fractional occupations f, O = Σ f·|n⟩⟨n| varies smoothly with k point and smearing.
* Because A is orthonormal, COOP is unavailable; ICOHP is independent of the zero of the potential, so no gauge choice is needed.
* **Electrons missed (spilling)**: the fraction of occupied states not described by the reference orbitals B. Values above 5% trigger a warning, and results should be treated as unreliable. For the 8 materials of Section 2.8, spilling ranges from 0.2% to 2.1%.
* Only valence orbitals are included, so only occupied states and the lowest unoccupied bands are reliable; do not interpret high-energy unoccupied curves.
* All-electron basis sets, non-MOLOPT basis sets, and elements without an SZV-MOLOPT reference (most lanthanides and actinides) are not supported; the program states the reason and you can fall back to the AO representation.

**k mesh and smearing** (aluminum, baseline electronic temperature 1000 K): ICOBI is 0.218, 0.226, 0.223, and 0.223 on 5³, 7³, 9³, and 11³ meshes, respectively, and 0.223, 0.223, and 0.221 at electronic temperatures of 300, 1000, and 3000 K. First-neighbor Fe–Fe: 0.287, 0.280, and 0.284 on 5³, 7³, and 9³ meshes.

**Basis set size**: the same structures with the SZV, DZVP and TZVP MOLOPT basis sets (values in this order; −ICOHP in eV, one direction; “—” was not calculated).

| Bond | ICOBI, minimal basis | −ICOHP, minimal basis | ICOBI, direct AO | −ICOHP, direct AO |
|---|---|---|---|---|
| C–C 1.55 Å (diamond) | 0.960 / 0.955 / 0.955 | 11.38 / 11.25 / 11.35 | 0.965 / 0.972 / 0.976 | 4.05 / 4.39 / 4.34 |
| Ga–N 1.97 Å (GaN) | 0.769 / 0.734 / 0.731 | 6.52 / 6.28 / 6.28 | 0.732 / 0.740 / 0.683 | 2.06 / 2.34 / 1.96 |
| Si–Si 2.35 Å (Si) | 0.941 / 0.933 / 0.932 | 6.17 / 6.13 / 6.11 | 0.908 / 0.938 / 0.915 | 1.78 / 2.18 / 2.08 |
| Co–O 1.92 Å (LiCoO₂) | 0.434 / 0.413 / 0.411 | 2.91 / 2.67 / 2.65 | 0.434 / 0.592 / 0.474 | 0.30 / 1.22 / −2.10 |
| Al–Al 2.86 Å (Al) | 0.230 / 0.223 / 0.223 | 1.68 / 1.66 / 1.67 | 0.218 / 0.258 / 0.220 | 0.41 / 0.67 / 0.54 |
| Ni–O 2.08 Å (NiO) | 0.259 / 0.213 / — | 1.74 / 1.53 / — | 0.259 / 0.367 / — | 0.11 / 0.62 / — |
| Mg–O 2.12 Å (MgO) | 0.146 / 0.118 / — | 1.32 / 1.09 / — | 0.164 / 0.263 / — | 0.22 / 0.45 / — |
| Li–O 2.09 Å (LiCoO₂) | 0.091 / 0.075 / 0.074 | 1.00 / 0.88 / 0.88 | 0.106 / 0.135 / 0.145 | −0.01 / 0.21 / 0.97 |
| Fe–Fe 2.45 Å (Fe) | 0.305 / 0.280 / 0.280 | 1.43 / 1.23 / 1.24 | 0.306 / 0.442 / 0.393 | −0.23 / −0.22 / 0.73 |
| Fe–Fe 2.83 Å (Fe) | 0.072 / 0.085 / 0.085 | 0.37 / 0.34 / 0.34 | 0.072 / 0.166 / 0.155 | −0.09 / −0.12 / 0.47 |

* Minimal basis: from DZVP to TZVP, ICOBI of the six materials changes by at most 0.003 and ICOHP by at most 1%. SZV deviates more, with ICOBI up to 0.05 too large in oxides, and is not recommended for final results.
* Direct AO: for the same change ICOBI shifts by up to 0.12, and −ICOHP of Co–O and Fe–Fe even changes sign. Values in direct AO can therefore only be compared within one basis set; use the minimal basis for TZVP and larger basis sets.

### 2.8 Comparison with LOBSTER

Same crystal structures, k meshes, and U values, with PBE on both sides. This software used CP2K's DZVP-MOLOPT-SR-GTH basis set; LOBSTER 5.1.1 used VASP wavefunctions. Each row is the average over equivalent bonds of that type, summing both spin channels for spin-polarized systems. **−ICOHP values are for one direction** (matching `.lobster` files; the window and CSV show twice this value). CP2K inputs, reference values, and check scripts are in `examples/bonding/`.

| Bond | Bond length (Å) | −ICOHP, LOBSTER | −ICOHP, minimal basis | −ICOHP, direct AO | ICOBI, LOBSTER | ICOBI, minimal basis | ICOBI, direct AO |
|---|---|---|---|---|---|---|---|
| C–C (diamond) | 1.55 | 9.59 | 11.25 | 4.39 | 0.956 | 0.955 | 0.972 |
| Ga–N (GaN) | 1.97 | 5.04 | 6.29 | 2.34 | 0.654 | 0.734 | 0.740 |
| Si–Si (silicon) | 2.35 | 4.57 | 6.13 | 2.18 | 0.944 | 0.933 | 0.938 |
| Co–O (LiCoO₂) | 1.92 | 2.21 | 2.67 | 1.22 | 0.385 | 0.413 | 0.592 |
| Al–Al (aluminum) | 2.86 | 1.42 | 1.66 | 0.67 | 0.226 | 0.223 | 0.258 |
| Ni–O (antiferromagnetic NiO) | 2.09 | 1.28 | 1.53 | 0.62 | 0.158 | 0.213 | 0.367 |
| Mg–O (MgO) | 2.12 | 0.92 | 1.09 | 0.45 | 0.105 | 0.118 | 0.263 |
| Li–O (LiCoO₂) | 2.09 | 0.83 | 0.88 | 0.21 | 0.078 | 0.075 | 0.135 |
| Fe–Fe (iron, 1st neighbor) | 2.45 | 0.73 | 1.23 | −0.22 | 0.196 | 0.280 | 0.442 |
| Fe–Fe (iron, 2nd neighbor) | 2.83 | 0.25 | 0.34 | −0.12 | 0.057 | 0.085 | 0.166 |

* **ICOBI: minimal basis agrees with LOBSTER within 0.09** and can be compared with LOBSTER values in the literature. Direct AO overestimates ICOBI in oxides and metals by up to 0.25.
* **ICOHP: minimal basis is 1.06 to 1.68 times LOBSTER, not a constant factor, so absolute values cannot be compared directly or scaled by a single factor.** Strength ordering is mostly preserved; the exception is first-neighbor Fe–Fe, which moves above Mg–O and Li–O in the minimal basis. Because reference orbitals and pseudopotentials differ, the offset cannot be eliminated.
* Direct-AO ICOHP is only 0.25 to 0.55 times LOBSTER and even reverses sign for iron.
* Recommendation: use the minimal basis when comparing with the literature or when metallic bonds are present; report ICOBI for bond order; when comparing a series of materials calculated with identical settings, either representation works, but do not mix them.

### 2.9 Coordination Environment and Descriptors

The "Coordination" tab and the `env` command report the following for each atom:

| Quantity | Definition |
|---|---|
| First coordination shell | Starting from the shortest bond, cut at the largest bond-length gap within "shortest bond length × (1 + tolerance)" (default tolerance: 0.25); only opposite-charge ions are included in ionic crystals |
| Polyhedron | Determined by comparing bond angles with those of ideal polyhedra |
| Effective CN | (ΣI)²/ΣI², where I is −ICOHP of each bond; n equally strong bonds give n |
| Asymmetry | \|Σ I·e\| / Σ I, where e is the unit bond vector; 0 is symmetric, 1 means all bonding lies on one side |
| Antibonding fraction | Share of the absolute COHP integral over occupied states where COHP is positive |
| Distortion index, angle variance | Baur distortion index; bond-angle variance for octahedra and tetrahedra (Robinson) |
| p- and d-band centers | Centers of the anion p band and metal d band within the energy window (default: −10 to 0 eV) and their difference; window-dependent, so state the window when reporting |

### 2.10 Band Interpolation from the k Mesh

The software transforms H(k) and S(k) from the k mesh to real space and back to any point along a path, so an existing bonding calculation can produce bands without a separate CP2K run. For each atom pair, it uses the nearest image in the supercell (Wigner–Seitz construction). Energies at mesh points match CP2K exactly; values between mesh points are interpolated.

* **Full basis**: most accurate when the k mesh is dense enough, and unoccupied bands are usable too. As a rule of thumb, "(k points) × (cell edge)" should reach at least 15–18 Å; otherwise the interpolated S ceases to be positive definite and the program refuses to run.
* **Minimal basis**: matrix elements decay faster, so it works on coarser meshes, but provides occupied bands only.
* Auto mode chooses the method with the smaller estimated error. When the estimate exceeds 0.05 eV, the program warns you to use a denser k mesh; errors at individual points can reach 4 times the estimate.

Occupied bands compared with CP2K's own `&BAND_STRUCTURE` output:

| System | k mesh | Interpolation method | Max diff (eV) | RMS (eV) | Program estimate (eV) |
|---|---|---|---|---|---|
| Silicon | 4×4×4 | Full basis | 0.013 | 0.003 | 0.013 |
| Aluminum | 9×9×9 | Full basis | < 0.001 | < 0.001 | < 0.001 |
| Antiferromagnetic NiO | 4×4×4 | Minimal basis | 0.031 | 0.004 | 0.028 |
| GaN | 4×4×3 | Minimal basis | 0.061 | 0.007 | 0.016 |
| MgO | 4×4×4 | Minimal basis | 0.154 | 0.021 | 0.095 (warning issued) |
| MgO | 5×5×5 | Minimal basis | 0.066 | 0.015 | 0.019 |
| MgO | 6×6×6 | Minimal basis | 0.035 | 0.011 | 0.013 |
| LiCoO₂ | 4×4×4 | Minimal basis | 0.225 | 0.020 | Cannot estimate (warning issued) |

COHP for every band is computed from the same interpolated matrices; summing over the full k mesh recovers the ICOHP from Section 2.2. The band gap considers only points along the path and will be overestimated if a band edge lies off the path.

---

## 3. Charges and Atomic PDOS

* Mulliken weight: pμn = Re[C*μn (S C)μn] (individual AOs can be slightly negative; all AOs sum to 1). Löwdin weight: |Qμn|².
* Atomic population = Σ wₖ fₙₖ pμn (summed over the atom's AOs); charge = Z_eff − population (pseudopotential valence charge). UKS also gives the magnetic moment (up − down).
* Atomic PDOS = Σ g wₖ pμn G(E − εₙₖ), decomposed by s/p/d/f, magnetic quantum number, or basis shell; atom groups accept element symbols or index ranges (e.g., `3,5,7-9`).

---

## 4. Exported Files

| File | Contents |
|---|---|
| `*_bonds.csv` | Per bond: atoms, elements, translation R, bond length, spin-resolved ICOHP/ICOOP/ICOBI, status |
| `*_COHP/COOP/COBI_curves.csv` | Broadened curves and cumulative integrals |
| `*_orbital_integrals.csv` | Orbital-resolved integrals |
| `*_charges.csv`, `*_grosspop.csv` | Atomic charges, magnetic moments, orbital populations |
| `*_atom_pdos.csv` | Per-atom PDOS decomposed by magnetic quantum number |
| `*_summary.txt` | Results summary and methods paragraph (Chinese and English) |
| `*_origin_*.txt` | Text files ready to import directly into Origin (when `--origin` or checkbox is enabled) |
| `*_bands.csv`, `*_bands_projected.csv`, `*_bands_ticks.csv` | Bands, per-band orbital weights and COHP, high-symmetry tick positions |
| `*_report.json` | Input SHA256 hashes, parameters, check results, all integrals |
| `COHPCAR / COOPCAR / COBICAR.lobster` | LOBSTER-format curves (E−E_F, with Average column); COHP and COOP are single-direction values, half of the CSV |
| `ICOHPLIST / ICOOPLIST / ICOBILIST.lobster` | LOBSTER 4.x list format (with translations); COHP and COOP are single-direction values, half of the CSV |
| `CHARGE.lobster`, `GROSSPOP.lobster`, `DOSCAR.lobster`, `POSCAR` | Readable by pymatgen / LobsterPy |

The header line of each LOBSTER-format file notes that the data come from CP2K Gaussian AOs, **not from a LOBSTER projection**; relative trends within the same CP2K basis set are comparable, while absolute values should not be compared directly with VASP+LOBSTER. PAIR-mode bonds are not written to LOBSTER files.

---

## 5. Not Implemented / Limitations

* When `AO_EXPORT_TYPE` is `GTO_BASIS` (no S(k)): if NMO = NAO, S is reconstructed as (CC†)⁻¹; otherwise only RAW-gauge COHP can be computed.

* Supported `.mokp` format versions are 2.0 and 2.1. Newer versions are still read with a note that they are untested; spin-orbit coupling (SOC) spinor data in version 2.2 are skipped, using only the scalar orbitals without SOC, with a warning.
* Non-collinear magnetism and SOC; multicenter COBI; LOBSTER Madelung energies and BWDF.
* Point-group symmetry-reduced k meshes: IMAGE mode is unavailable; PAIR mode and atomic populations are meaningful only after averaging over symmetry-equivalent bonds or atoms (summing over irreducible k points does not preserve single-bond symmetry), so use `SYMMETRY F` for production runs. Time-reversal-only reduced meshes (CP2K default `FULL_GRID F`, `SYMMETRY F`, about half as many k points) are unfolded automatically to the full mesh using H(−k)=H(k)*, S(−k)=S(k)*, and C(−k)=C(k)* (v1.1.0).
* Even Monkhorst–Pack meshes omit the Γ point and break point-group symmetry in fcc, hexagonal, and similar lattices (for Si 4×4×4, the four equivalent Si–Si bonds differ by about 3% in ICOHP); use an odd mesh when exact equivalence is required.
* Memory scales as roughly nk × NAO × NMO complex numbers (for MO coefficients); for very large systems, reduce the k mesh or compute only COOP/COBI.

## References

* R. Dronskowski, P. E. Blöchl, *J. Phys. Chem.* **97**, 8617 (1993) — COHP
* S. Maintz, V. L. Deringer, A. L. Tchougréeff, R. Dronskowski, *J. Comput. Chem.* **37**, 1030 (2016) — LOBSTER
* P. C. Müller, C. Ertural, J. Hempelmann, R. Dronskowski, *J. Phys. Chem. C* **125**, 7959 (2021) — COBI
* G. Knizia, *J. Chem. Theory Comput.* **9**, 4834 (2013) — Intrinsic atomic orbitals (minimal-basis projection)
* J. R. Yates, X. Wang, D. Vanderbilt, I. Souza, *Phys. Rev. B* **75**, 195121 (2007) — Band interpolation from a k mesh
* I. Mayer, *Chem. Phys. Lett.* **97**, 270 (1983) — Mayer bond order
* N. Börnsen, B. Meyer, O. Grotheer, M. Fähnle, *J. Phys.: Condens. Matter* **11**, L287 (1999); G. Bester, M. Fähnle, *J. Phys.: Condens. Matter* **13**, 11541 (2001) — Covalent bond energy E_cov (shift-invariant COHP in a non-orthogonal basis)
* CP2K 2026.2 source code: `kpoint_mo_dump.F`, `qs_scf_csr_write.F`, `kpoint_methods.F`, `qs_neighbor_lists.F`, `qs_dos.F`, `qs_pdos.F`
