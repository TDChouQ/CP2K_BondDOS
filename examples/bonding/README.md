# Bonding examples

[中文](README.zh-CN.md)

Eight small crystals with the CP2K input, the output needed by CP2K BondDOS, and reference results.

| Example | Shows | Bond | Length (Å) | −ICOHP, minimal basis (eV) | −ICOHP, LOBSTER (eV) | ICOBI, minimal basis | ICOBI, LOBSTER |
|---|---|---|---|---|---|---|---|
| `silicon` | covalent bond; band structure from the k mesh | Si–Si | 2.351 | 12.26 | 9.15 | 0.933 | 0.944 |
| `diamond` | strong covalent bond | C–C | 1.547 | 22.49 | 19.17 | 0.955 | 0.956 |
| `GaN` | polar covalent bond, Ga 3d electrons in the valence shell | Ga–N | 1.968 | 12.57 | 10.09 | 0.734 | 0.654 |
| `MgO` | ionic bond: small ICOBI | Mg–O | 2.120 | 2.19 | 1.83 | 0.118 | 0.105 |
| `aluminium` | simple metal with smearing | Al–Al | 2.857 | 3.32 | 2.84 | 0.223 | 0.226 |
| `iron` | ferromagnetic metal, first and second neighbours | Fe–Fe | 2.451 | 2.46 | 1.46 | 0.280 | 0.196 |
|  |  | Fe–Fe | 2.830 | 0.68 | 0.51 | 0.085 | 0.057 |
| `NiO` | antiferromagnet with +U, two spin channels | Ni–O | 2.085 | 3.06 | 2.57 | 0.213 | 0.158 |
| `LiCoO2` | battery cathode, coordination polyhedra, +U | Co–O | 1.921 | 5.33 | 4.43 | 0.413 | 0.385 |
|  |  | Li–O | 2.093 | 1.76 | 1.65 | 0.075 | 0.078 |

−ICOHP is the sum of both directions A→B and B→A, as in the window, the CSV files and JSON; the LOBSTER values (LOBSTER 5.1.1 with VASP) are multiplied by 2 to match. `reference.json` has all numbers, also those of the original CP2K basis (`ao`).

## Repeat the results without running CP2K

Download the output files from the [release page](https://github.com/TDChouQ/CP2K_BondDOS/releases): `bonding-examples.zip` (silicon, diamond, GaN, MgO, aluminium, LiCoO2) and `bonding-examples-magnetic.zip` (iron, NiO). Unpack both into the same folder, for example `data`, then

```bash
python examples/bonding/check.py data             # all examples, or data/silicon for one
```

prints every value next to the reference and ends with exit code 0 when all agree (−ICOHP within 0.005 eV, ICOBI within 0.001).

The same folders work in the window (drop a folder into it) and on the command line:

```bash
cp2k-bonddos cohp data/silicon --auto 2.0 2.6 --basis minimal --plot
cp2k-bonddos bands data/silicon --plot
cp2k-bonddos env data/LiCoO2 --basis minimal
cp2k-bonddos compare data/MgO data/NiO data/LiCoO2 --auto 1.8 2.2 --basis minimal
```

## Run CP2K yourself

Each folder has a `cp2k.inp` for CP2K 2026.2 (PBE, DZVP-MOLOPT-SR-GTH, single point). Basis sets and potentials come from the data folder of CP2K. Run every example in its own folder with the same name, then use `check.py` on the parent folder. Another CP2K version or basis set changes the last digits, so small differences there are normal.

```bash
mkdir -p data/silicon && cp examples/bonding/silicon/cp2k.inp data/silicon && cd data/silicon
mpirun -np 4 cp2k.psmp -i cp2k.inp -o cp2k.out
```

The k meshes are chosen for short run times. Check the convergence with the mesh before you use such numbers in a paper.
