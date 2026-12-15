<div align="center">

<h1>tblitex</h1>
<h3>tblite eXtensions: GFN0-xTB and divide-and-conquer xTB</h3>

[![License: LGPL v3](https://img.shields.io/badge/license-LGPL_v3-coral.svg)](COPYING.LESSER)
[![Version](https://img.shields.io/badge/version-0.0.1-blue.svg)](meson.build)
[![Fortran](https://img.shields.io/badge/language-Fortran-734f96.svg)](https://fortran-lang.org)
[![Build: Meson](https://img.shields.io/badge/build-Meson-39207c.svg)](https://mesonbuild.com)
[![Build: CMake](https://img.shields.io/badge/build-CMake-064f8c.svg)](https://cmake.org)
[![Parallel: OpenMP | MPI](https://img.shields.io/badge/parallel-OpenMP_%7C_MPI-2ea44f.svg)](#parallelism)

[Methods](#methods) ·
[Usage](#usage) ·
[Building](#building) ·
[References](#references) ·
[License](#license)

</div>

Additional Hamiltonians, algorithms, and drivers built on top of the
[`tblite`](https://github.com/tblite/tblite) library infrastructure, using the
[`response` fork](https://github.com/pprcht/tblite/tree/response) of tblite. 
tblitex ships an optional standalone command-line program (`tblitex`) with an MPI build (`tblitex-mpi`), and a
molecular-dynamics driver. The code follows the general tblite coding conventions, but it is a
separate project that builds on top of the tblite code base and is not part of tblite itself. 
It is intended for linking *together* with tblite in other projects to provide the additional methods.

## Methods

| `--method` | Description | Energy + gradient | Hessian + dipole gradient |
|---|---|:---:|:---:|
| `gfn0`    | Non-self-consistent GFN0-xTB | analytic | analytic |
| `dc-gfn1` | Reduced-scaling divide-and-conquer GFN1-xTB | analytic | |
| `dc-gfn2` | Divide-and-conquer GFN2-xTB (multipole electrostatics) | analytic | |
| `dc-gfn0` | Divide-and-conquer GFN0-xTB (non-SCF, one-shot per subsystem) | analytic | |
| `gfn1`, `gfn2` | Conventional GFN1-xTB and GFN2-xTB from tblite, as the reference for the DC variants | analytic | numeric Hessian |

All methods support single-point energies and analytic gradients (`--grad`), and can drive a
molecular-dynamics run (`--md`). For `gfn0`, `--hess` and `--dipgrad` add the analytic nuclear
Hessian and dipole gradient, in the gas phase or with implicit solvation. Analytic Hessians,
polarizabilities and their derivatives for GFN1/GFN2-xTB are provided by the tblite fork
through its own interfaces, not by this program.

The DC-g-xTB method described in our [preprint](https://doi.org/10.26434/chemrxiv.15007156/v1) is
not included yet. It will be added once the Grimme group has released its g-xTB code in tblite.

<details>
<summary><b>GFN0-xTB</b></summary>

<br>

A non-self-consistent (non-SCF) semiempirical tight-binding method based on
[Pracht et al.](https://doi.org/10.26434/chemrxiv.8326202.v1) GFN0-xTB avoids the
self-consistent charge iterations of GFN1/GFN2-xTB entirely: charges are obtained from a single
EEQ (electronegativity equilibration) calculation and the Hamiltonian is diagonalized once. This
makes GFN0-xTB substantially faster, at the cost of some accuracy compared to SCC-based methods.

- **Energy contributions**: extended Hückel (H0) + EEQ electrostatics + D4 dispersion +
  short-range bond (SRB) correction + EN-scaled repulsion.
- **Periodic systems (experimental)**: partially supported; results for extended systems should
  be treated with caution.
- **Implicit solvation**: `--alpb <solvent>` or `--gbsa <solvent>` adds the generalized-Born
  kernel and the hydrogen-bond term to the EEQ charge equations and the SASA and reference-state
  terms to the energy, as in xtb. GFN0-xTB has no solvation parametrisation of its own, so the
  GFN2-xTB ALPB/GBSA parameter sets are used. Energies, gradients, dipole gradients and the
  analytic Hessian include solvation; periodic systems and `dc-gfn0` are not supported.
- **Analytic second derivatives**: `--hess` evaluates the nuclear Hessian in closed form,
  without finite differences, and also covers fractional (Fermi-smeared) occupations;
  `--dipgrad` gives the dipole gradient (atomic polar tensor). `--numhess` is the
  finite-difference counterpart for checking.
- **Speed vs. accuracy trade-off**: well suited for fast pre-screening, conformer ranking, or
  initial geometry generation where the full SCC cost of GFN1/GFN2-xTB is prohibitive.

</details>

<details>
<summary><b>Divide-and-Conquer xTB (DC-xTB)</b></summary>

<br>

A reduced-scaling reformulation of xTB based on the divide-and-conquer self-consistent charge
scheme of [Nishida et al.](https://doi.org/10.1002/jcc.70255) The molecular system is partitioned
into overlapping subsystems (a central region plus a buffer of surrounding atoms); each subsystem
Hamiltonian is solved independently and the global density is assembled from the local solutions
via a common Fermi level. Because each subsystem stays bounded in size, the cost grows far more
slowly than the O(N³) of conventional diagonalization. It approaches linear in the number of
subsystems for large systems, though partitioning and buffer overhead keep it short of ideal O(N).

The same partitioning drives three backends:

- **`dc-gfn1`**: the original SCC scheme of Nishida et al.
- **`dc-gfn2`**: GFN2-xTB with anisotropic (multipole) electrostatics.
- **`dc-gfn0`**: a non-SCF backend in which each subsystem is diagonalized once, without
  charge iterations.

Practical notes:

- **Default partitioning**: central-region grid `d_cent = 7.0 Å`, buffer radius `r_buf = 5.0 Å`
  (paper defaults; override with `--d-cent` / `--r-buf`, both in Ångström).
- **SCC convergence**: the DC-SCC can be less stable than the reference implementation. Loosening
  the SCC threshold via `--accuracy` often helps.
- **When to expect a speed-up**: the reduced-scaling advantage only shows for large systems (hundreds of
  atoms or more); for small molecules the partitioning overhead dominates.
- **Relation to reference results**: DC-xTB is an approximation, not an exact reformulation.
  Energies and properties differ slightly from the corresponding conventional calculation, an
  inherent feature of the divide-and-conquer ansatz.
- **Smooth partitioning** (`--smooth`, `--smooth-membership`) is available but experimental; see
  `--help` for the associated tuning options.

</details>

---

## Usage

```sh
tblitex --method dc-gfn2 --grad structure.xyz                 # single point + gradient
tblitex --method dc-gfn1 --charge -1 --etemp 500 mol.xyz      # anion at 500 K electronic temperature
tblitex --method gfn0 --md --mdtime 20 --thermostat csvr mol.xyz   # 20 ps NVT dynamics
tblitex --method gfn0 --alpb water --hess --dipgrad mol.xyz   # solvated Hessian + dipole gradient
tblitex --help                                                # full option list
```

Common options:

| Option | Meaning |
|---|---|
| `--method <name>`        | `gfn0`, `gfn1`, `gfn2`, `dc-gfn1`, `dc-gfn2`, `dc-gfn0` |
| `--grad`                 | analytic gradient (written to `tblite.txt`) |
| `--hess`, `--dipgrad`    | analytic Hessian (written to `tblite_hessian.txt`) and dipole gradient (`gfn0` only) |
| `--numhess`              | numeric Hessian from analytic gradients (`gfn0`, `gfn1`, `gfn2`) |
| `--charge`, `--spin`     | total charge / number of unpaired electrons |
| `--etemp <K>`            | electronic temperature (default 300 K) |
| `--alpb`, `--gbsa <solvent>` | implicit solvation (`gfn0` only, GFN2-xTB parameters) |
| `--accuracy <real>`      | SCC accuracy / threshold scaling (default 1.0) |
| `--d-cent`, `--r-buf`    | DC central-region and buffer size in Å |
| `--threads`, `-T <int>`  | OpenMP / MKL threads |
| `--md`                   | run molecular dynamics (see `--help` for its options) |

### Parallelism

The DC backends parallelize their per-subsystem work with OpenMP (`--threads` /
`OMP_NUM_THREADS`). For multi-node runs, build the MPI executable (`tblitex-mpi`,
`-Dmpi=true`), which distributes subsystems across ranks; on a single node prefer OpenMP.

---

## Building

<details>
<summary><b>Requirements, build commands and options</b></summary>

<br>

The toolchain requirements (Fortran compiler, LAPACK/BLAS) follow those of
[tblite](https://tblite.readthedocs.io). Both [Meson](https://mesonbuild.com) (≥ 1.1.0) and
[CMake](https://cmake.org) (≥ 3.14) builds are supported.

`tblite` is pinned as a git submodule tracking the `response` fork; its own dependencies
(dispersion, charge models) are fetched by Meson. Clone recursively:

```sh
git clone --recursive https://github.com/pracht-lab/tblitex.git
# or, in an existing clone:
git submodule update --init --recursive
```

| | Meson | CMake |
|---|---|---|
| Build | `meson setup build`<br>`meson compile -C build` | `cmake -B build`<br>`cmake --build build` |
| Test  | `meson test -C build` | `ctest --test-dir build` |

Meson options (all in [`meson.options`](meson.options)):

| Option | Default | |
|---|---|---|
| `openmp`      | `true`  | OpenMP shared-memory parallelisation |
| `mpi`         | `false` | MPI executable `tblitex-mpi` |
| `static`      | `false` | fully static binary (OpenMP and LAPACK runtime included) |
| `static-deps` | `false` | link only the subprojects statically |

A fully static binary (Intel runtime, OpenMP and MKL included) can be built with the Meson
`static` option; `static-deps` instead links only the subprojects statically. With the Intel
toolchain (oneAPI environment sourced):

```sh
FC=ifx CC=icx meson setup build-static -Dstatic=true
meson compile -C build-static
```

For GCC this requires the static system archives (`glibc-static`, `libgfortran-static`). The MPI
app (`-Dmpi=true`) is not supported in static builds; use a separate dynamic build directory.

</details>

---

## References

- **GFN0-xTB**, the non-self-consistent tight-binding method:
  P. Pracht, E. Caldeweyher, S. Ehlert, S. Grimme, *ChemRxiv* **2019**.
  [doi:10.26434/chemrxiv.8326202.v1](https://doi.org/10.26434/chemrxiv.8326202.v1)
- **Divide-and-conquer xTB**, the original reduced-scaling SCC scheme:
  Nishida et al., *J. Comput. Chem.* **2025**.
  [doi:10.1002/jcc.70255](https://doi.org/10.1002/jcc.70255)
- **The DC implementation in tblitex**; please cite this work when using the `dc-*` methods:
  P. Pracht, L. B. Dittmer, A. J. Müller, L. S. Rindt, *ChemRxiv* **2026**.
  [doi:10.26434/chemrxiv.15007156/v1](https://doi.org/10.26434/chemrxiv.15007156/v1)
- **GFN1-xTB**:
  S. Grimme, C. Bannwarth, P. Shushkov, *J. Chem. Theory Comput.* **2017**, 13, 1989.
  [doi:10.1021/acs.jctc.7b00118](https://doi.org/10.1021/acs.jctc.7b00118)
- **GFN2-xTB**:
  C. Bannwarth, S. Ehlert, S. Grimme, *J. Chem. Theory Comput.* **2019**, 15, 1652.
  [doi:10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176)

## License

tblitex is free software under the **GNU Lesser General Public License v3 or later**
(LGPL-3.0-or-later), distributed without any warranty.
The LGPL is written as a set of additional permissions on top of the GNU General Public License,
so both texts are shipped: [`COPYING.LESSER`](COPYING.LESSER) holds the LGPL-3.0 terms and
[`COPYING`](COPYING) the GPL-3.0 text they refer to.
