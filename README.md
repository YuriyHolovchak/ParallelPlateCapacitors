# Parallel Plate Capacitors – Computational Electrostatics

## Overview

This project implements a numerical solution of a two-dimensional electrostatic boundary-value problem using C++.

The simulation calculates the electric potential distribution between two parallel plate electrodes maintained at opposite electric potentials. The system is represented using a two-dimensional square grid, and the electrostatic potential is determined by solving the discretized Laplace equation.

The numerical method combines the **finite difference method** with the **LAPACK DGESV linear system solver** to obtain the potential at each grid point.

The project demonstrates the application of numerical methods and computational linear algebra to electrostatic problems.

## 1. Physical Model

The simulation represents a two-dimensional cross-section of a parallel plate capacitor.

Two finite electrode segments are placed inside a square computational domain:

- The upper electrode is maintained at +10 V.
- The lower electrode is maintained at -10 V.
- The outer boundary of the computational domain is intended to be maintained at 0 V.

The potential difference between the two electrodes is:

```text
Delta V = V_positive - V_negative
Delta V = 10 - (-10)
Delta V = 20 V
```

The electrodes are represented as finite line segments within the computational grid rather than as three-dimensional plates.

Consequently, the model represents a two-dimensional electrostatic approximation and does not explicitly account for the full three-dimensional geometry of a physical capacitor.

### 1.1 Computational Grid

The simulation uses a square grid with the following configuration:

| Parameter | Value | Description |
|---|---:|---|
| N | 90 | Number of grid points along each dimension |
| Grid dimensions | 90 × 90 | Total grid size |
| Total grid points | 8,100 | Number of potential unknowns |
| Positive electrode row | 30 | Grid row containing the positive electrode |
| Negative electrode row | 60 | Grid row containing the negative electrode |
| Electrode column range | 30–60 | Column indices occupied by each electrode |
| Positive electrode potential | +10 V | Applied positive potential |
| Negative electrode potential | -10 V | Applied negative potential |
| Outer boundary potential | 0 V | Intended grounded boundary condition |

The positive and negative electrodes are positioned at different rows of the computational grid.

Each electrode extends from column 30 to column 60, inclusive, corresponding to 31 grid points.

The separation between the electrode rows is 30 grid intervals.

## 2. Electrostatic Potential and Laplace's Equation

In a charge-free region with uniform permittivity, the electrostatic potential satisfies Laplace's equation:

```text
nabla^2 Phi = 0
```

In two Cartesian dimensions, this becomes:

```text
d^2(Phi)/dx^2 + d^2(Phi)/dy^2 = 0
```

where Phi represents the electric potential.

The solution describes how the electric potential varies throughout the computational domain, subject to the specified electrode and outer-boundary potentials.

### 2.1 Boundary Conditions

The simulation uses Dirichlet boundary conditions, meaning that the potential is prescribed at selected grid points.

The intended conditions are:

**Positive electrode:**

```text
Phi = +10 V
```

**Negative electrode:**

```text
Phi = -10 V
```

**Outer boundary:**

```text
Phi = 0 V
```

The potential at the remaining interior grid points is calculated by solving the discretized Laplace equation.

These conditions define the electrostatic boundary-value problem.

## 3. Numerical Method: Finite Differences

The Laplace equation is solved using the finite difference method.

Instead of calculating continuous derivatives directly, the second spatial derivatives are approximated using neighboring grid points.

For a uniformly spaced two-dimensional grid, the second derivatives are approximated by:

```text
d^2(Phi)/dx^2 approximately =
    [Phi(i+1,j) - 2*Phi(i,j) + Phi(i-1,j)] / dx^2
```

```text
d^2(Phi)/dy^2 approximately =
    [Phi(i,j+1) - 2*Phi(i,j) + Phi(i,j-1)] / dy^2
```

Assuming equal grid spacing in both directions:

```text
dx = dy = h
```

Substitution into Laplace's equation produces the five-point finite difference stencil:

```text
Phi(i+1,j) + Phi(i-1,j)
+ Phi(i,j+1) + Phi(i,j-1)
- 4*Phi(i,j) = 0
```

This equation relates the potential at an interior grid point to the potentials at its four nearest neighbors.

The implementation constructs a linear system containing the equations for all grid points.

## 4. Matrix Construction

The finite difference equations are assembled into a matrix equation:

```text
A * Phi = b
```

where:

- A is the coefficient matrix.
- Phi is the vector containing the unknown electric potentials.
- b is the right-hand-side vector containing the prescribed boundary and electrode values.

The two-dimensional grid is converted into a one-dimensional index:

```text
p = N*(i-1) + (j-1)
```

This allows each grid point to be represented by a row and column in the linear system.

### 4.1 Interior Grid Points

For interior points that are not part of an electrode, the matrix coefficients are:

| Position | Coefficient |
|---|---:|
| Above | +1 |
| Below | +1 |
| Left | +1 |
| Right | +1 |
| Center | -4 |

The corresponding right-hand-side value is zero.

### 4.2 Boundary and Electrode Conditions

For a grid point with a prescribed potential, its corresponding matrix equation is replaced by:

```text
Phi(p) = V_fixed
```

This is implemented by setting the diagonal matrix coefficient to 1 and assigning the specified voltage to the right-hand-side vector.

The positive electrode receives +10 V, while the negative electrode receives -10 V.

The outer boundaries are intended to receive zero potential.

## 5. Linear System Solution: LAPACK DGESV

After constructing the coefficient matrix and right-hand-side vector, the program solves the resulting linear system using **LAPACK DGESV**.

DGESV is a general-purpose linear system solver that uses LU factorization with partial pivoting.

The mathematical system is:

```text
A * Phi = b
```

The solver determines the potential vector Phi that satisfies the assembled system.

### 5.1 LAPACK Configuration

The implementation uses the following arguments:

| Parameter | Description |
|---|---|
| N | Dimension of the coefficient matrix |
| NRHS | Number of right-hand-side vectors, set to 1 |
| A | Coefficient matrix |
| LDA | Leading dimension of the matrix |
| IPIV | Pivot indices generated during factorization |
| B | Right-hand-side vector, overwritten by the solution |
| LDB | Leading dimension of the right-hand-side array |
| INFO | Status returned by LAPACK |

The matrix is stored in column-major order, which is compatible with the Fortran LAPACK interface.

The program checks the returned INFO value to determine whether the solver encountered an error.

If the solution is successful, the resulting vector contains the calculated potential at every grid point.

## 6. Output and Data Export

The program exports the calculated electrostatic potential distribution into:

`solution.txt`

The file contains a 90 × 90 array of numerical potential values.

Each row represents one grid row, and each column represents one grid column.

The output format is space-separated, allowing it to be imported into MATLAB or other numerical analysis and visualization software.

The file contains:

- 90 rows.
- 90 potential values per row.
- 8,100 total potential values.

No coordinate information or header row is included in the exported file. Grid coordinates must therefore be reconstructed from the row and column indices if spatial visualization is required.

The resulting data can be used to generate:

- Two-dimensional electric potential maps.
- Three-dimensional surface plots of the potential distribution.
- Equipotential contour plots.

These visualizations are not generated directly by the current C++ implementation.

The program does not currently calculate the electric field, surface charge distribution, or capacitance.

## 7. Implementation Details

The project is written in C++ and uses the standard library together with LAPACK.

Its main implementation components include:

**Grid initialization**

Defines the computational domain, electrode positions, and applied potentials.

**Boundary condition construction**

Assigns the prescribed potential values to the outer boundaries and electrode locations.

**Finite difference matrix construction**

Builds the coefficient matrix using the five-point stencil for the two-dimensional Laplace equation.

**Electrode handling**

Replaces the corresponding grid equations with fixed-potential constraints for the positive and negative electrodes.

**LAPACK DGESV**

Solves the assembled linear system using LU factorization with partial pivoting.

**Data export**

Writes the resulting two-dimensional potential distribution to `solution.txt`.

The implementation uses:

- Two-dimensional Cartesian grids.
- Electrostatic boundary conditions.
- Laplace's equation.
- Finite difference discretization.
- Dense matrix construction.
- LU decomposition.
- LAPACK numerical routines.
- Scientific data export.

## 8. Requirements

The project requires:

- C++ compiler supporting C++11 or later.
- LAPACK library.
- BLAS library.
- Standard C++ library.

Unlike projects relying exclusively on the C++ standard library, this implementation requires external numerical libraries.

## 9. Compilation and Execution

### Linux

Install the LAPACK and BLAS development libraries on Ubuntu or Debian:

```bash
sudo apt update
sudo apt install g++ liblapack-dev libblas-dev
```

Compile the project from the repository directory:

```bash
g++ -std=c++11 -O2 ParallelPlateCapacitor.cpp -llapack -lblas -o parallel_plate_capacitors
```

Run the executable:

```bash
./parallel_plate_capacitors
```

The program generates `solution.txt` in the current working directory.

**Platform note:** The source calls the Fortran LAPACK symbol `dgesv_` directly. Its symbol naming and calling convention must be compatible with the installed LAPACK implementation. Other operating systems or LAPACK distributions may require different linking or an appropriate LAPACK C interface.

## 10. Numerical Considerations and Limitations

Several implementation details are important when interpreting the calculated potential distribution.

- The model represents a two-dimensional cross-section rather than a complete three-dimensional parallel plate capacitor.
- The electrode segments have finite lengths, so edge effects are part of the modeled geometry.
- The code does not explicitly specify the physical dimensions of the computational domain or the grid spacing. Consequently, the potential values can be interpreted in volts, but electric field values in V/m cannot be obtained without establishing a physical length scale.
- The simulation solves for electric potential only. It does not calculate electric field strength, charge density, stored energy, or capacitance.
- The finite difference approximation introduces discretization errors that depend on the grid resolution.
- The coefficient matrix is stored as a dense matrix, despite containing mostly zero entries because of the finite difference stencil.
- The dense LAPACK solver performs a general linear system solution rather than exploiting the sparse structure of the underlying finite difference problem.

### Boundary-condition implementation note

The plate-handling loops in the current source include the first and last columns when assigning finite difference stencils outside the electrode segments.

Specifically, the loops include grid locations where the electrode rows intersect the outer boundary.

This overwrites four previously assigned outer-boundary equations and can introduce unintended couplings through the flattened matrix indexing.

The corresponding column ranges should exclude the outermost boundary columns so that all grounded boundary conditions remain intact.

The README describes the intended physical boundary conditions, but the current implementation should be corrected at these four locations before treating the numerical potential map as a fully consistent solution of that boundary-value problem.

### Computational considerations

The simulation uses:

```text
N = 90
Total unknowns = N*N = 8,100
```

The dense coefficient matrix contains:

```text
8,100 * 8,100 = 65,610,000 double values
```

Since each double-precision value occupies 8 bytes, the matrix requires approximately:

```text
Memory = 524,880,000 bytes
       = 500.5 MiB
```

This does not include additional memory used by the right-hand-side vector, pivot indices, and LAPACK workspace.

The dense LU factorization has computational complexity proportional to:

```text
O(8,100^3)
```

A more efficient implementation could exploit the sparse structure of the five-point finite difference stencil using a sparse linear system solver.

## 11. Project Structure

The repository is organized as follows:

```text
ParallelPlateCapacitors/
├── README.md
├── ParallelPlateCapacitor.cpp
└── ElectrostaticsComputational.pptx
```

The PowerPoint presentation accompanies the source code as additional project material.

## 12. References and Acknowledgments

1. A. Yew, "Numerical Differentiation: Finite Differences," Brown University, 2011.

   https://www.dam.brown.edu/people/alcyew/handouts/numdiff.pdf

2. LAPACK, "DGESV: Solves a General System of Linear Equations Using LU Factorization."

   https://www.netlib.org/lapack/

3. The source-code comments acknowledge that the C++ implementation was restructured from a MATLAB program named `gausmat`, provided by Dr. Oelgoetz of Austin Peay State University.

---

**Technologies and concepts:** C++ | Computational Physics | Electrostatics | Parallel Plate Capacitors | Laplace's Equation | Finite Difference Method | Boundary Value Problems | Linear Algebra | LU Factorization | LAPACK | BLAS | Scientific Computing
