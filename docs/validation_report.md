# Validation report

## Environment and tests

The local build used Python 3.13.2, NumPy 2.5.5, Matplotlib 3.11.2, pytest 9.2.0 and XeLaTeX from TeX Live 2026 on Windows. The package installed into an isolated Python environment. All 21 pytest cases passed. Checks include linear and manufactured solutions, a one-interior-node grid, arbitrary Dirichlet values, independent dense matrix assembly, an independent exponential solution of the thermal equation, and failure tests for invalid inputs and unsafe pivots. The three examples and the reproduction command ran successfully. The GitHub Actions workflow specifies Python 3.10–3.13. Its hosted runs are pending repository publication.

## Textbook benchmark and comparison to the earlier implementation

The analytic differential-equation defect was $6.94\times10^{-16}$ in the infinity norm over 201 sample points. The numerical and analytic endpoint values matched the prescribed data. The largest residual of the $h^2$-scaled system over the six meshes was $8.88\times10^{-16}$.

| Quantity | Earlier calculation | Release candidate |
|---|---:|---:|
| Maximum nodal error at $N=10$ | $4.54938647\times10^{-5}$ | $4.54938647\times10^{-5}$ |
| Maximum nodal error at $N=320$ | $4.47290436\times10^{-8}$ | $4.47290298\times10^{-8}$ |
| Fitted log–log slope | 1.99828090 | 1.99828095 |
| Finest-pair order | 1.99997171 | 1.99997235 |

The refactor evaluates the lower and upper stencil coefficients separately from their formulas. The discretization and mesh sizes are the same. Across all six meshes, the observed maximum-error values differed by at most $2.38\times10^{-14}$. This is consistent with rounding during assembly and elimination. See the generated [convergence data](../results/convergence.csv) for full precision and error ratios.

## Wall model and sensitivity

At the published baseline, all computed temperatures agreed with the earlier calculation to floating-point precision. The numerical midpoint was 309.35941355 K and the analytical midpoint was 309.35937368 K. The maximum nodal difference was $3.99444631\times10^{-5}$ K. The scaled system residual was $3.55\times10^{-15}$ K. The exact wall formula satisfied the two prescribed endpoint temperatures. Its interior ODE defect was about $8.57\times10^{-8}$ K/m², about $2.3\times10^{-15}$ relative to the largest term of the equation.

| Convection coefficient (kW/(m²·K)) | Midpoint (K) | Lateral heat rate (W/m) | Base axial rate (W/m) | Tip axial rate (W/m) |
|---:|---:|---:|---:|---:|
| 25 | 309.83635 | 264.23 | 427.96 | 163.76 |
| 50 | 309.35941 | 511.60 | 561.33 | 49.86 |
| 75 | 308.91945 | 743.98 | 687.04 | -56.65 |

The heat rates are per meter of channel depth. The baseline heat-balance discrepancy was 0.1301 W/m, about 0.025% of the lateral rate. In the highest-convection case, the negative tip rate means heat enters the wall from the prescribed-temperature cover side. Across the sweep, the largest temperature discrepancy from the corresponding analytic solution was $8.31\times10^{-5}$ K. The sensitivity uses the same imposed endpoints in each case. It describes the isolated numerical model and its boundary assumptions. Measurements would be needed to establish physical prediction accuracy.

## Poster and public files

The public PDF was compiled twice from the public source and verified as one A1 portrait page, 594.000 × 841.001 mm within the PDF coordinate precision. The poster was visually reviewed for spacing, labels, geometry and clipping. All drawing elements are vector and all font resources are embedded. The public package contains generated data and original scientific figures alongside the code, documentation and workflow. Both original co-authors are named in the README, citation metadata and poster.
