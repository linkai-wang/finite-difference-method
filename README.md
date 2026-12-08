# Finite Difference Method: Boundary Value Problems and Heat Transfer

This collaborative undergraduate scientific computing project uses Python to solve linear boundary value problems. It includes a textbook benchmark, a mesh-refinement study and a copper microchannel wall model with a convection sensitivity experiment.

## Method

On a uniform grid with spacing $h$, the centered approximations are

$$u_i'\approx\frac{U_{i+1}-U_{i-1}}{2h},\qquad u_i''\approx\frac{U_{i-1}-2U_i+U_{i+1}}{h^2}.$$

Substituting these formulas into $u''+p(x)u'+q(x)u=f(x)$ gives one linear equation per interior node. The two prescribed endpoint values move to the right-hand side. The remaining tridiagonal system is solved with Thomas elimination in $O(N)$ work and storage. See the [derivation](docs/mathematical_background.md) and [experimental methodology](docs/methodology.md).

## Installation and quick start

Use Python 3.10 or later. From the repository root, create a virtual environment with `python -m venv .venv`. In Windows PowerShell, activate it with `.\.venv\Scripts\Activate.ps1`. On macOS or Linux, use `source .venv/bin/activate`.

```sh
python -m pip install -e ".[dev]"
python -m pytest
python scripts/reproduce.py
```

The following solves $u''=-\pi^2\sin(\pi x)$ on $[0,1]$ with zero endpoint values. Its exact solution is $\sin(\pi x)$.

```python
from math import pi, sin
from fdm_bvp import solve_dirichlet

x, u, residual = solve_dirichlet(
    0, 1, 0, 0, lambda x: 0, lambda x: 0, lambda x: -(pi**2) * sin(pi * x), 40
)
print(x[20], u[20], residual)
```

`residual` is the infinity norm of the $h^2$-scaled discrete equations with the boundary terms moved to the right-hand side. The exact solution is needed to check the nodal error in this example.

## Benchmark results

| Quantity | Computed value |
|---|---:|
| Textbook maximum nodal error, 10 intervals | $4.55\times10^{-5}$ |
| Textbook maximum nodal error, 320 intervals | $4.47\times10^{-8}$ |
| Fitted mesh-refinement slope | 1.99828 |
| Finest-pair observed order | 1.99997 |
| Copper wall maximum nodal error against the analytic profile | $3.99\times10^{-5}$ K |
| Copper wall calculated midpoint temperature | 309.35941 K |

![Textbook solution and log–log convergence comparison](figures/benchmark_and_convergence.png)

![Analytical and numerical wall temperatures and fixed-end sensitivity](figures/wall_and_sensitivity.png)

The heat-transfer result measures numerical agreement within a prescribed-temperature, isolated wall model. The midpoint digits describe computational precision. At fixed end temperatures, increasing the illustrative convection coefficient lowers the midpoint temperature and increases lateral heat flow. The full coupled heat sink could respond differently. See the [validation report](docs/validation_report.md), [heat rates](results/convection_sensitivity.csv) and [nodal profiles](results/convection_profiles.csv).

## Scientific poster

[Download the one-page A1 poster](docs/scientific_poster.pdf) or [view the PNG preview](docs/poster_preview.png). The layout uses vector scientific figures with local XeLaTeX sources in [`poster/`](poster/).

## Reproducibility and layout

`python scripts/reproduce.py` regenerates all CSV and JSON numerical outputs, web images, vector figures and table inputs. Use `--output PATH` to generate to another directory. LaTeX is needed only for the poster. With TeX Live, Lato and Latin Modern Math installed, run `xelatex -halt-on-error -jobname=scientific_poster -output-directory=docs poster/main.tex` twice from the repository root.

```text
src/fdm_bvp/   Solver, experiments and plotting
examples/      Minimal standalone usage scripts
scripts/       Reproduction command
tests/         Numerical and input-validation tests
results/       Generated datasets and LaTeX tables
figures/       Poster PDFs and web PNGs
poster/        XeLaTeX source
docs/          Methodology, sources, validation and poster
.github/       Python CI workflow
```

## Limitations

The solver covers linear second-order one-dimensional problems on uniform grids with two Dirichlet conditions. Thomas elimination requires safe pivots. A pivoting solver can handle some systems that this routine rejects. Second-order convergence depends on smoothness and stability. The thermal example uses fixed, published interface temperatures and a uniform coolant temperature in a steady one-dimensional model. Agreement with its closed form establishes discretization accuracy for that model.

## References

1. R. L. Burden and J. D. Faires, *Numerical Analysis*, 9th ed., Brooks/Cole, Cengage Learning, 2011, pp. 676, 688. [Publisher catalog](https://www.cengage.co.in/book-list/print/numerical-analysis-c2).
2. S.-M. Kim and I. Mudawar, “Analytical heat diffusion models for different micro-channel heat sink cross-sectional geometries,” *International Journal of Heat and Mass Transfer*, 53(19–20), 4002–4016, 2010. [DOI](https://doi.org/10.1016/j.ijheatmasstransfer.2010.05.019).

See [reference verification](docs/reference_verification.md) for the paper’s model details and printed parameter values.

## Contributors

Linkai Wang and Chengzhu Jin jointly developed this project during their undergraduate studies. Both are credited as co-authors of the software and scientific poster. See [CITATION.cff](CITATION.cff) for citation metadata.

## Academic context

This project originated as an undergraduate numerical analysis course project at Wenzhou-Kean University. This is an independent student project and is not an official publication or software product of Wenzhou-Kean University. AI-assisted tools supported implementation, verification, documentation and poster production.

## License

The original project software and documentation are available under the [MIT License](LICENSE). See [third-party notices](THIRD_PARTY_NOTICES.md) for the terms and sources of external components and references.
