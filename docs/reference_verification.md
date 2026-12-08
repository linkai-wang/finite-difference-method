# Reference verification

## [1] Textbook boundary-value problem

R. L. Burden and J. D. Faires, *Numerical Analysis*, 9th ed. Boston, MA, Brooks/Cole, Cengage Learning, 2011. ISBN 978-0-538-73351-9.

- Chapter 11, §11.3, *Finite-Difference Methods for Linear Problems*, Example 1 on printed page 688 supplies the differential equation, the two boundary values, and the finite-difference comparison in Table 11.3. The book's $N=9$ counts interior nodes. The project uses $N=10$ intervals for the same mesh, with $h=0.1$. [Publisher catalog](https://www.cengage.co.in/book-list/print/numerical-analysis-c2).
- Chapter 11, §11.1, Example 2 on printed page 676 gives the same BVP and its exact solution, including the two integration constants. The project evaluates those constants from their exact expressions.

The textbook equation in the project's sign convention is

$$
u''(x)+\frac{2}{x}u'(x)-\frac{2}{x^2}u(x)=\frac{\sin(\ln x)}{x^2},\qquad u(1)=1,\quad u(2)=2.
$$

At $x=1.3$, the independently computed numerical and analytical values are 1.28333687 and 1.28338236 at eight decimal places. The project independently solves the discrete system and uses the textbook exact solution to conduct additional mesh refinements.

## [2] Copper wall in a microchannel heat sink

S.-M. Kim and I. Mudawar, “Analytical heat diffusion models for different micro-channel heat sink cross-sectional geometries,” *International Journal of Heat and Mass Transfer*, vol. 53, nos. 19–20, pp. 4002–4016, September 2010. DOI `10.1016/j.ijheatmasstransfer.2010.05.019`. [Publisher record](https://www.sciencedirect.com/science/article/abs/pii/S0017931010002619), [DOI](https://doi.org/10.1016/j.ijheatmasstransfer.2010.05.019), [published article hosted by Purdue University](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf).

### Model locations

- Section 2 and Eqs. (5)–(6), p. 4003, derive the steady one-dimensional fin equation. Figure 2(a), p. 4004, shows the constant-thickness rectangular fin. [Governing equation and assumptions](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=2), [rectangular fin geometry](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=3).
- Section 2.1.2 and Eqs. (8), (13)–(17), p. 4005, give the coefficient, prescribed base and tip temperatures, closed-form temperature, and axial heat rates. Section 3.1 and Fig. 3(a), p. 4007, place the fin between channels in a heat-sink unit cell. Eqs. (45)–(47) express the rectangular wall heat rates and coefficient in the unit-cell notation. [Rectangular-fin solution](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=4), [rectangular heat-sink unit cell](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=6).

The project sets $\theta(x)=T(x)-T_f$ and uses $\theta''-m^2\theta=0$ over $0\le x\le L$, with $m^2=2h_c/(k\delta)$ in $\mathrm{m}^{-2}$. Here $x$ runs from the hot-side base to the cover-side tip. Copper conducts heat along the wall. Both lateral faces transfer heat to the coolant by convection. The source equation assumes steady one-dimensional conduction, a constant section and conductivity, uniform coolant temperature and convection coefficient, and zero internal heat generation.

The project solves the isolated wall with the paper's printed interface temperatures as Dirichlet data. This adapts the paper's monolithic rectangular unit-cell case to a single BVP. The base and cover heat balances and the two-dimensional simulation lie outside this wall calculation. All physical input values below come from the publication. The numerical mesh of 40 intervals is a project choice.

| Quantity | Value used | Location in published article |
|---|---:|---|
| Wall length $L=H_{ch}$ | 528 µm | Table 1, p. 4010, rectangular high-aspect-ratio case |
| Wall thickness $\delta=W_s$ | 86 µm | Table 1, p. 4010, same row group. Uses the printed dimension directly |
| Copper conductivity $k$ | 387.6 W/(m·K) | Fig. 5(b), p. 4012, and §4, p. 4013 |
| Convection coefficient $h_c$ | 50,000 W/(m²·K) | Fig. 5(b), p. 4012, and §4, p. 4013 |
| Bulk coolant temperature $T_f$ | 300 K | Fig. 5(b), p. 4012, and §4, p. 4013 |
| Interface temperature $T(0)=T_{fin}$ | 312.62 K | Table 2, p. 4015, rectangular 1D analytical column |
| Interface temperature $T(L)=T_2$ | 308.09 K | Table 2, p. 4015, rectangular 1D analytical column |

[Table 1](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=9), [Figure 5](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=11), [simulation parameters](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=12), [Table 2](https://engineering.purdue.edu/mudawar/files/articles-all/2010/2010-03.pdf#page=14).

### Quantitative comparison

With $\theta_b=T_{fin}-T_f$ and $\theta_t=T_2-T_f$, Eq. (15) gives the verification curve

$$
T(x)=T_f+\frac{\theta_b\sinh\!\bigl(m(L-x)\bigr)+\theta_t\sinh(mx)}{\sinh(mL)}.
$$

The numerical temperature at $x=L/2$ is 309.359414 K. Eq. (15) gives 309.359374 K with the same printed input values. The maximum pointwise temperature difference over the 40-interval mesh is $3.99445\times10^{-5}$ K. This measures discretization error for the adopted wall model. The paper tabulates the two interface temperatures to 0.01 K, so the additional digits only support a numerical comparison within the model.

| Axial heat rate per metre of channel depth | Project finite differences (W/m) | Exact wall solution with printed inputs (W/m) | Published Table 2, rectangular 1D analytical (W/m) |
|---|---:|---:|---:|
| Into the wall at the base | 561.328 | 561.435 | 561.63 |
| Out of the wall at the tip | 49.858 | 49.858 | 50.14 |

The numerical heat rates use second-order one-sided endpoint derivatives and Fourier's law. The temperature stays above the 300 K coolant temperature and decreases along the wall. The temperature gradient and axial heat rate are smaller in magnitude at the tip because the two lateral faces transfer heat to the coolant. The project computes a lateral heat rate of 511.600 W/m and a three-term heat-balance discrepancy of 0.130 W/m. The published heat rates are values from the source's analytical unit-cell model. The project rates use the printed interface temperatures as inputs, with independent finite-difference and closed-form calculations.

