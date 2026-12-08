# Experimental methodology

## Textbook benchmark

On $1\le x\le2$, solve $u''+2u'/x-2u/x^2=\sin(\ln x)/x^2$, with $u(1)=1$ and $u(2)=2$. The exact solution is $C_1x+C_2x^{-2}-0.3\sin(\ln x)-0.1\cos(\ln x)$, with $C_2=[8-12\sin(\ln 2)-4\cos(\ln 2)]/70$ and $C_1=1.1-C_2$. The code differentiates the expression analytically and verifies the equation and boundaries before studying the discrete errors. Chapter 11, §11.3, Example 1 of Burden and Faires uses nine interior nodes, equivalent to ten intervals.

The mesh study doubles the number of intervals from 10 to 320. The observed order between successive grids is $\log_2(E(h)/E(h/2))$. A least-squares fit to $\log E$ versus $\log h$ provides a separate summary. The second-order reference line in the figure is offset vertically for comparison of slopes.

## Copper wall and sensitivity

The paper's analytic subproblem gives $\theta''-2h_c\theta/(k\delta)=0$ for $\theta=T-T_f$. Use its published wall dimensions, conductivity, coolant temperature and prescribed interface temperatures. The project chooses 40 intervals, then uses the same centered solver with $p=f=0$ and $q=-2h_c/(k\delta)$. See the [reference notes](reference_verification.md) for the parameter table and exact profile.

Fourier's law gives axial heat rates per meter of channel depth, $-k\delta T'$. The calculation uses second-order one-sided endpoint differences. Lateral convection is $2h_c\int_0^L(T-T_f)\,dx$, evaluated by the composite trapezoidal rule. The balance check compares the lateral integral with the drop in axial heat flow.

For the illustrative sensitivity experiment, use $h_c=25{,}000$, $50{,}000$ and $75{,}000$ W/(m²·K) with the same geometry, conductivity, coolant temperature, prescribed end temperatures and mesh. These coefficients are half, equal to and one-and-a-half times the paper's baseline. The sweep uses the exact solution at each coefficient as a comparator. The tabulated differences concern that isolated wall at fixed boundary temperatures. The coupled base, cover and coolant evolution remain outside this experiment.

Axial heat flow is positive in the base-to-tip direction. At the highest coefficient the tip rate is negative, so the fixed-temperature tip supplies heat locally. The interior minimum near the tip is consistent with that sign reversal. The monotone temperature check applies to the baseline case.
