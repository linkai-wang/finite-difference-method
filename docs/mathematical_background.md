# Mathematical background

## Taylor expansion and the stencil

Write $x_i=a+ih$ with $h=(b-a)/N$. Expanding $u(x_i+h)$ and $u(x_i-h)$ and taking their difference cancels the even terms. Adding the expansions cancels the odd terms. This gives

$$D_0u_i=\frac{u(x_{i+1})-u(x_{i-1})}{2h}=u'(x_i)+\frac{h^2}{6}u^{(3)}(x_i)+O(h^4),$$

$$D_2u_i=\frac{u(x_{i-1})-2u(x_i)+u(x_{i+1})}{h^2}=u''(x_i)+\frac{h^2}{12}u^{(4)}(x_i)+O(h^4).$$

The displayed remainders require sufficiently many bounded derivatives. Each leading derivative error is proportional to $h^2$ under the smoothness assumptions.

## Discrete system and boundaries

Write $p_i=p(x_i)$, $q_i=q(x_i)$ and $f_i=f(x_i)$. Multiplying the centered equation by $h^2$ gives

$$\left(1-\frac{hp_i}{2}\right)U_{i-1}+(-2+h^2q_i)U_i+\left(1+\frac{hp_i}{2}\right)U_{i+1}=h^2 f_i.$$

Given $U_0=\alpha$ and $U_N=\beta$, subtract the first row's left-end term and last row's right-end term from the respective right-hand sides. For $N=2$, both corrections apply to the same row. The remaining $N-1$ unknowns form a tridiagonal system $AU=b$.

## Thomas elimination

In the forward sweep, divide each subdiagonal entry by the preceding pivot and use the multiplier to update the next main-diagonal entry and right-hand side. The backward sweep starts at the last interior node and substitutes toward the first. This requires $O(N)$ operations and storage. The code compares each pivot with eight machine epsilons times the largest original stencil coefficient in its row. This catches small local pivots but does not estimate the condition number. A nonsingular tridiagonal matrix may still need row exchanges.

## Three error measures

- Truncation error is the error in the centered derivative approximations applied to the exact function. Scaling the row by $h^2$ scales its defect by $h^2$ as well.
- The computed algebraic residual is $\|AU-b\|_\infty$ in the scaled matrix. It measures how well the computed values solve the discrete linear system.
- The global nodal error is $E(h)=\max_i|U_i-u(x_i)|$. For a sufficiently smooth solution and stable discretization it can scale as $h^2$. Then $E(h)/E(h/2)$ approaches four. Roundoff or instability can disrupt that behavior.
