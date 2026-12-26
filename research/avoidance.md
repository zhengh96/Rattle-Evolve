# From short exact runs to longer miss probabilities

A miss means a prespecified event did not occur at one observation. Let $s_j$ be the stationary probability of misses on **all** of $j$ consecutive observations. The task is to bound $s_h$ from $s_1,\ldots,s_k$ with $h\ge k$. The observations come from a finite stationary reversible Markov chain. The miss indicator is a function of state. All nonconstant transition eigenvalues must be in $[0,c]$, with a supplied $0<c<1$.

These are exact model statements. Agreement of empirical frequencies with some model does not establish that it is the data-generating model. Even for independent two-frame experiments, seeing each of MM, MH, HM, HH once gives frequencies $(1/2,1/4)$. These identify $s_{16}=2^{-16}$ **if exact**. A symmetric two-state chain with stay probability $3/4$ has positive probability of generating those four observations, yet $s_{16}=(1/2)(3/4)^{15}$. Its nonconstant eigenvalue is $1/2$. Neither overlapping window counts nor independent frequencies are exact inputs.

## Why the computation works

Write $J$ for stationary averaging, $P$ for transition and $D$ for multiplication by the miss indicator. Use the stationary inner product and set $B=J+(P-J)/c$. This is a positive semidefinite contraction fixing the constant vector. It need not be a transition matrix. The spectral law of $B^{1/2}DB^{1/2}$ at the unit constant vector is a probability on $[0,1]$, with raw moments $m_j$. Expanding each $P=cB+(1-c)J$ between indicators and stopping at the first $J$ gives

$$
w_j=c^{j-1}m_j,\qquad s_j=w_j+(1-c)\sum_{i=1}^{j-1}w_i s_{j-i}.
$$

This is triangular, so exact runs determine the corresponding prefix of moments. Conversely, for any finite atomic law on $[0,1]$, choose a label $x$ from that law. Keep the label with probability $c$ each step, otherwise redraw. At each observation sample a new miss bit with probability $x$. The pair of label and bit is the Markov state. On the positive stationary support the transition is $c$ times conditional averaging given the label plus $(1-c)J$. It satisfies the hypotheses and has precisely the displayed run recursion by cutting at the first redraw.

## Feasible endpoint computation

Use the symmetric lift $z=\exp(\pm i\arccos(2x-1))$, with equal signs. For real moments $a_i=E[z^i]$,

$$
4^j m_j={2j\choose j}+2\sum_{i=1}^j {2j\choose j-i}a_i.
$$

The Gram matrix of the powers through index $j$ has entries $a_{|u-v|}$. Positive semidefiniteness suffices. Realize the matrix by real vectors, extend the shift between the first and last $j$ vectors to an orthogonal map, and take its spectral measure at the initial vector. The shift is an isometry because the two Gram matrices coincide. Conjugate eigenvalues give a symmetric lift with finite support.

To add the next vector, predict it from the intervening vectors, and predict the initial vector in the opposite direction. Reflection symmetry gives equal squared residual norm $v$. The forward projection coefficients $b_i$ are indexed nearest first, starting at one. The unknown moment lies in the interval centered at $\sum_i b_i a_{j-i}$ with radius $v$. This follows from Cauchy–Schwarz on the two residuals, and any inner product in this interval is realizable by choosing their angle. If the normalized offset is $r$, add $r$ times the backward residual to the forward projection. The coefficients become the old coefficients minus $r$ times their reversal, followed by $r$. The residual variance becomes $v(1-r^2)$. Initially the projection is empty and $v=1$. At zero variance the existing exact predictor shifts to every later index, and any supplied inconsistency is rejected.

## Why the same two models work at every later horizon

If the prefix is already singular, continuation is unique. Otherwise, pushing the next moment to either endpoint first makes the Gram matrix singular at index $d=k+1$. Its rank is $d$. The null polynomial has degree $d$ and must vanish on the support of the circle measure. The rank forces at least $d$ atoms, hence exactly $d$. Map each conjugate pair to a double root in $(0,1)$ and each real atom to a simple endpoint root. The resulting monic polynomial $G$ of degree $d$ has constant sign on $[0,1]$.

Divide $x^j$ by $G$ for any $j\ge d$. The quotient has nonnegative coefficients, from expansion of the product of $(1-\alpha t)^{-1}$ over the roots $\alpha$ counted with multiplicities. The remainder has degree at most $k$, so its expectation is fixed by the prefix. The endpoint law annihilates $G$, and the product of $G$ and the quotient keeps the same sign as at degree $d$. Thus both extremizers work simultaneously for every higher raw moment. The run recursion preserves coordinatewise inequalities. Calling the routine with a larger horizon requires no new assumptions.

This calculation uses classical [principal representations of moment spaces](https://arxiv.org/abs/1306.4872) and [Toeplitz moment methods](https://arxiv.org/abs/1605.02431). It does not estimate a spectral cap, infer stationarity, or provide a confidence interval. An observed lag-one correlation can be much smaller than the largest nonconstant eigenvalue.
