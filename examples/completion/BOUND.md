# An eight-query ceiling for a variance certificate

Write $C$ for subtraction of the coordinate mean and $V(x)=\|Cx\|^2$.
Fix any $g\in\mathbb R^{32}$, available for free. The input
$y\in[0,1]^{32}$ is accessible through individual exact coordinate queries.
Let $F(y)=V(y-g)-V(y)/3$. Equality passes. Suppose a randomized adaptive
procedure queries at most eight distinct coordinates on every run and
accepts with probability at most $1/20$ on **each** input with $F>0$.
Then its acceptance probability on **every** input, including each input
with $F\le0$, is at most

$$
\frac1{20}\frac{92}{41}\frac{\binom{32}{6}}{\binom{24}{6}}
=\frac{32364}{42845}=0.75537\ldots <0.80.
$$

The argument uses indistinguishability on sensitive subsets, as in
randomized certificate complexity (see [Aaronson, definition 3 and
lemma 5](https://arxiv.org/abs/quant-ph/0210020v1)). No computational assumption, prior
on inputs, or priority claim is needed. The numerical constant is an
upper bound and need not be optimal.

## From local changes to transcripts

We will choose one replacement endpoint per coordinate, depending only
on the fixed pair $(y,g)$. Let $y^T$ apply those replacements on $T$.
The key property is that for **each** set $S$ of 24 coordinates, at least
$41/92$ of its six-subsets $T$ have $F(y^T)>0$.

Choose a uniform six-subset of all 32 independently of the algorithm.
Fix a random tape accepting $y$. Take any 24 coordinates unqueried on
that tape as $S$. If $T\subset S$, induction on the observations gives
the identical accepting transcript on $y^T$, even under adaptive queries.
Thus the joint probability of accepting $y^T$ and $F(y^T)>0$ is at least
the acceptance probability on $y$ times
$(41/92)\binom{24}{6}/\binom{32}{6}$. Conditioning instead on $T$ gives
an upper bound of $1/20$ by soundness. In particular the distribution
of the changed input does not depend on the random tape.

## A coordinate inequality

Set $z=y-1/2$, $m=\operatorname{mean}(z)$, $e=C(y-g)+m/3$ (scalar
shifts act on all coordinates), $D_i=z_i^2/3-e_i^2$. Direct expansion
gives $F(y)=-\sum_iD_i+32(2m^2/9)$ and the linear coefficient for
a change at $i$ is $2(e_i-z_i/3)$. For any change $d$ on at most six
indices, $(2/3)V(d)\ge a\sum d_i^2$ by Cauchy–Schwarz, with $a=13/24$.
Choose for each index the change $d_i=-z_i\pm1/2$ maximizing

$$
w_i=a d_i^2+2(e_i-z_i/3)d_i.
$$

Break ties deterministically. A zero change is allowed.
Write $A=a/4=13/96$. For $c=4/3$ and $c=7$ we have $w_i\ge A+cD_i$.
To see this, suppress the index and use reflection to take $0\le z\le1/2$.
The endpoints tie at $e_0=(a+1/3)z=7z/8$ and
$w(e_0)=a(1/4-z^2)\ge0$ is the minimum of $w$. At this tie,

$$
w-A-cD=\left[c((7/8)^2-1/3)-a\right]z^2\ge0.
$$

For $e\ge e_0$ this difference is nondecreasing. For $e\le e_0$ the
maximizing change is $-1/2-z$, so the unconstrained minimizer in $e$
is $(1/2+z)/c$. It lies above $e_0$ throughout for $c=4/3$.
For $c=7$ it is feasible on a terminal subinterval of $[0,1/2]$.
There the minimized difference is

$$
(a-1/7)(1/2+z)^2+(2/3)z(1/2+z)-A-7z^2/3.
$$

It is concave, nonnegative at the left endpoint by the tie calculation
and positive at $1/2$ since $a-1/7+1/3-A-7/12>0$.

Define $p_i=\max(0,D_i)\le1/12$ and
$n_i=\min(\max(0,-D_i),13/128)$. The preceding bounds and $w_i\ge0$
give $w_i\ge A+X_i$ with $X_i=7p_i-(4/3)n_i$. Also $D_i\le p_i-n_i$.
For any fixed $S$ of size 24 write $P=\sum_S p_i$, $N=\sum_S n_i$.
The eight indices outside $S$ cost at most $8/12$ in total. Consequently
for a uniform six-subset $T$ of $S$,

$$
 F(y^T)\ge L:=b-P+N+\sum_T X_i,\qquad b=6A-8/12=7/48.
$$

## A finite-population tail bound

The mean of $L$ is $h=b+3P/4+2N/3>0$. Sampling without replacement
gives

$$
\operatorname{Var}(L)=\frac9{46}
\left(\sum_S X_i^2-\frac{(7P-4N/3)^2}{24}\right),
\qquad
\sum_S X_i^2\le49\sum_S p_i^2+13N/72 .
$$

Whenever the variance is at most $51h^2/41$, Cantelli's inequality gives
$\Pr(L\le0)\le51/92$, including ties in the undesired event. Here are all
cases. The companion script checks the elementary quadratic bounds with
exact rational arithmetic.

1. If $N\ge1/12$, use $\sum p_i^2\le P/12$. The gap
   $51h^2/41-(9/46)(49P/12+13N/72-(7P-4N/3)^2/24)$
   increases in $N$ and at $N=1/12$
   is a positive quadratic in $P$ with negative discriminant.
2. If $P\ge1/2$, the same gap increases in $N$ on the nonnegative
   quadrant. At $N=0$ it is positive and increasing for $P\ge1/2$.
3. Otherwise $N<1/12$, $P<1/2$. For every $T$,
   $L\ge b-P-N/3+7\sum_T p_i>r-P+7\sum_T p_i$, where $r=17/144$.
   For $P\le r$ this is positive. For $P>r$ put $t=(P-r)/7$.
   If at least two $p_i$ are at least $t$, hitting either suffices,
   with probability at least $1-18\cdot17/(24\cdot23)=41/92$.
   Otherwise $t<1/12$ and
   $\sum p_i^2\le 1/144+(P-1/12)t$, since only one index can contribute
   positively to $\sum p_i(p_i-t)$, by at most $(1/12)(1/12-t)$.
   Replace $P/12$ in the gap by this improved bound. The resulting
   gap increases in $N$, and at $N=0$ is concave in $P$ and positive
   at both $r$ and $1/2$.

This proves the required property for every $S$ and hence the ceiling.
The proof does not cover a sixteen-query budget, expected query caps,
restricted sets of admissible completions, side information dependent
on the unseen entries beyond the fixed $g$, or average soundness.
