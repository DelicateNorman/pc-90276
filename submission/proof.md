# Square fields and the cost of a small planar Dirac gap

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90276 / Partial result / 18 December 2026

## 1. An unrestricted lower bound

Use the Pauli matrices and the normalization of [1, 2]. For
$2<p<\infty$ and $0<\lambda<1$ let $A_p(\lambda)$ be the infimum of
$\int_{\mathbb R^2}|V|^p$ over all real $V\in L^p(\mathbb R^2)$ for which
$$
 H_V=-i\sigma_1\partial_x-i\sigma_2\partial_y+(1-V)\sigma_3
 \quad\text{on }H^1(\mathbb R^2;\mathbb C^2)
$$
has a spectral point in $[-\lambda,\lambda]$.
For $q>1$ set $C_q=q^q/(q-1)^{q-1}$.

**Theorem.** For every fixed $p$ as above, writing $q=p/2$,
$$
 \liminf_{\lambda\downarrow0}\lambda A_p(\lambda)
 \ \ge\ K_p\ >\ \frac{\pi}{4}C_q.                        \tag{1}
$$
The explicit constant $K_p$ is given below. In particular
$$
 3.01188509<K_3<3.01188510,\qquad K_4=\frac{8\pi}{3\sqrt3}.
$$
No symmetry, sign, regularity beyond $L^p$, or support condition
is imposed on $V$. The upper bound in [1] is of order
$\log(1/\lambda)/\lambda$; (1) leaves a logarithmic factor open.
It does not identify the conjectured sharp equivalent.

Define $g(s)=|s|^q$ and $f(s)=g(s)+(1-s)g'(s)$, the value
at 1 of the tangent to $g$ based at $s$. For $0<a<1$ let
$x<1<y$ be the two positive solutions of
$$
 f(x)=f(y)=a,\qquad b=g'(y)-g'(x),\qquad
 K_p=\pi\max_{0<a<1}a b.                                  \tag{2}
$$
Indeed $f$ increases from 0 to 1 on $[0,1]$ and decreases to
zero at $q/(q-1)$ on the upper branch. The product extends by
zero to both endpoints, so its positive maximum is attained.
We will prove the finite bound, for every such choice,
$$
 \lambda A_p(\lambda)\ge\pi b\,(a-\lambda g'(y)).           \tag{3}
$$

The main step is a planar inequality for fields that are complex
squares. The zero-energy argument in [2, Section 5.2] squares
a spinor combination to obtain a gradient. At nonzero energy
this square has small curl. Instead of extracting a gradient
and estimating the error in a maximum principle, we bound
its energy by the product of its total absolute curl and
divergence. This also yields a different proof of the exclusion
of zero modes in this setting.

## 2. A sharp planar inequality

Identify $F=F_1+iF_2$ with the real planar vector $(F_1,F_2)$.
Write $JF=iF$, $\operatorname{curl} F=\partial_x F_2-\partial_y F_1$.
For every complex $u\in H^1(\mathbb R^2)$ and $F=u^2$,
$$
 \boxed{\displaystyle
 \int_{\mathbb R^2}|F|^2
 \ \le\ \tfrac14\|\operatorname{div}F\|_1
                   \|\operatorname{curl}F\|_1 .}             \tag{4}
$$

**Step 1: no repeated intersections.** Start with smooth compactly
supported $u$. Let $X=JF$. Both real vector fields are complete.
Nonstationary trajectories never hit a zero in finite time by
uniqueness. On any loop avoiding the zero set the winding of
$F$ around zero is even, since $F=u^2$.

Here is the specific obstruction this implies. There is no
simple closed curve, traversed with piecewise smooth unit speed,
whose directed tangents at smooth points are positive multiples
of either $F$ or $X$, and on which $F$ is nonvanishing. The
same holds with either of the two directions reversed throughout,
including a curve using just one direction. Indeed, parameterize
the curve $\gamma$ with period one and constant speed. The maps
$$
 s\longmapsto\gamma(s+h)-\gamma(s),\qquad 0<h\le1/2 ,
$$
avoid zero by simplicity, so their winding is independent of $h$.
At $h=1/2$ the map changes sign under $s\mapsto s+1/2$, hence
has odd winding: a lifted angle changes by a constant odd multiple
of $\pi$ in each half-turn. For small $h$, however, the chord
has positive dot product with $F(\gamma(s))$ rotated by a
**fixed** angle. Choose the bisector of the two allowed directions
relative to $F$ (just that direction in the single-direction
case). The two directions make an angle of $\pi/2$, and the
direction of $F$ varies uniformly little over the short arc,
so this follows by integrating its directed tangents, also
across a corner. Thus the chord has the same winding as the
rotated field, which is even. This is a contradiction.

Each nonstationary trajectory is therefore injective: any
repetition would yield a simple periodic orbit by taking the
least positive period, which exists by local injectivity and
closedness of the period group. Moreover any nonstationary
$X$ trajectory meets a compact $F$ trajectory arc at most
once. Otherwise restrict the $X$ trajectory to a finite segment
containing two hits. All hits on the compact arc are transverse,
hence isolated and finite by compactness (extend either arc
slightly at endpoints). Take consecutive hits on that segment.
The intervening $X$ arc together with the $F$ subarc joining
the hits is a simple closed curve of the excluded kind. There
is no assumption that either flow has globally defined transverse
coordinates.

**Step 2: flux through one arc.** Let $\Phi_t,\Psi_s$ denote the
flows of $F,X$, respectively. Take $z$ with $F(z)\ne0$ and $T>0$.
The map
$$
 (t,s)\longmapsto Y(t,s)=\Psi_s(\Phi_t z),\qquad
 0<t<T,\quad -\infty<s<\infty
$$
is injective by Step 1: its points lie on distinct $X$ trajectories
for distinct $t$, and on each trajectory the time is unique.
Its positive Jacobian is
$$
 L(t,s)=|F(\Phi_t z)|^2
          \exp\left(\int_0^s\operatorname{div}X(Y(t,r))\,dr\right).
$$
Indeed at $s=0$ the columns are $F,X$, and both are carried by the
derivative of the $X$ flow. The determinant obeys the divergence
equation. The image lies in the support of $F$, of finite area.
By change of variables,
$$
 \iint L<\infty,\qquad
 \iint|\partial_s L|=\iint|\operatorname{div} X(Y)|L
                       \le\|\operatorname{div}X\|_1 .
$$
For almost every $t$ the positive function $L(t,\cdot)$ is
integrable with integrable derivative and hence has zero limits
at both infinities. Its variation is at least $2L(t,0)$. Thus
for all $z$ (including stationary points),
$$
 0\le B_T(z):=\int_0^T|F(\Phi_t z)|^2\,dt
 \le\tfrac12\|\operatorname{curl} F\|_1,                    \tag{5}
$$
since $\operatorname{div}X=-\operatorname{curl} F$.

**Step 3: integrate the transport identity.** For each finite $T$,
$B_T$ is smooth and compactly supported, and
$$
 F\cdot\nabla B_T=|F\circ\Phi_T|^2-|F|^2 .
$$
After integration by parts,
$$
 \int|F|^2=\int|F\circ\Phi_T|^2+\int B_T\operatorname{div}F.
$$
The last term is at most the right side of (4) by (5) and
$\int(\operatorname{div}F)_+=\|\operatorname{div}F\|_1/2$.
The first term need not be discarded pointwise: average in $T$
from zero to $R$. Its average is $\int B_R/R$, tending to zero
by (5) and finite support area. This proves (4) in the smooth
compact case.

**Step 4: density and sharpness.** Approximate $u$ strongly in
$H^1$ by smooth compactly supported complex functions. Their
squares converge to $F$ in $L^2$ by the planar $L^4$ embedding
and in $W^{1,1}$ by the product rule and Cauchy–Schwarz.
This proves (4) as claimed. For sharpness let $h$ equal one on
$[0,1]$ and decrease linearly to zero on the two adjacent
intervals of width $r$, vanishing beyond. Use $u(x,y)=h(x)h(y)$.
The ratio of the left side to the product of the two norms
is $(1+2r/5)^2/[4(1+2r/3)^2]$, tending to $1/4$.
The square hypothesis matters: the nonzero radial vector
$(x,y)(1-x^2-y^2)_+$ has zero curl and winding one on each
concentric circle of radius strictly between zero and one.

## 3. Spinor squares at nonzero energy

For any admissible $V$, Proposition 2.1 of [2] gives domain
$H^1$ and essential spectrum $(-\infty,-1]\cup[1,\infty)$,
so there is a normalized eigenspinor $(r,s)^t$ with real
eigenvalue $E$, $|E|\le\lambda$. Here $r,s$ are complex functions.
Write $M=1-V$, $\rho=|r|^2+|s|^2$, $\eta=|s|^2-|r|^2$.
The component equations are
$$
 2\partial_z s=i(E-M)r,\qquad
 2\partial_{\bar z}r=i(E+M)s,\qquad
 2\partial_z=\partial_x-i\partial_y ,
$$
using the usual Cartesian coordinates in this section. All
identities below hold weakly; products of two spinor components
belong to $W^{1,1}\cap L^2$, and $V\rho$ is integrable by Hölder
and planar Sobolev embedding.

For any real constant angle $\alpha$ set
$$
 u=e^{i\alpha}s+i e^{-i\alpha}\bar r,\qquad
 v=e^{i\alpha}s-i e^{-i\alpha}\bar r,\qquad F=u^2 .
$$
Then $2\partial_z u=M\bar u+E\bar v$,
$u\bar v=\eta+2i\operatorname{Re}(e^{2i\alpha}rs)$, and
$|u|^2=\rho+2\operatorname{Im}(e^{2i\alpha}rs)$. Consequently
$$
 \begin{aligned}
 \operatorname{div}F&=2M |u|^2+2E\eta,\\
 \operatorname{curl}F&=4E\operatorname{Re}(e^{2i\alpha}rs).
 \end{aligned}                                             \tag{6}
$$
Indeed the two are the real and imaginary parts of
$2\partial_z F=2u(M\bar u+E\bar v)$. The divergence integrates
to zero by $W^{1,1}$ approximation. Averaging over $\alpha$
gives the useful mean identity
$$
 m_V:=\int V\rho=1+E\int\eta\ \ge\ 1-\lambda .              \tag{7}
$$

Write $d=\int (V-1)_+\rho$ and
$L_\alpha=\int|\operatorname{Re}(e^{2i\alpha}rs)|$.
The absolute divergence integral is twice the integral of its
negative part. By (6) and $\int|\eta|\le1$, (4) implies
$$
 \int |u|^4 \le
 4|E| L_\alpha\left(\int (V-1)_+|u|^2+|E|\right).
$$
Average this inequality first over $\alpha,\alpha+\pi/2$:
$L_\alpha$ is unchanged, while the two values of $|u|^2$
average to $\rho$. Then average uniformly over all angles.
Since mean absolute cosine is $2/\pi$ we obtain
$$
 \int(\rho^2+2|rs|^2)
 \le \frac{8|E|}{\pi}(d+|E|)\int|rs|
 \le \frac{4\lambda}{\pi}(d+\lambda).                       \tag{8}
$$
The last step uses $2|rs|\le\rho$ and normalization. In particular
the bound with $|E|$ itself on the right rules out a zero
eigenvalue. The phase pairing before the full average is essential
to the displayed estimate; independence of the two angle-dependent
quantities is not assumed.

## 4. From density to cost

Use now $x,y,a,b$ from (2). With $A=\int|V|^p$ and
$T=\int |V|^q\rho$, Cauchy–Schwarz and (8) give
$$
 T^2\le A\int\rho^2\le \frac{4\lambda A}{\pi}(d+\lambda).
                                                               \tag{9}
$$
The tangents at $x$ and $y$ to $g$ meet at $(1,a)$. Their
maximum is a global lower bound:
$$
 |w|^q\ \ge\ a+g'(x)(w-1)+b(w-1)_+\qquad(w\in\mathbb R).
$$
In particular this includes negative potentials. Integrating
against $\rho$ at $w=V$ and using (7) gives
$$
 T\ge a-\lambda g'(x)+b d
    =a-\lambda g'(y)+b(d+\lambda).
$$
If $a-\lambda g'(y)>0$, square the last estimate and bound
the square of the sum below by four times the product. Substituting
in (9) proves (3); otherwise (3) is trivial. Now take the maximizing
pair in (2), fixed independently of $\lambda$, and let
$\lambda\downarrow0$. No attainment of the potential infimum
is needed.

**Two-point check on the constant.** The tangent optimization has
an equivalent expression:
$$
 \frac{4 K_p}{\pi}
 =\inf \frac{(\mathbb E |Z|^q)^2}{\mathbb E(Z-1)_+},         \tag{10}
$$
where $Z$ is any real random variable with mean one, finite
$q$-moment and positive denominator. Indeed if
$D=\mathbb E(Z-1)_+$ then $\mathbb E |Z|^q\ge a+bD$ for each
matched pair, giving the lower bound. Conversely use the maximizing
pair in (2). On the open branches
$f'(w)=(1-w)g''(w)$, so
$$
 \frac{db}{da}=\frac1{1-y}-\frac1{1-x}
             =-\frac{y-x}{(y-1)(1-x)}.
$$
At the interior maximum, $b+a\,db/da=0$. Give $Z$ values $x,y$
with probabilities $(y-1)/(y-x),(1-x)/(y-x)$, respectively.
It has mean one and $D=(1-x)(y-1)/(y-x)=a/b$. The tangent
estimate is exact on both atoms, so equality is attained in
(10). This is an optimization of the scalar moment step only,
not over eigenspinors.

For this nonconstant law, strict convexity gives
$\mathbb E |Z|^q>1$. Also $|w|^q\ge C_q(w-1)_+$ by minimizing
the ratio on $w>1$. Hence $(\mathbb E |Z|^q)^2/D>C_q$, proving
the strict comparison in (1).

## 5. Examples and independent checks

At $p=4$, (10) and $\mathbb E|Z-1|=2D$ imply
$\mathbb E Z^2\ge1+4D^2$. Equality holds for the equal mixture
of $1\pm2D$. Minimizing $(1+4D^2)^2/D$ gives $D=1/\sqrt{12}$
and $4K_4/\pi=32\sqrt3/9$. This agrees with (2) at the
matched points $1\pm1/\sqrt3$.

At $p=3$ put $t=\sqrt{x/y}\in(0,1)$. Since
$f(w)=\sqrt w(3-w)/2$ on the positive axis, matching gives
$$
 y=\frac{3}{1+t+t^2},\qquad x=t^2 y,\qquad
 4ab=\frac{27t(1-t^2)}{(1+t+t^2)^2}.
$$
These pairs describe the two branches as $0<t<1$. The
derivative of the last expression has the sign of
$t^4-t^3-6t^2-t+1$. Dividing by $t^2$ shows the unique
maximum occurs at
$$
 t=\frac{2}{v+\sqrt{v^2-4}},\qquad v=\frac{1+\sqrt{33}}{2}.
$$
This yields the $K_3$ enclosure above. Even $t=1/3$ gives
$4ab=648/169$.

The accompanying check.py independently substitutes Cartesian
derivatives into the two spinor equations, checks the fourth
power by an angular Laurent coefficient, tests the rectangle
and radial examples, verifies the two-point algebra at $p=3$
and the separate variance argument at $p=4$, and evaluates the
two constants with ball arithmetic. These checks are auxiliary;
(4) and the unrestricted estimates are analytic.

## Sources

1. X. Zhang and Z. Cui, [Physics Commons PC-90276, proposal #2687](https://github.com/OpenRSI-Foundation/physics-commons/issues/2687), [fixed earlier materials](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/f713df07831af86134eb675735f89abd5e70b2f5/massbelt), especially radial.md, edge.md, geometry.md and matching.md.
2. D. Gontier and H. Van Den Bosch, [The Keller problem for the lowest positive eigenvalue of Dirac operators with Lorentz scalar potentials](https://arxiv.org/pdf/2610.36240v1), Theorems 1.1–1.2, Proposition 2.1 and Section 5.2.
