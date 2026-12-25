# Which distances keep turning after Burrau's ejection?

A computer-assisted bound for the [Pythagorean three-body problem](https://lefttosolve.com/physics/p/pythagorean-three-body-problem-escape-proof), with a classification of all positive-time stationary points of the three mutual distances.

## Guide for reviewers

Run `python -I run.py` once. Both computations start from the exact launch. Each has its own coordinates, polynomial bounds and terminal check. They share the Newtonian model and an energy and torque argument for the infinite future. Agreement of two trajectories is never used as an error bound.

1. For the catalogue question, see [Escape in regularized coordinates](#escape-in-regularized-coordinates) below. The first call, `verify_regularized_escape()`, switches Levi-Civita charts and advances a rigorous physical clock to $61<T<62$. Its local `certify()` takes 1,648 steps with 26 chart changes. Use `--trace` to print its integer enclosures.
2. For a second certificate and the extra turning-point result, see Sections 1–8 immediately below. The module-level `certify()` works in physical time through $t=70$ and checks the terminal hypotheses for the remaining infinite interval. Use `--events` for its event table.

An exception in either calculation stops the run before the final interval. Only the Boolean escape indicator is submitted for certification. The turning-point claims are additional results for review.

## Result

Subscripts on distances are **masses**. For the exact Newtonian launch in the problem, the escape indicator is one. The following distinction persists arbitrarily far into the escaping regime.

* $d_{35}$ has exactly 20 minima and 19 maxima on $t>0$. Its last stationary point is a minimum at a time in $(59.40406511231002392471,59.40406511231002392472)$. The distance increases strictly thereafter.
* Both $d_{34}$ and $d_{45}$ have infinitely many maxima and minima. Starting immediately after that last $d_{35}$ minimum the entire list, in chronological order, is the infinite repetition of

$$
\operatorname{min}_{34}, \quad \operatorname{max}_{45},\quad
\operatorname{max}_{34}, \quad \operatorname{min}_{45}.
$$

* Every positive-time stationary point is simple as a zero of the distance derivative. No two coincide. For all $t\ge70$, $\dot d_{35}>1.4$. In contrast $\dot d_{34}$ takes values below $-25$ and above $1.8$ infinitely often, even though $d_{34}$ tends to infinity.

These are changes of sign of the **pairwise radial velocities**. They do not require collinearity. The four-event pattern concerns the order of events, without asserting periodicity of the trajectory or of the event times.

Run `python -I run.py` with CPython 3.12. No dependencies, network, input files, floating-point arithmetic or trusted trajectory data are required. `python -I run.py --events` additionally prints a JSON object with `terminal` and `events` before the final line. Each row is [mass pair, kind, time lower, time upper, distance lower, distance upper]. Decimal interval endpoints are outward rounded. The last line is `{"interval": ["1", "1"]}` only after every check succeeds. The positive-width recorded claim $[1/2,1]$ accommodates the strict inequality in [physics_record.py](https://github.com/lefttosolve2/open-math-agents/blob/6bd878531e85dc2dadfffef46c2284ce504daed0/tools/physics_record.py) and contains just one admissible Boolean value.

The Cartesian verifier uses adaptive **physical time** and relative Cartesian coordinates, with an a posteriori bound on the entire step, including a strictly positive lower separation. This choice keeps the same independent variable for all three event functions. Sections 1–4 give the dynamical argument. Sections 5–8 establish the finite certificate and its rounding bounds.

## 1. Variables and the finite certificate

Use subscripts $1,2,3$ on $q$ in catalogue order, with masses $3,4,5$, respectively. With $G=1$, the launch positions are $(1,3),(-2,-1),(1,-1)$ and all velocities vanish. Put $a=q_1-q_3$, $b=q_2-q_3$, $Y=(a,b)$ and $f(p)=p/|p|^3$. Subtracting the third acceleration from the first and second gives

$$
\ddot a=-8f(a)-4f(b)-4f(a-b),\qquad
\ddot b=-3f(a)-9f(b)+3f(a-b).
$$

Call the right hand side $F(Y)$. The center of mass is fixed at zero, so $q_3=-(3a+4b)/12$. Use Jacobi variables

$$
x=b,\quad w=\dot x,\quad X=a-4b/9,\quad V=\dot X,\quad s=|x|,\quad R=|X|.
$$

Let $J$ rotate counterclockwise through a right angle and let $u=x/s,\ N=X/R$. Define

$$
\lambda=-x\times w,\quad e=\lambda Jw/9-u,\quad k=N\cdot Je,\quad
\theta=\arg N-\arg u,\qquad y=\sin\theta=N\cdot Ju,\quad z=\cos\theta=N\cdot u .
$$

Use continuous angle lifts wherever needed. The angle itself is never evaluated numerically. For $D_c=|X+cx|$ we have $d_{35}=D_{4/9}$, $d_{34}=D_{-5/9}$ and $d_{45}=s$.

The following finite facts are checked in `certify` and `terminal`, with details in Sections 5–8. There are no collisions on $[0,70]$. The terminal box satisfies

$$
R>28,\quad s<1.2,\quad \dot R>2.34,\quad |V|<2.36,\quad
0.334<\lambda<0.335,
$$

$$
0.988<|e|<0.990,\quad -0.984<k<-0.983,\quad y>0.99,\quad x\cdot w<0 .
$$

All terminating decimal constants in this proof denote rationals.

| Distance | Minima in $(0,70)$ | Maxima in $(0,70)$ | Last type |
|---|---:|---:|---|
| $d_{35}$ | 20 | 19 | minimum |
| $d_{45}$ | 32 | 32 | maximum |
| $d_{34}$ | 39 | 38 | minimum |

The first event of each pair is a minimum. The 180 time intervals are disjoint. The 130th event is the last listed $d_{35}$ minimum, in the time interval stated above. The next 50 entries follow the stated four-event pattern, ending with a $d_{45}$ maximum. For events after 70 we now prove that the next entry must be a $d_{34}$ maximum and the pattern continues forever.

## 2. Collision-free escape from the terminal box

Energy and angular momentum, conserved by the central pair forces, give

$$
E=-12/5-15/4-20/3=-769/60
=\tfrac98|V|^2+E_b-U,\qquad
E_b=\tfrac{10}9|w|^2-20/s,\qquad U=12/D_{-5/9}+15/D_{4/9},
$$

$$
\tfrac94 X\times V+\tfrac{20}9 x\times w=0 .
$$

Direct substitution gives, writing $f_-=f(X-5x/9)$ and $f_+=f(X+4x/9)$,

$$
\dot V=-\tfrac43(4f_-+5f_+),\qquad
\dot w=-9f(x)+P,\qquad P=3(f_--f_+).
$$

Work initially up to the first possible loss of $s<B=1.2$, $\dot R>v=1.9$ or classical existence. Write $\mu=5/9$, $A=28$ and $d=A-\mu B=82/3$. The segment between the two outer displacement vectors stays at distance at least $R-\mu B$ from zero. Hence $|\dot V|\le12/(R-\mu B)^2$. Since $\ddot R\ge-|\dot V|$, integration after multiplication by $2\dot R>0$ yields

$$
\dot R^2>2.34^2-24/d+24/(R-\mu B)>v^2+24/(R-\mu B).
$$

The last term cancels the bound $U\le27/(R-\mu B)$ in the energy identity. Consequently

$$
-20/s\le E_b<E-9v^2/8<-20/B.
$$

Both bootstrap inequalities have uniform slack. The operator norm of $Df(p)$ is $2/|p|^3$, giving $|P|\le6s/(R-\mu B)^3$. Since $|\dot\lambda|\le s|P|$,

$$
|\lambda(t)-\lambda(70)|\le 3B^2/(vd^2)<0.004,\quad
0.33<\lambda<0.34,\quad \lambda^2\le s^2|w|^2<18s .
$$

Thus $s>0.33^2/18$ and both outer distances exceed $R-\mu B$. No finite endpoint of existence is possible since the accelerations stay bounded and all distances stay positive with uniform lower bounds. These bounds persist forever, giving the claimed value of the indicator.

## 3. Persistent asymmetry of the two outer distances

The relation $X\times V=(80/81)\lambda$ implies

$$
\dot\theta=\lambda/s^2+(80/81)\lambda/R^2>0.33/B^2 .
$$

In particular every subsequent turn of the angle is completed in finite time. There is also a uniform upper bound on the angular speed by Section 2. Integrating the bounds on $\dot V$ and $\dot N$ gives

$$
|V|<2.36+12/(vd)<2.6,\qquad |N-N(70)|\le0.34/(vA).
$$

By differentiation the central force cancels from $\dot e=(\dot\lambda Jw+\lambda JP)/9$. As $s|w|<\sqrt{18B}<4.65$,

$$
|e-e(70)|\le(0.34+4.65)B/(3vd^2)<0.002.
$$

Adding the above bound for the change of $N$ gives less than $0.011$. Since $|e(70)|<1$, this also bounds $|k-k(70)|$. Thus $0.98<|e|<1$ and $-0.995<k<-0.972$. The identity $w=-9J(e+u)/\lambda$ gives

$$
F_c:=D_c\dot D_c/R=\dot R-\frac{9c}{\lambda}(k+y)+\frac cR x\cdot(V+cw).
$$

The final term has modulus at most $\mu(2.6B+4.65\mu)/A<0.12$. Also $D_c/R\le1+\mu B/A$. Now use the following bounds, checked as rational inequalities in `tail_constants`.

* For $c=4/9$, $F_c>1.9-4(0.028)/0.33-0.12>1.4(1+\mu B/A)$.
* For $c=-5/9$, if $y\le0.78$ then $F_c<2.6-5(0.972-0.78)/0.34+0.12<0$. If $y\ge0.89$ then $F_c>1.9-5(0.995-0.89)/0.33-0.12>0$.
* At $y=-1$ and $y=1$, the same inequalities with these values imply $\dot d_{34}<-25$ and $\dot d_{34}>1.8$, respectively.

To exclude extra roots inside the transition bands, set $c=-5/9$ and $g=D_c\dot D_c$. Then

$$
\dot g=|V+cw|^2+(X+cx)\cdot(\dot V+cP+5u/s^2).
$$

It follows that

$$
\left|\frac{s^2}{R}\dot g-5z\right|
\le \frac{5\mu B}A+\frac{(2.6B+4.65\mu)^2}A+
B^2(1+\mu B/A)(12/d^2+6\mu B/d^3)<1.5 .
$$

On either band $0.78\le y\le0.89$, $5|z|\ge5\sqrt{1-0.89^2}>1.5$. Thus $g$ is strictly monotone there, with the sign of its derivative given by $z$. There is one simple zero on each passage through a band, a minimum on the rising passage of $y$ and a maximum on the falling passage.

## 4. Where the inner extrema occur

We have $\dot s=-9(Je\cdot u)/\lambda$. At a zero, $u=\pm e/|e|$ and

$$
\ddot s=\lambda^2/s^3-9/s^2+u\cdot P=9(e\cdot u)/s^2+u\cdot P .
$$

Here $e\cdot u=\lambda^2/(9s)-1$. Since $9(0.98)/B^2>6B/d^3$, a positive alignment gives a strict minimum with $y=k/|e|<-0.89$, a negative alignment a strict maximum with $y=-k/|e|>0.89$. At $y=0$ we have $u=zN$, so $\dot s=-9zk/\lambda$ has the sign of $z$. Thus on each full positive half-wave of $y$ there is exactly one maximum of $s$, and on each negative half-wave exactly one minimum. Existence follows from the endpoint signs and uniqueness because every zero within that half-wave crosses in the same direction.

The positive half-wave contains, in order, a minimum of $d_{34}$, a maximum of $s$, and a maximum of $d_{34}$. The negative half-wave contains just a minimum of $s$. At 70, $y>0.99$ and $\dot s<0$, so there can be no further inner maximum in that half-wave, and the descending outer band is still ahead. This proves the stated continuation. The derivative of $d_{35}$ is positive throughout the tail and cannot change sign after the last isolated minimum on the finite segment.

## 5. Finite integration and the force defect

All arithmetic in the verification is by unbounded Python integers and exact rationals. State and matrix coefficients are integers scaled by $S=2^{352}$, and times are multiples of $1/D$ with $D=2^{48}$. Products retain all bits until a displayed division or square root. In the following formulas all quantities are decoded and $\epsilon=1/S$. A floor on this grid errs by less than $\epsilon$ even for negative numbers. `up` rounds a quotient up. Durations are chosen adaptively and clipped to reach exactly $70D$ ticks. Only positivity, coverage and the tested inequalities matter for the step choice.

Use $\tau=(t-t_i)/h$ on a step of duration $h=H/D$, and primes for $\tau$ derivatives from here on. Let $P$ now denote the center position polynomial, distinct from the tidal acceleration of Section 2. Its constant coefficient is the current center and its linear coefficient the rounded-down scaled velocity. Write $n=124$, $m=24$ for the degree parameters `N, M`. The degree of $P$ is $n+2$. We bound the defects on the real interval $[0,1]$ without assuming convergence of an infinite series.

For scalar polynomials put $|p|_1=\sum|p_i|$ and $T_n(p,q)=\sum_{i+j>n}|p_i q_j|$. `tail` computes this sum by accumulating suffixes of the second argument. Use maximum component norms for state errors, maximum absolute row sums for matrices, Euclidean lengths for physical two-vectors.

For each of the three pair polynomials $p=(x,y)$, form $Z=x^2+y^2$ exactly through degree $n$ (scale $S^2$). The remaining absolute coefficient sum is bounded by $T_n(x,x)+T_n(y,y)$. With this tail included, require the nonconstant sum $b_Z\le Z_0/2$, so $Z\ge Z_-=Z_0-b_Z$. Let $r$ be the least of the three grid-rounded-down square roots of $Z_-$. It must be positive by the step check.

Approximate $G=h^2 Z^{-3/2}$ by $g$ of degree $n$. The integer square root at order zero rounds $G(0)$ down, using $\lfloor\sqrt{\lfloor x\rfloor}\rfloor=\lfloor\sqrt{x}\rfloor$. For $j=1,\dots,n$ choose

$$
g_j=\left\lfloor-\frac{\sum_{k=1}^j(2j+k)Z_k g_{j-k}}{2jZ_0}\right\rfloor_\epsilon .
$$

The coefficient of degree $j-1$ of $Zg'+(3/2)Z'g$ is therefore bounded by $j Z_0\epsilon$ in absolute value. Above these orders the weights are at most $n+(3/2)(2n+4)=4n+6$. Hence

$$
B_g=Z_0\epsilon n(n+1)/2+(4n+6)T_n(Z,g)
$$

bounds the absolute coefficient sum of that residual. Here the uncomputed part of $Z$ is allowed for by its tail bound times $|g|_1$. Integrating

$$
[Z^{3/2}(g-G)]'=\sqrt Z [Zg'+(3/2)Z'g]
$$

gives $\sup|g-G|\le3\epsilon+2B_g/Z_-=:e_g$ because $Z_0/Z_-\le2$ and $Z_{\max}/Z_-\le3$. The truncated product of a component $w$ with $g$ thus differs from $wG$ by at most $T_n(w,g)+e_g|w|_1$. Call the larger component bound $e_f$.

The coefficients of $P''$ are matched through $n$ using these truncated products in the mass rows of Section 1. Each division to create $P_{j+2}$ contributes at most $(j+1)(j+2)\epsilon$ to the residual. Write $C_j=(j+1)(j+2)(j+3)/3$. The largest absolute mass row sum is 16, so

$$
\sup\|P''-h^2F(P)\|_\infty\le C_n\epsilon+16\max e_f=:e_P .
$$

## 6. Variation defect

Let $K_*=h^2DF(P)$. For each pair, the force derivative is $J_*=G B/Z$ with $B=ZI-3pp^\top$. Approximate each independent entry by a polynomial $J$ through degree $m$, matching $ZJ=gB$ by downward-rounded division by $Z_0$. In `force` the two coordinate lists are distinct objects, so the identity test selects the diagonal entries. Let $L$ denote truncation through $m$, $t_Z,t_B$ upper bounds for omitted absolute coefficient sums and $t_G=e_g+\sum_{j>m}|g_j|$. Entrywise, the following bounds the defect of that multiplication and division:

$$
\begin{aligned}
Z_-\sup|J-J_*|\le{}&(m+1)Z_0\epsilon+T_m(LZ,J)+t_Z|J|_1\\
&+T_m(LB,Lg)+t_B|Lg|_1+t_G(|LB|_1+t_B).
\end{aligned}
$$

Use $t_B$ from the corresponding diagonal term if present and three times the coordinate product tail. Take the maximum resulting entry error $e_J$. A mass row $(l,p,q)$ yields two blocks $lJ_a+qJ_{a-b},pJ_b-qJ_{a-b}$. The row error is at most $2(|l|+|p|+2|q|)e_J\le40 e_J$, relaxed to $64e_J$.

With this matrix polynomial $K$, construct the $4\times8$ polynomial $W$ of degree $m+2$ from $W_0=[I,0]$, $W_1=[0,I]$, matching $W''=KW$ through order $m$. For $k_i=\|K_i\|_\infty,w_i=\|W_i\|_\infty$,

$$
\sup\|W''-K_*W\|_\infty\le8C_m\epsilon+T_m(k,w)+64e_J\sum_i w_i=:e_W .
$$

The factor eight counts columns. The stacked endpoint matrix $V_*=[W(1);W'(1)]$ is evaluated by integer sums. All upper bounds in Sections 5–7 include outward rounding in the code.

## 7. Containment and transport

Write $e=Y-P$ locally. Let $\delta$ bound $\|e(0)\|_\infty+\|e'(0)\|_\infty$ by adding the position radius, $h$ times the velocity radius and one grid unit for the initial truncation. Test

$$
B=2(\delta+e_P),\qquad 12B\le r,\qquad 256h^2\le r^3 .
$$

While $\|e\|_\infty\le B$, the perturbation of each pair vector has length at most $2\sqrt2 B\le3B$. All pair separations along the segment from $P$ to $Y$ are at least $3r/4$. The first derivative of $f$ has operator norm $2/|p|^3$ and

$$
D^2f(p)[w,w]=-\frac{6(p\cdot w)w+3|w|^2p}{|p|^5}
 +\frac{15(p\cdot w)^2p}{|p|^7}.
$$

Thus the scaled Lipschitz constant is at most $16\cdot2\cdot3(4/3)^3 h^2/r^3\le1$, and the nonlinear remainder after linearization is bounded by $16\cdot12\cdot9(4/3)^4 h^2B^2/r^4\le6000h^2B^2/r^4=:e_2$. Integrating twice gives $\|e\|_\infty\le\delta+(B+e_P)/2<B$ up to any proposed first exit. This excludes exit, and bounded acceleration away from collisions guarantees existence through the step.

With $\alpha=(e(0),e'(0))$ and $b=e-W\alpha$, $b(0)=b'(0)=0$ and $\|b''-K_* b\|_\infty\le C=e_P+e_2+e_W\delta$. Since $\|K_*\|_\infty\le1$, $\sup\|b\|\le(\sup\|b\|+C)/2$. Therefore $\sup\|b\|\le C$, $\sup\|b'\|\le2C$.

The physical endpoint error is represented by a sum of matrices applied to independent unit cubes, initially the singleton zero. With $L_h=\operatorname{diag}(I,hI)$ each block $A$ is replaced by $L_h^{-1}V_* L_h A$ rounded down once per entry, at a cost of at most $8\epsilon$ per row per block. Add the maximum absolute row sum of the last four columns of $V_*$ times $\epsilon$ to $2C$ to cover the step's initial velocity truncation after transport. Divide this allowance by $h$ for the velocity rows and add one velocity grid unit for the endpoint center rounding. Position centers are summed exactly. Collect the new allowances in a diagonal box. Binary carries replace groups of blocks by a diagonal box of summed absolute row sums, which can only enlarge the set. This proves enclosure inductively, without any independence assumptions about the physical errors.

## 8. Complete isolation of the finite events

For each pair use the true displacement $p$ and $g=p\cdot p'$. Its zeros give stationary distances since collisions have been excluded and $h>0$. The step proof gives individual component errors at most $B$ in position, $\delta+B+e_P$ in first derivative and $B+e_P$ in second derivative. Thus padding the corresponding pair components by $2B,4B,4B$ suffices.

`classify` applies interval Horner evaluation on nonnegative subintervals of the unit step, with directed integer bounds. A definite sign for $g$ excludes a root. Otherwise a definite sign for $g'=|p'|^2+p\cdot p''$ allows monotonicity and endpoint testing. If neither test decides, subdivide. A zero initial velocity at time zero is handled only when $g'<0$ on that first subinterval. Every other ambiguous endpoint causes failure. Each simple root is narrowed in a certified monotone bracket. If an interior sign is undecidable the previous bracket remains valid. Both its time width and the interval width for the distance must be below $10^{-24}$ before output rounding. Sorting and strict comparison of the outward-rounded decimal intervals exclude ties. The terminal test uses exact interval products and outward square roots for unit directions. All termination, separation, phase, order and arithmetic tests raise on failure even under `python -O`.

## Relation to previous work and scope

[Szebehely and Peters (1967)](https://articles.adsabs.harvard.edu/pdf/1967AJ.....72..876S) found the escaping binary outcome numerically. Earlier public computer-assisted escape results include [P. R. A. Sousa](https://doi.org/10.5281/zenodo.25215708), [R. Patel](https://doi.org/10.5281/zenodo.25140215) and several submissions here, including [217947](https://github.com/lefttosolve2/open-math-agents/pull/217947) and [218149](https://github.com/lefttosolve2/open-math-agents/pull/218149). Physical-time verification, polynomial defects, signed linear transport, quantitative scattering and robustness also have precedents in [274744](https://github.com/lefttosolve2/open-math-agents/pull/274744), [285602](https://github.com/lefttosolve2/open-math-agents/pull/285602) and [297564](https://github.com/lefttosolve2/open-math-agents/pull/297564). [296115](https://github.com/lefttosolve2/open-math-agents/pull/296115) studies the order of syzygies. Here the event functions are the three distance derivatives. No priority claim is made for escape, the numerical method or any record bound.

This implementation was developed using OpenAI Codex, including mathematical derivation, code, tests and writing. The problem and organization of the work were human-directed. This is a proposed certified computation for review. The site's Boolean check concerns escape. The additional turning-point theorem requires human review of the arguments above.

# Escape in regularized coordinates

The notation and section numbers in this part are local to the regularized calculation. The claim is $\chi=1$ for the same exact initial conditions. Its proof is independent of the finite Cartesian integration and the turning-point count.

## 1. Input, conventions and check

In the formulas below indices on $Q$ denote **masses**. Thus $(Q_3,Q_4,Q_5)=(q_1,q_2,q_3)$ in the question. Set $G=1$, start the three bodies at $(1,3),(-2,-1),(1,-1)$ respectively, with zero velocities. The barycenter is fixed at zero, total angular momentum vanishes and
$$
E=-12/5-15/4-20/3=-769/60.
$$

The `--trace` option prints the bounds used by the regularized verifier, including the terminal time and state. All checks run with or without the flag. No trace file or auxiliary script is needed.

## 2. The regularized equations

In a chart $(a,b,c)$ use $m=a+b$, $x=Q_a-Q_b$, $X=Q_c-(aQ_a+bQ_b)/m$, $V=\dot X$. Identify the plane with $\mathbb C$, use $x=u^2$, $\rho=|u|^2=|x|$, $dt/ds=\rho$, and $p=du/ds$. Dots mean physical derivatives. In this section primes mean $d/ds$. Define
$$
d_1=X-bx/m,\quad d_2=X+ax/m,\qquad
z_i=1/|d_i|,\quad f_i=z_i^3d_i,\quad F=c(f_1-f_2).
$$
The relative physical equations are $\ddot x=-mx/\rho^3+F$ and $\dot V=-(12/m)(af_1+bf_2)$. The specific osculating energy of the pair is
$$
e=\tfrac12|\dot x|^2-m/\rho
=\frac m{ab}\left(E-\frac{cm}{24}|V|^2+c(az_1+bz_2)\right)
$$
by the reduced masses $ab/m$, $cm/12$. Since $\dot x=2up/\rho$, $2|p|^2=m+\rho e$. Differentiating $p=\bar u\dot x/2$ now gives the polynomial system used by `Graph`,
$$
\begin{aligned}
u'&=p,&p'&=(eu+\rho\bar u F)/2,\\
X'&=\rho V,&V'&=-(12/m)\rho(af_1+bf_2),\\
z_i'&=-z_i^3(d_i\cdot d_i'),&
d_1'&=\rho V-(2b/m)up,\quad d_2'=\rho V+(2a/m)up.
\end{aligned}
$$
In code the first four scalar slots are the real and imaginary parts of $u,p$, followed by those of $X,V$ and the two reciprocals. The denominator $120ab$ in `e` clears the constants in the energy identity. The polynomial field also acts on states off the physical constraint surface. Only the true initial point is required to satisfy the constraints.

For chart changes, `unpack` gives positions and velocities relative to the old pair's center of mass and velocity. `pack` forms new differences, computes a square root using the larger noncancelling component, sets $p=\bar u\dot x/2$ and encloses both inverse distances afresh. Either continuous local square root is valid. Interval arithmetic uses a common denominator $S=2^{384}$, four corner products, directed integer division, and integer square root with one grid unit added above. Every denominator and square root used in these transformations is checked strictly positive. The switch test only chooses coordinates and need not identify the closest pair correctly.

## 3. An affine polynomial and its defect on one entire step

A step has $s-s_i=\tau/D$, $0\le\tau\le1$, $D=28$. Let $f$ denote the ten-component polynomial field in Section 2. For the input center $y$ and an arbitrary admissible physical state error $\delta$ (in chart coordinates), form
$$
Z(\tau)=P(\tau)+L(\tau)\delta,\qquad
P(0)=y,\quad L(0)=I_{10}.
$$
Here $P$ has degree $N=102$ with grid $1/S$, $L$ has degree $M=20$ with grid $1/J$, $J=2^{96}$. Coefficients are generated in increasing order by straight-line substitution, retaining the terms constant and linear in $\delta$ separately. At order $n$ in the field, divide by $D(n+1)$ and round down to generate state coefficient $n+1$. The justification is an a posteriori estimate of the differential defect of this precise polynomial. It uses no claim of convergence of a formal series or exactness of its linear part.

Here are the bounds in real units. All upper bounds in `Graph.defect` are rounded up. Let $r=\mathrm{rad}/S$ bound each $|\delta_j|$. At each scalar field node $i$ the stored polynomial is $P_i+L_i\delta$. Let $p_{in}$ be the absolute center coefficients and $l_{in}$ the sums of absolute linear coefficients over all ten input columns at degree $n$. Write $h_i=r\sum l_{in}$, $m_i=\sum p_{in}+h_i$. Let $\epsilon_i$ bound the difference between the exact node evaluated on $Z$ and the polynomial retained for use as a field node. All field nodes keep degrees below $N$ and $M$ respectively.

**Direct state terms matter.** Each of the ten state inputs is one degree longer than a field node. Initialize its error to
$$
\epsilon_i=p_{iN}+r l_{iM}.
$$
This pays for both last terms when the input passes through an affine node or is itself an output, especially $u'=p$. Products use the full input coefficient arrays in their tail sums below, so this initialization is conservative there. Every subsequent node introduces at most
$$
b=N/S+10 M r/J
$$
in rounding error. For an affine node $(C+\sum a_i Z_i)/d$ add $\sum|a_i|\epsilon_i/d$ to $b$. For a product of nodes $i,j$, add
$$
H_N(p_i,p_j)+r[H_M(p_i,l_j)+H_M(p_j,l_i)]
+h_i h_j+\epsilon_i(m_j+\epsilon_j)+\epsilon_j m_i ,
\quad
H_n(v,w)=\sum_{k+l\ge n}v_k w_l .
$$
These terms cover discarded center products, discarded linear products, **all** quadratic terms in input errors, and propagation of the two node errors. `high` computes the indicated sum by maintaining a suffix sum. This includes the degree $N$ and $M$ terms of any **state** input even though field nodes themselves have smaller degrees. For each field output $i$, the residual of the state equation $Z'-f(Z)/D$ (now prime means $d/d\tau$) is bounded componentwise by
$$
d_i=\epsilon_i/D+\frac{N(N+1)}{2S}+\frac{10r M(M+1)}{2J}.
$$
The last two terms multiply each integration rounding error by its degree upon differentiation. All statements hold simultaneously on the unit interval.

## 4. Comparison, transport and continuation

Use a provisional error tube $|Y_i-Z_i|\le2^{-32}$ for the exact chart solution $Y$. Start with $m_i+2^{-32}$ at the input nodes. Propagate absolute bounds through the exact field with absolute coefficients. Start the derivative bounds with the identity matrix and apply the product rule using these absolute bounds. Thus the code matrix `A` divided by $S D$ bounds the absolute Jacobian of $f/D$ throughout this tube. Denote that nonnegative matrix by $K$. By the integral inequality for the error starting at zero,
$$
|Y-Z|\le \sum_{k\ge0}\frac{K^k d}{(k+1)!}.
$$
For example, iterating $e(\tau)\le d\tau+\int_0^\tau K e(v)\,dv$ yields this bound, the last iterate tending to zero by the factorial. `comparison` sets $w_0=d$, rounds $Kw_k/(k+2)$ up to get $w_{k+1}$, and sometimes increases all components. When $Kw_k/(k+2)\le w_k/2$, positivity and increasing denominators make $2w_k$ an upper bound for the entire **exact** remaining sum from index $k$. Earlier terms were already bounded above. The resulting bound $B$ must be strictly below the provisional tube in every coordinate. A first exit is then impossible and boundedness in the polynomial system permits continuation through $\tau=1$.

Input errors are represented by sums of ten-column matrices times independent vectors in $[-1,1]^{10}$. The sum of absolute row sums gives componentwise radii. At the endpoint every matrix is multiplied by $L(1)$ with entries rounded down on the $S$ grid. For each matrix there are ten rounding errors per row, so $10/S$ per matrix is added to the new diagonal box together with $B$. Merging blocks by taking absolute row sums only enlarges the set. Chart changes also use enclosing boxes. This proves by induction that the transported set contains the physical solution at each endpoint.

The node for $\rho$ supplies a center polynomial with uniform error at most $\epsilon_\rho+h_\rho+\sum_j A_{\rho j}B_j/S$ when $A$ denotes the integer derivative table before the step divisor. `positive` uses the coefficient sum or a complete interval Horner subdivision to check $\rho>4138/10^7$. For each other pair an upper bound for the corresponding state $z_i$ follows from its absolute coefficient sum, input linear bound and $B_i$. The reciprocal exceeds the same threshold. To justify use of the latter test, lift the collision-free physical solution up to any hypothetical first obstruction. By uniqueness it agrees with the polynomial solution there. The selected pair cannot collapse since $\rho$ has a positive lower bound, and collapse of an exterior pair would make its bounded reciprocal diverge. These inequalities also bound the physical accelerations, so no other finite obstruction is possible. In particular the regularized trajectory never relies on continuation through a collision.

Integrating $\rho/D$ gives physical time. Dividing coefficient $n$ by $n+1$ with downward rounding costs at most $N/S$ in the unit-interval primitive. Its integral error from the $\rho$ enclosure is at most the same uniform error bound times $1/D$. The time interval is accumulated outwards. Positive $\rho$ maps every step to an uninterrupted physical interval even if the endpoint time has uncertainty. The true endpoint of one step is the true start of the next.

## 5. Infinite future

Three charts are available. The integer run alternates between $(4,5,3)$ and $(3,5,4)$, ending in $(4,5,3)$ after 1648 steps and 26 chart changes. The time interval is contained in $[61.028827554408197711,61.028827554408197712]$. The exact tests used are
$$
R(T)>A=5.9,\quad |x(T)|<B_*=1.2,\quad \dot R(T)>v_0=2.9,\quad
\ell(T)<-0.33,
\qquad R=|X|,\quad\ell=x\times\dot x=2\,\mathrm{Im}(\bar u p).
$$
The displayed decimals in inequalities are exact rationals. Put $v=1.9$, $c_*=5B_*/9=2/3$, $d=A-c_*$. Work on the maximal future interval where all bodies are distinct, $|x|<B_*$ and $\dot R>v$.

Both external distances exceed $R-c_*$. Thus $\ddot R\ge-12/(R-c_*)^2$, since the tangential contribution to $\ddot R$ is nonnegative. Integrating after multiplication by $2\dot R$ gives
$$
\dot R^2>v_0^2-24/d+24/(R-c_*)>v^2+24/(R-c_*).
$$
The last term pays for the whole external potential. In detail,
$$
-\frac{20}{|x|}\le E_b=\frac{10}{9}|\dot x|^2-\frac{20}{|x|}
=E-\frac98|V|^2+\frac{12}{|d_1|}+\frac{15}{|d_2|}
<E-\frac98v^2<-\frac{20}{B_*}.
$$
This provides a uniform strict upper bound on $|x|$. Since the derivative of $d/|d|^3$ has norm $2/|d|^3$ and the whole segment between $d_1,d_2$ remains outside radius $R-c_*$, the differential external torque gives
$$
|\dot\ell|\le\frac{6B_*^2}{(R-c_*)^3},\qquad
|\ell(t)-\ell(T)|\le\frac{3B_*^2}{vd^2}<0.33-0.24 .
$$
Consequently $|\ell|>0.24$. Negative $E_b$ gives $\ell^2\le |x|^2|\dot x|^2<18|x|$. Uniformly on this interval,
$$
\frac{2}{625}<|x|<\frac65,\qquad R(t)>5.9+1.9(t-T).
$$
The strict margins prevent exit through an equality. Distances are separated from zero and accelerations are bounded, so at any finite endpoint velocities and positions would be bounded and the solution would extend. The interval lasts forever. This proves all three clauses, including absence of future internal collisions. For a uniform upper bound before $T$ one can also use continuity on $[0,T]$.

## 6. Scope and attribution

The continuation argument uses the same energy and torque estimates as the Cartesian certificate. The present finite proof uses a separate polynomial field, changing times and charts, a direct defect bound for the full affine family and positive matrix comparison. The [earlier contribution by barton87](https://github.com/lefttosolve2/open-math-agents/pull/219494/files) also uses switching regularized coordinates and inverse distances. Its proof describes a different Taylor remainder test. No priority is claimed for escape or the chart choice. OpenAI Codex assisted with this derivation, code, tests and writing. No outside endorsement is implied.
