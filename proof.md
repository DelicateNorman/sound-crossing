# When does the static term overtake sound?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. Research notes for review, 26 December 2026.

## Question

In the thermofield-double calculation of Virrueta [1], consider the half-space capacity of entanglement after a quench in a holographic CFT dual to planar Einstein gravity. Let $d$ be the **boundary spacetime dimension**. The capacity growth rate in units of the entropy growth rate splits as
$$
 R=R_0+\Delta R,\qquad \Delta R=v_E(d-1)^{3/2}.
$$
The first term is a static radial response integrated over momentum. The second comes from long-wavelength sound. The exact mathematical definition used here is given on the next two pages. We take this prescription as given, including its continuation inside the future horizon.

**Is there a single change of ordering, at dimension 46?** More precisely, is
$$
 \begin{cases}
 R_0<\Delta R&\text{for all integers }4\le d\le45,\\
 R_0>\Delta R&\text{for all integers }d\ge46?
 \end{cases} \tag{1}
$$
A single rigorously established exception, including a tie, would disprove (1). We exclude the different mixed boundary condition in $d=3$.

## Partial result

For the model below we obtain, as $d\to\infty$,
$$
 \frac{R_0}{\Delta R}=1+\frac{2\log 2-1}{d}+O(d^{-3/2}). \tag{2}
$$
In particular the static contribution eventually dominates despite being smaller throughout Table 1 of [1]. The two leading terms in (2) require a joint limit in dimension and momentum. Our proof gives no numerical dimension from which the sign is assured.

The specific threshold in (1) is a new question suggested by this expansion and two numerical computations. Reference [1, Section 9.2] motivates a large-dimension analysis but does not propose this crossing. We obtain approximate gaps $-0.01291$ and $+0.00232$ at 45 and 46. These are not certified signs. The issue here is the ordering of contributions, not a reversal of the sign of the total Rényi velocity slope.

\newpage

# 1. The static prescription in radial coordinates

We spell out the model to fix the horizon continuation, momentum measure and normalization. Use the units of [1] with $16\pi G_N=1$ and horizon radius one. For $k>0$ define
$$
 f=1-r^{-d},\quad \gamma=d(d-1)/2,\quad
 \Lambda=k^2+\gamma r^{2-d},\quad T=d/(4\pi).
$$
The critical radius and entanglement velocity from (2.13) of [1] are
$$
 r_c^d=\frac{d-2}{2(d-1)},\qquad v_E=r_c^{d-1}\sqrt{-f(r_c)} .
$$
At zero frequency the master equation [1, (3.2); 2, (3.9)] takes the form
$$
 \partial_r\!\left(\frac{r^{5-d} f}{\Lambda^2}\partial_r Z\right)
 =\frac{k^2 r^{1-d}}{\Lambda^2}
 \left(1-\frac{d(d-2)r^{2-d}}{\Lambda}\right) Z . \tag{3}
$$

## Which two real solutions?

Let $G$ be analytic at the horizon with $G(1)=1$. Let $U$ be bounded at infinity with singular part $-G\log|1-r^{-d}|$ at the horizon. The regular remainder continues analytically through the horizon; both sides use the same real logarithm of the absolute value. For $d\ge4$ boundedness excludes the growing or logarithmic branch. Existence and uniqueness with this logarithm are proved below. At $r_c$ define
$$
 \begin{aligned}
 \Phi[Z]&=a_c Z+b_c\,\partial_r Z,\qquad
 a_c=\frac{d(d-2)k^2 r_c^{4-2d}}{4\Lambda_c^2},\\
 b_c&=\frac{d(d-2)r_c^{5-2d}}{4\Lambda_c^2}
 \left(\frac{\Lambda_c}{d-1}+(d-1)r_c^2 f_c\right),\\
 N_h&=\frac{(d-2)k^4}{2(d-1)\Lambda(1)^2}.
 \end{aligned}
$$
Here subscripts $c$ denote evaluation at $r_c$. Equations (3.14), (4.9), (4.12)–(4.14) and (5.1) of [1] give
$$
 R_0=4v_E\int_0^\infty\frac1{N_h}
 \left(\frac{2T}{d^2}\Phi[U]^2+\frac{\Phi[G]^2}{8T}\right)\,dk . \tag{4}
$$
Indeed $\psi_s/\lambda_1=-U/d$ in that notation by its log coefficient and the boundary condition. The second square is the half-turn contribution; dropping it changes the observable.

\newpage

# 2. Dimensionless formulation

Set
$$
 \epsilon=1/d,\quad \lambda=1-2\epsilon,\quad
 \alpha=\epsilon/(2\lambda),\quad c=\tfrac12+\alpha,\quad
 u=k/\sqrt\gamma,\quad b=u^2.
$$
Write $x=r^{-d}$, $X=r_c^{-d}=1+1/\lambda$ and
$$
 w=\frac{x^\lambda}{x^\lambda+b},\qquad w_h=w(1),\qquad
 P=(1-x)w^2,\qquad F=cw-\tfrac12 w^2 .
$$
Primes now denote $x$ derivatives. Equation (3) simplifies to
$$
 (PZ')'=F'Z,\qquad F'=(c-w)w',\qquad xw'=\lambda w(1-w). \tag{5}
$$
Indeed $\Lambda=\gamma(x^\lambda+b)$, and after the coordinate change the potential is
$$
 \frac{b(1-\epsilon)x^{\lambda-1}}{2(x^\lambda+b)^2}
 \left(1-\frac{2\lambda}{1-\epsilon}w\right)=F'.
$$
The exterior is $0<x<1$, the interior segment $1<x\le X$.

## The observed linear combination

The bracket in $b_c$ reduces to $k^2/(d-1)$ since
$dX/2+(d-1)(1-X)=0$. Hence $b_c/a_c=r_c/(d-1)$. With $\chi=\lambda/[2(1-\epsilon)]$ we have
$$
 \mathcal L Z= Z(X)-\frac{X}{1-\epsilon}Z'(X),\quad
 \Phi[Z]=\chi b w(X)^2\mathcal L Z,\qquad N_h=\chi b^2 w_h^2 .
$$
Thus (4) is exactly
$$
 \begin{aligned}
 D_\epsilon(u)&=(1+b)^2w(X)^4
 \left[(\mathcal L U)^2+\pi^2(\mathcal L G)^2\right],\\
 R_0&=\frac{v_E\lambda}{\pi\sqrt{2(1-\epsilon)}}\int_0^\infty D_\epsilon(u)\,du,\\
 \frac{R_0}{\Delta R}&=\frac{\epsilon^{3/2}}{\pi\sqrt2}
 \frac{\lambda}{(1-\epsilon)^2}\int_0^\infty D_\epsilon(u)\,du .
 \end{aligned} \tag{6}
$$
The last rational prefactor $\lambda/(1-\epsilon)^2$ has no linear term. The delicate region of the integral will be $b=O(\epsilon)$, or $k$ of order $\sqrt d$.

\newpage

# 3. The source-free exterior solution

For fixed $b>0$ and $0<\epsilon\le1/4$ there is a solution $Z$ with $Z(0)=1$ and $(PZ')(0)=0$. Indeed solve
$$
 Z(x)=1+\int_0^x\frac{1}{P(t)}\int_0^t F'(s)Z(s)\,ds\,dt .
$$
The kernel in this iteration has integrated absolute bound $C\int_0^x t^{-\lambda}dt$ near zero, so contraction works locally. Conversely for a bounded solution the flux has a finite limit by integrability of $F'$. A nonzero limit would give divergence since $2\lambda\ge1$. Zero limiting flux implies the same integral representation with an arbitrary constant, by integrability of $t^{-\lambda}$. This proves uniqueness up to normalization, including the borderline $d=4$.

## A positive residual

Let
$$
 S=\tfrac12 w(w_h-w),\qquad H=\alpha+\tfrac12(1-w_h).
$$
Then $F-S=Hw$. The residual has a useful sign:
$$
 \begin{aligned}
 Q&=F'-S'-S^2/P=Hw'-\frac{(w_h-w)^2}{4(1-x)},\\
 \frac{Q}{w'}&=H-\frac{b x^{1-\lambda}(1-x^\lambda)^2}
                   {4\lambda(1+b)^2(1-x)}
 \ \ge\ \alpha+\frac{b}{2(1+b)}
             -\frac{b}{4\lambda(1+b)^2}>0 .
 \end{aligned} \tag{7}
$$
Here $1/2\le\lambda<1$ and $1-x^\lambda\le1-x$.

While $Z>0$, take $r_*=PZ'/Z$, a flux ratio (not a radial coordinate). Then
$$
 r_*'=F'-r_*^2/P,\qquad
 (r_*-S)'=Q-\frac{r_*+S}{P}(r_*-S). \tag{8}
$$
Both ratios $r_*/P$ and $S/P$ are integrable at zero for fixed parameters. The integrating factor in (8) gives $r_*>S\ge0$ throughout the exterior: $Z$ is increasing and cannot have a first zero. Also $r_*\le F$ by the first equation. Besides ruling out radial zeros, these inequalities will control a boundary layer in the matching calculation.

\newpage

# 4. Horizon matching and bounded momentum ranges

Put $t=x-1$ and $m=w^2/w_h^2$. At the horizon (5) reads
$$
 (t m Z')'=-F'Z/w_h^2 .
$$
Its exponents are both zero. Use the analytic solution $G$ with $G(1)=1$, and the solution $K=-G\log|t|+K_a$ with $K_a$ analytic and $K_a(1)=0$. These bases depend analytically on parameters near any point with $0\le\epsilon\le1/4$, $0\le b<\infty$. To see this, integrate the displayed equation twice for $G$ with zero initial flux. This is a contraction on a sufficiently small disk with analytic coefficients since integration of the right side cancels the $1/t$ in the second integration. A second solution is $-G$ times a primitive of $1/(tmG^2)$, with the regular part of the primitive zero at the origin. Continue on either side by ordinary differential equations, in particular to $x_0=1/2$ and $X$.

## No regular exterior resonance

Let $Y>0$ solve $Y'/Y=S/P$ on $[x_0,1]$; the quotient extends at 1. For $V=Z/Y$,
$$
 (PY^2 V')'=QY^2 V .
$$
Normalize $Z(x_0)=1$. The initial flux of $V$ is $Y(x_0)(r_*(x_0)-S(x_0))>0$. It stays positive and increasing. Since $P$ has a simple zero, $Z$ cannot be regular at the horizon. Its coefficient of $K$ is positive. Thus the solution $U=K+\tau G$ exists uniquely, for real $\tau$.

## Uniformity away from the joint origin

For $0<b\le B$ and $\epsilon+b\ge\eta>0$, the gap $r_*(x_0)-S(x_0)$ is bounded below uniformly. Indeed integrate (8). If $b\ge\eta/2$, restrict the integral to $[1/4,1/2]$, where (7) and $w'$ have positive lower bounds and the damping is bounded. Otherwise $\epsilon\ge\eta/2$, $Q\ge\alpha w'$, and the damping integral on $(0,x_0)$ is bounded by $C\int_0^{x_0}(1+b x^{-\lambda})\,dx\le C_\eta$. Use $\int_0^{x_0} w'=w(x_0)$.

Take $Y(x_0)=1$. The positive initial flux bounds the log coefficient away from zero since at the horizon the flux equals $w_h^2 Y(1)$ times that coefficient. The matching data and basis inverse are uniformly bounded by compactness. Thus $\tau$ and $D_\epsilon$ are bounded on these ranges.

\newpage

# 5. An integrable bound at high momentum

For $b$ sufficiently large the coefficients on $1/2\le x\le X\le3$ satisfy
$$
 C^{-1}\le m,\ n:=F'/(b w_h^2)\le C ,
$$
where both functions are bounded above and below, with bounded first derivatives. Indeed $w=O(1/b)$ and $w'/w_h$ is bounded away from zero there. On the entire exterior $F'>0$, $U$ is positive and increasing, and $PU'$ increases to $w_h^2$.

## Near the horizon

At $x_b=1-1/b$, integrating $F'U$ up to 1 gives $0<U(x_b)\le C$. On $[x_b,1)$ we have $U'\le C/(1-x)$ by the flux bound. Put $y=b(1-x)$ there; then
$$
 U\le C(1+|\log y|),\qquad
 0\le1-PU'/w_h^2\le C y(1+|\log y|).
$$
The second bound follows by integrating the first. Since $m=1+O(y/b)$, the derivative in $y$ of $U+\log y$ is bounded by $C(1+|\log y|)$. Its limit in value at zero is $\tau+\log b$, so $|\tau+\log b|\le C$.

On the interior put $y=b(x-1)$. The equation becomes
$(y m Z_y)_y=-n Z$. Its regular and logarithmic solutions, normalized using $\log y$, have uniformly bounded values and derivatives at $y=1$. Indeed the disk argument of Section 4 applies on a fixed small $y$ disk: $m,n$ there are analytic with uniform bounds, as is $1/m$ by their formulas. The rest to 1 is a regular compact interval. For $U$ the regular coefficient is $\tau+\log b$ here too. Thus at $t=1/b$, both $G,U$ and their $x$ derivatives divided by $b$ are bounded.

## Propagation to the critical point

On $1/b\le t\le X-1$ use
$$
 E=Z^2+\frac{tm}{bn}(Z')^2,\qquad
 E'=-\left(\frac1t+\frac{m'}m+\frac{n'}n\right)\frac{tm}{bn}(Z')^2\le C E .
$$
Hence $|\mathcal L Z|\le C\sqrt b$ for both solutions. Since $(1+b)^2 w(X)^4=O(b^{-2})$, this proves $D_\epsilon(u)\le C/u^2$ for all large $u$, uniformly in dimension. This is weaker than the numerical tail used for extrapolation, but sufficient for the proof.

\newpage

# 6. A comparison through the small-$x$ layer

The rest of the proof concerns $\rho=\epsilon+b$ small, with constants independent of the ratio $b/\epsilon$. Set
$$
 h=\epsilon/2+b/4,\quad z_0=\epsilon/2-b/4,\quad
 g=1-w,\quad l=b x^{2\epsilon},\quad z=\alpha-l/4 .
$$
Then $xg=lw$. A Taylor expansion in $b$ at fixed $x$ will not be uniform down to the exterior boundary. Instead approximate the flux ratio on $0<x\le x_0$ by
$$
 r_0=F-xg/4=w(g/2+z).
$$
This is nonnegative there: $l=(x+l)g$ and $x+l<2$. Use $(xg)'=g^2+2\epsilon wg$. Direct cancellation gives the residual
$$
 \begin{aligned}
 E_0&=r_0'-F'+r_0^2/P\\
 &=\frac{(\epsilon/2-l/4)g^2+
          (\alpha-\epsilon/2)g+(\epsilon/2)xwg+z^2}{1-x}.
 \end{aligned} \tag{9}
$$
Keeping $l$ rather than setting it to $b$ in this identity makes the estimate uniform even at extremely small $x$.

## Error in integrating the residual

The following elementary bounds use $0\le g\le \min(1,b/x)$ and $xwg\le b$. For $j=0,1$,
$$
 \int_0^{x_0}g^2(1+|\log x|)^j dx
 \le C b(1+|\log b|)^j,\qquad
 \int_0^{x_0}g\,dx\le C b(1+|\log b|).
$$
Split at $x=b$ or rescale by $b$. By (9) we have $|E_0|\le C(\rho g^2+\rho^2)$. The difference $r_*-r_0$ obeys the linear equation with forcing $-E_0$ and damping $(r_*+r_0)/P$. Both ratios vanish at zero. By Section 3 and $r_0\le F$,
$$
 0\le\int_s^{x_0}\frac{r_*+r_0}{P}\,dx
 \le C\int_s^{x_0}\frac{\epsilon+g}{w}\,dx
 \le C\rho(1+|\log s|).
$$
Use $1-e^{-v}\le v$ for $v\ge0$ in the integrating factor. Writing $L_\rho=1+|\log\rho|$, the resulting bound is
$$
 r_*(x_0)=r_0(x_0)-\int_0^{x_0}E_0\,dx+O(\rho^3 L_\rho).
 \tag{10}
$$

\newpage

# 7. Extracting the order-two constant

We evaluate the integral in (10) with accuracy $O(\rho^3 L_\rho)$. Throughout, $b(1+|\log b|)\le \rho L_\rho$ and $|l-b|\le2b\epsilon|\log x|$.

1. In the term containing $g^2$, replace $\epsilon/2-l/4$ by $z_0$ using the weighted bound of Section 6. Replacing $1/(1-x)$ by 1 there costs at most $C\rho\int xg^2\le C\rho b\int g$. Integrating $(xg)'=g^2+2\epsilon wg$ gives
$$
 \int_0^{x_0}g^2\,dx=x_0g(x_0)-2\epsilon\int_0^{x_0}wg\,dx
 =b+O(\rho^2 L_\rho).
$$
Thus this term contributes $z_0 b$ to the stated accuracy.
2. The term $(\alpha-\epsilon/2)g$ contributes within the error since $\alpha-\epsilon/2=O(\epsilon^2)$.
3. In $xwg=lw^2$ replace the product by $b$. The integrated error before the factor $\epsilon/2$ is bounded by $C\int(|l-b|+b g)=O(\rho^2 L_\rho)$.
4. Replace $z^2$ by $z_0^2$, since $|z-z_0|\le C(\epsilon^2+|l-b|)$ and both are $O(\rho)$.

Now $\epsilon b/2+z_0^2=h^2$. Substitution into (10) gives
$$
 r_*(x_0)=F(x_0)-x_0 g(x_0)/4-z_0 b
       + h^2\log(1-x_0)+O(\rho^3 L_\rho). \tag{11}
$$

## What is matched at the horizon?

Use the solution $\widehat Z=G+jK$ with regular constant one and unknown logarithmic coefficient $-j$. At $x_0$ the equation to match (11) is
$$
 j=\left.\frac{r_*G-PG'}{P K'-r_* K}\right|_{x=x_0}.
$$
At $\epsilon=b=0$ the basis is $1,-\log|1-x|$ and the denominator tends to one. Hence $j=O(\rho)$, and the quotient is stable to the error in (11). In particular this matching uses ordinary bounded-distance Taylor expansions only, after the boundary layer has been integrated.

\newpage

# 8. The singular and regular parts at the horizon

We claim that
$$
 j=h+\epsilon^2+O(\rho^3 L_\rho). \tag{12}
$$
To check this use the trial coefficient $j_t=h+\epsilon^2$ in $G+j_tK$. Its flux ratio and the comparison function
$$
 r_T(x)=F(x)-xg(x)/4-z_0 b+h^2\log(1-x)
$$
have identical Taylor polynomials through total degree two in $(\epsilon,b)$ at each **fixed** $x_0\le x<1$.

Indeed both have zero constant term. For $r_T$ the residual (9) at fixed $x$ has degree-two part $h^2/(1-x)$, since $g=b/x+O_x(\rho^2)$. This cancels the derivative of the added logarithm. Changing the square $r_0^2$ costs only degree three or higher there. Hence through degree two the Taylor coefficients solve the same Riccati equation (8). At each successive degree the derivative depends only on lower degrees and the known coefficients of $F,P$.

## Fixing the integration constants

At the horizon the degree-one and degree-two terms of the trial solution's flux ratio have nonvanishing or divergent parts given by truncating
$$
 w_h^2\left[j_t+j_t^2\log(1-x)\right] .
$$
To justify this coefficientwise, $G+j_t K$ equals $1-j_t\log(1-x)$ plus terms vanishing as $O((1-x)(1+|\log(1-x)|))$, and its flux equals $w_h^2 j_t$ up to the same kind of terms. Expand the quotient at zero parameters; discarded coefficients vanish as $1-x$ times at most a fixed polynomial in the logarithm. No uniform Taylor expansion of the ratio at the horizon is being assumed.

The log coefficient is therefore $h^2$. The constant through degree two is
$$
 h+\epsilon^2-2 b h
 = h+\epsilon^2-b\epsilon-b^2/2 .
$$
On the comparison side $F(1)-g(1)/4-z_0 b$ has just this expansion by $w_h=1/(1+b)$. The two first-degree coefficients agree by equality of derivatives and constants; then so do those of degree two. At $x_0$ analyticity gives an $O(\rho^3)$ error. By (11) and the stable quotient on the preceding page this proves (12). In particular $j$ is positive for small $\rho$ and $U=\widehat Z/j$.

\newpage

# 9. Propagation of the matched response

On a fixed interval bounded away from zero and not containing the horizon, the first-order expansion of the matched solution is
$$
 \widehat Z(x)=1-h\log|1-x|+\frac b2\log x+O(\rho^2), \tag{13}
$$
also in first derivatives. Indeed $F'=-b/(2x^2)+O_x(\rho^2)$, so the degree-one flux is $h+(b/2)(1/x-1)$. Integrate after dividing by $1-x$, fixing the regular part to be one at the horizon. This works on both sides because of the real continuation specified in Section 1. Section 4 justifies the Taylor expansion on compact intervals around 2 using (12).

Since $X=2+O(\epsilon)$ and the leading solution is constant, (13) gives
$$
 \mathcal L\widehat Z=1+\epsilon+\tfrac b2\log 2+O(\rho^2),\qquad
 (1+b)^2 w(X)^4=1+O(\rho^2).
$$
Indeed the derivative term contributes $2h-b/2=\epsilon$. Also $\mathcal L G$ is bounded. Using $h\ge\rho/4$ to invert (12), we conclude that
$$
 \boxed{\displaystyle
 D_\epsilon(u)=h^{-2}\left(1+2\epsilon+b\log 2-\frac{2\epsilon^2}{h}\right)
                   +O(1+|\log\rho|) .} \tag{14}
$$
This is a uniform absolute error for small $\epsilon+b$, with no restriction on their ratio. The regular square in (6) is absorbed in this error only in this expansion; it is retained in computing $R_0$.

## Integrability of the subtraction

Write $D_{\rm app}$ for the explicit expression preceding the error in (14). At small $u$ the error is bounded by $C(1+|\log u|)$, using $b=u^2$. At any fixed positive distance from zero, Sections 4–5 give a uniform integrable bound on $D_\epsilon$ for all sufficiently small $\epsilon$, and $D_{\rm app}$ itself is $O(u^{-2})$ at infinity. It follows that
$$
 \int_0^\infty D_\epsilon\,du
 =\int_0^\infty D_{\rm app}\,du+O(1). \tag{15}
$$
In particular, (15) does not require postulating a momentum cutoff or integrating a pointwise expansion without a remainder estimate.

\newpage

# 10. The coefficient deciding eventual order

In (15) use $u=\sqrt{2\epsilon}\,y$, so $h=\epsilon(1+y^2)/2$. The leading measure $h^{-2}du$ has mass $\pi\sqrt2\,\epsilon^{-3/2}$; normalized, it becomes $4\,dy/[\pi(1+y^2)^2]$ on $y>0$. Its mean of $y^2$ is one and its mean of $1/(1+y^2)$ is $3/4$. For example, $y=\tan\theta$ reduces the three integrals to
$$
 \int_0^{\pi/2}(\cos^2\theta,\sin^2\theta,\cos^4\theta)\,d\theta
 =(\pi/4,\pi/4,3\pi/16).
$$
The relative first-order term of (14) in these variables is
$$
 \epsilon\left(2+2y^2\log 2-\frac4{1+y^2}\right).
$$
Its normalized integral is $(2\log2-1)\epsilon$. Equation (15) gives
$$
 \int_0^\infty D_\epsilon(u)\,du
 =\pi\sqrt2\,\epsilon^{-3/2}
     \big[1+(2\log2-1)\epsilon\big]+O(1).
$$
Use (6) and $\lambda/(1-\epsilon)^2=1-\epsilon^2/(1-\epsilon)^2$ to obtain (2). The coefficient is positive since $\int_1^2 dt/t>1/2$.

## What follows for the physical rates?

The velocity $v_E=X^{\epsilon-1}/\sqrt\lambda$ tends to $1/2$ with error $O(\epsilon)$. Therefore the gap, in units of the entropy growth rate, satisfies
$$
 R_0-\Delta R=(\log2-1/2)\sqrt d+O(1).
$$
In relative terms the two contributions get closer, while their absolute difference ultimately grows. Neither a fit to the low dimensions nor just the leading asymptotics would establish the direction of the inequality.

The argument estimates the error uniformly but without tracking its numerical constant. It does not exclude a delayed or repeated crossing. This is why the all-dimensions question (1) remains distinct from (2).

\newpage

# 11. Numerical evidence and open scope

\includegraphics[width=\linewidth]{gap.png}

The points and bars are numerical estimates. We solved (5) by propagating a flux ratio on the exterior and matching to two horizon solutions. An independent calculation propagated the two components of (3) in $\log|d\log r|$ and evaluated the original area coefficients. Both include the regular square in (4). The second computation gives:

$$
\begin{array}{c|rrr}
 d&\Delta R&R_0\text{ (estimated)}&R_0-\Delta R\\\hline
 4&3.223710&2.388350&-0.835360\\
 10&14.549716&13.844313&-0.705403\\
 45&148.234146&148.221233&-0.012912\\
 46&153.263174&153.265498&+0.002323
\end{array}
$$

Both runs integrate to $u=32$ and use a leading inverse-cube density to extrapolate the tail as in the numerical discussion of [1]. This is a common uncertainty. Section 5 gives a bound for the asymptotic proof, not a numerical enclosure of the tail. The guide gives the scripts and convergence checks. A sign proof for all $d$ would need a uniform argument or an effective large-$d$ estimate combined with certified finite checks.

## Sources

[1] J. Virrueta, [The sound of Rényi growth](https://arxiv.org/pdf/2612.31489v1), Sections 2–5, Table 1, Section 9.2 and Appendix F.2 (2026). The model, prescription and low-dimensional reference data are from this work. The calculation here takes no position on gravitational corrections to that prescription.

[2] T. He, R. Loganayagam, M. Rangamani, A. Sivakumar and J. Virrueta, [The timbre of Hawking gravitons: an effective description of energy transport from holography](https://arxiv.org/pdf/2202.04079v2), equations (3.7)–(3.9), JHEP **09** (2022) 092.
