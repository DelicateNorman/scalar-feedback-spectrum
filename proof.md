# Thermal scaling at a vanishing field dimension

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. A benchmark for the local potential approximation

Consider the scalar fixed potential on the line
$$
              u-\epsilon x u'=F(u''),\qquad u''>-1 .
$$
Take even smooth potentials with $u''(0)<0$, exactly one stationary point on $x>0$ (a minimum), and $u(x)\to\infty$ as $x\to\infty$. The field scaling parameter is positive and tends to zero. Use the thermal exponent in units of the spatial dimension, i.e. $\tau=(1/\nu)/d$ in the conventions of §2.

**Result proposed for review.** For the optimized threshold
$$
                       F(t)=\frac{1}{1+t},
$$
such solutions exist for every sufficiently small $\epsilon>0$. For every such solution, with $L=\log(1/\epsilon)$, the first nonconstant even scaling exponent satisfies
$$
       \boxed{\displaystyle
         \frac{\tau}{\epsilon}=2L+\log L+\log(4/\pi)-1+o(1).}
$$
In particular the leading term in $\tau$ is neither a constant times $\epsilon$ nor a constant divided by $L$. The estimate concerns a specified truncation, not the exact exponent of the interacting field theory. We do not need uniqueness of the global potential.

The approach is to convert the equation to the log of a positive profile. The locations and amplitudes of two separating peaks are fixed by a small loss of mechanical energy when following the equation backwards. An exact odd scaling mode then determines the nearby even mode up to an error $o(\epsilon)$ by correcting its boundary condition. Both corrections matter at constant order in the boxed formula.

**Reading guide.** Sections 11–21 vary the regulator. Sections 22–33 study the ordinary scalar model with a running kinetic term. The open question is (36), concerning **complex** modes. For that question use §§1–8 for the profile, §22 for the normalization and §§28–33 for the characteristic function. The other sections supply context and checks. This is not a solution of the $7/2$ conjecture of [1].

\newpage

## 2. Physical and spectral conventions

For the isotropic scalar Lifshitz local potential approximation, keep a kinetic term $q^4$, freeze its coefficient to one and discard all derivative corrections, including the quadratic gradient term. Set
$$
       \epsilon=\frac{d-4}{2d},\qquad s=q^4/k^4,\qquad
       R_k=k^4 r(s).
$$
In particular $d\downarrow4$ here, **not** the conjectural $7/2$ of [1, (19)]. In the Wetterich equation on a constant field [1, (9)–(13)], the radial measure is proportional to $k^d s^{d/4-1}ds$ and $k\partial_k R_k=4 k^4(r-sr')$. This gives the dimensionless flow
$$
 \partial_{\log k} u=d[-u+\epsilon x u'+F(u'')],\qquad
 F(t)=\int\frac{d\mu(s)}{s+r(s)+t},
 \quad d\mu=\frac{s^{d/4-1}(r-sr')\,ds}{\int_0^\infty s^{d/4-1}(r-sr')\,ds}.
$$
Constants in front of the integral have been absorbed by multiplying the potential and rescaling its field by the square root of the same factor, leaving the second derivative unchanged. For $r=(1-s)_+$ one gets §1. The ordinary scalar local potential equation at dimension $D=d/2$ has the same $\epsilon=(D-2)/(2D)$ and normalized radial integral in $s=q^2/k^2$. Its scaling exponents in RG time use the multiplier $D$ rather than $d$.

For $w=-1/F'(u'')$ and $\chi(x)=\exp[-\epsilon\int_0^x t w(t)dt]$, the linearized perturbation $k^{-d(1-\lambda)}v(x)$ obeys
$$
          -(\chi v')'=\lambda\,w\chi v .
$$
Use the closed quadratic form of $\int \chi |v'|^2 dx$ on $L^2(w\chi\,dx)$ obtained by closing smooth compactly supported functions. We use the even sector and put $\tau=1-\lambda_{\mathrm{ev},1}$, where the eigenvalues start at index zero and the constant gives $\lambda_{\mathrm{ev},0}=0$. Equivalently take the Neumann form on the positive half-line. For the optimized threshold the spectral statements, including discreteness, follow below.

\newpage

## 3. Positive profiles

Use the Legendre map of [2], in one-component notation. Write
$$
 y=x+u'(x),\quad V(y)=u(x)+u'(x)^2/2,
 \qquad c=\tfrac12-\epsilon,\qquad f(y)=\exp[-c(V(y)-1)] .
$$
The map covers the line since $1+u''>0$ and $u'>0$ past the minimum. Now $V'=u'$, $V''=u''/(1+u'')$, and
$$
          V''=1-V+\epsilon y V'+c(V')^2 .
$$
Consequently
$$
             f''-\epsilon y f'+ f\log f=0 .                    \tag{1}
$$
This is the usual local potential Polchinski equation in exponential variables; compare [3, (2.1)]. The required profile is even, positive, has $0<a=f(0)<1$, and increases strictly to a maximum at some $R>0$, then decreases to zero. On a nonconstant solution all extrema are strict by (1) and uniqueness at $f=1$. We will also prove that every such profile gives an admissible $u$.

Set
$$
     A=\sqrt e,\quad U(f)=\tfrac12 f^2\log(f/A),
     \quad {\cal E}=\tfrac12(f')^2+U(f).
$$
Then ${\cal E}'=\epsilon y(f')^2$. For a profile on $y>0$, ${\cal E}$ increases to zero: a sequence with $f'\to0$ exists by monotone convergence of $f$ in the tail. Thus $f<A$ and
$$
   |f'|\le f\sqrt{\log(A/f)},\qquad
   \big|(\sqrt{\log(A/f)})'\big|\le\tfrac12 .                     \tag{2}
$$
In particular the logarithmic derivative grows at most linearly for each fixed profile. Formula (1) then gives polynomial growth bounds for the second logarithmic derivative. These estimates will suffice for the operator domains.

With $k_0=\sqrt{\log(A/a)}$ (unrelated to the RG scale), the exact energy balance is
$$
                 a^2 k_0^2=2\epsilon\int_0^\infty y f'(y)^2\,dy . \tag{3}
$$

\newpage

## 4. Existence by shooting

Felder [4] already constructed families of fixed points. We give a short shooting argument to specify exactly the class used in the estimates.

For $0<a\le1/2$, shoot from $f(0)=a$, $f'(0)=0$. While the energy stays negative, (2) prevents escape from the positive domain on a finite interval, and the solution remains bounded. Consider two competing events:

- the energy reaches zero before a first positive local minimum;
- a first positive local minimum occurs at negative energy.

Both sets of initial data are relatively open and disjoint. The extrema are transverse, and if energy hits zero, the solution continues locally at a positive value and the energy becomes strictly positive, even if the contact is at a maximum. A minimum at zero energy would require $f=A$ and hence would be a maximum.

For $a=1/2$ and $\epsilon=0$ the orbit is periodic since the energy lies strictly between $U(1)$ and zero, with two simple turning points. Continuous dependence gives the second event for sufficiently small positive $\epsilon$. For each such $\epsilon$, taking $a$ sufficiently small gives the first. Indeed while $f<1$ it increases with $f''>0$. In the absence of earlier contact, on $1/2\le f\le3/4$ it has
$$
           f'\ge\sqrt{2(U(a)-U(f))}\ge c_1>0 .
$$
The elapsed time up to $f=1/2$ is bounded below for small $a$ by (2). Thus the energy gained in this passage alone is at least $c_2\epsilon$, exceeding $|U(a)|$ for small $a$.


By connectedness some initial datum has neither event. This gives a global bounded positive solution with at most one positive critical point. The initially increasing part must cross 1 by convexity below 1. Any eventual monotone limit is zero: integrate (1) using (2) to get
$$
 f'(y)=e^{\epsilon y^2/2}\int_y^\infty e^{-\epsilon t^2/2}f(t)\log f(t)\,dt.
$$
A strictly positive limit different from 1 would imply $|f'|\ge C/y$ for large $y$ by the first $1/y$ of this integral. Convergence to 1 from above or below contradicts the sign in the same identity. Hence precisely one maximum occurs and the required profile exists.

\newpage

## 5. Invertibility and the two exact modes

Put $b=f'/f$, $\rho=f^2 e^{-\epsilon y^2/2}$. The nonnegative form $\int |h'|^2\rho\,dy$ in $L^2(\rho\,dy)$ has operator
$$
 \mathcal D h=-h''+(\epsilon y-2b)h'.
$$
Multiplication by $\sqrt\rho$ conjugates it to
$$
         H=-\frac{d^2}{dy^2}+Q,\quad
         Q=-\log f+\epsilon^2 y^2/4-\epsilon/2,                 \tag{4}
$$
by (1). This smooth even confining potential is bounded below and tends to infinity. We use the standard one-dimensional Sturm oscillation theorem: the eigenvalues are discrete, simple and ordered by the number of zeros, starting at zero zeros for the ground state. On the half-line even and odd modes correspond to Neumann and Dirichlet conditions. The ground state is $\sqrt\rho$, with eigenvalue zero. Polynomial bounds from (2) and Gaussian weight justify using the functions below in the operator domain, e.g. by cutoff in the differential identities.

The exact odd modes (cf. [3, (2.5)–(2.7)]) are
$$
       \mathcal D b=(1-\epsilon)b,\qquad
       \mathcal D X=\epsilon X,\quad X(y)=y+b(y)/c .
$$
Indeed differentiate (1) in logarithmic variables, then use $\mathcal D y=\epsilon y-2b$. The first mode has exactly three zeros $0,\pm R$. The other is nonzero with $X'(0)>0$, and its eigenvalue is smaller, so it has only one zero, at zero. Thus $X>0$ on $y>0$, and
$$
          X'(y)=\epsilon\,\rho(y)^{-1}\int_y^\infty X(t)\rho(t)\,dt>0 .
$$
In particular $X$ increases to infinity: $|(\log\rho)'|\le C(1+y)$ by (2), so the interval $[y,y+1/y]$ supplies the lower bound $C'\epsilon X(y)/y$ for $y\ge1$.

We can now invert $x=X(y)=y-V'(y)$ for any shot profile of §3. Set $u=V-(V')^2/2$; then $u'=V'$, $1+u''=1/X'>0$, and (1) gives the equation of §1. The extrema have the required signs, including $u''(0)<0$. Beyond the minimum $u'>0$ and $u=\epsilon x u'+X'>0$. If $u$ were bounded, $u'\le u/(\epsilon x)$ would tend to zero, contradicting $V\to\infty$. This proves admissibility.

\newpage

## 6. Spectral equivalence and preliminary scales

The weight $w(X)=1/(X')^2$ for the optimized threshold. Consequently
$$
 \frac{d}{dy}\log\frac{\chi(X)}{X'}
     =\frac{-\epsilon X-X''}{X'}=2b-\epsilon y .
$$
Thus $\chi(X)/X'$ is proportional to $\rho$. Both the squared norm and the derivative form of §2 pull back to those of §5 with this same factor. Compact support is preserved in both directions. In particular $\lambda_{\mathrm{ev},1}$ is the second Neumann level of (4), strictly between $\epsilon$ and $1-\epsilon$ by the exact odd modes. It remains to compute its separation from the latter.

From here write $k=k_0=\sqrt{\log(A/a)}$. Work along any sequence of profiles with $\epsilon\downarrow0$. Then $a\to0$. Indeed an interior limiting initial value gives a periodic orbit at $\epsilon=0$ and hence an additional minimum on a bounded interval. If $a\to1$, $(f-1)/(1-a)$ converges in $C^2$ on fixed compact sets to $-\cos y$ by differentiability with respect to initial data, with the same contradiction.

Thus $k\to\infty$ and $f(R)\to A$ since $U(f(R))\ge U(a)$ and $f(R)>1$. The time to reach $1/2$ is at least $2k-O(1)$ by (2). As in §4, the gain up to $3/4$ implies
$$
             \epsilon\le C a^2 k .
$$
The time to reach $1/2$ is also $O(k)$. Up to $f=2a$, $f''\ge C a k^2$ gives time $O(1/k)$. On $2a\le f\le1/2$ use
$$
    f'\ge \sqrt{f^2\log(A/f)-a^2 k^2}
                   \ge c_1 f\sqrt{\log(A/f)} .
$$
At the crossing of $1/2$, energy tends to zero and $\epsilon y=o(1)$. Hence, by continuous dependence from that crossing, the remaining time to the transverse maximum is bounded, $R=O(k)$, and locally in $C^2$,
$$
              f(R+t)\longrightarrow G(t)=A e^{-t^2/4}.
$$
This Gaussian is the zero-energy orbit through the limiting maximum.

\newpage

## 7. Uniform tails and the energy constant

Write $z(y)=\sqrt{\log(A/f(y))}$, so $z(y)\le z(R)+|y-R|/2$. Uniformly on $y\ge0$,
$$
            z(y)\ge c_1|y-R|-C_1 .                               \tag{5}
$$
On the increasing side this follows by the lower derivative bound in §6, since there $-z'\ge c_2>0$ between $2a$ and $1/2$, and the remaining two pieces take bounded time. On the decreasing side start at $y=R+t_0$ for a fixed $t_0$ large enough that $z\ge2$. Apply the last integral identity in §4 on
$$
              [y,y+(1+z(y)+\epsilon y)^{-1}].
$$
Over that interval the exponential weight relative to its initial value is bounded below by a positive constant, and so is $f(t)/f(y)$ by (2). The logarithm is negative and its magnitude at least a constant times $z(y)^2$ there and thereafter. Hence
$$
           z'(y)\ge c_3 z(y)/(1+z(y)+\epsilon y).
$$
For $t=y-R\ge t_0$, compare with $z=1+\gamma(t-t_0)$: on that line the right side is bounded below independently of small $\gamma$ once $\epsilon\le\gamma$ and $\epsilon R=o(1)$. A first downward crossing is impossible. This proves (5).

In particular $|f|+|f'|\le C e^{-c_4(y-R)^2}$. For any fixed $D$, the error in replacing $f(R+t),f'(R+t)$ by $G,G'$ on $|t|\le\sqrt{D\log k}$ is smaller than every inverse power of $k$. The initial error at $R$ is $O(a^2 k^2)$ by the energy bound and $U'(A)>0$. On this window the derivative of $f\log f$ between the two profiles costs $O_D(1+\log k)$ by (2), and the forcing $\epsilon y f'$ costs $O(\epsilon k)$. Gronwall loses at most $\exp(O_D((1+\log k)^{3/2}))$, harmless by §6. Outside the window Gaussian bounds make any fixed polynomially weighted error as small a power of $k^{-1}$ as desired by increasing $D$.

Consequently, with $J=\int_{\mathbb R}G'^2=e\sqrt{2\pi}/4$,
$$
        \int_0^\infty y f'^2\,dy=RJ+O(k^{-5}),\qquad
        \int_0^\infty e^{-\epsilon y^2/2}f'^2\,dy=J+O(k^{-5}).   \tag{6}
$$
The first centered Gaussian moment vanishes. The extra weight in the second integral changes it by $O(\epsilon k^2)$.

\newpage

## 8. The center of the peak to order $1/k$

We claim
$$
                 R=2k+\frac{\log 2}{k}+o(1/k).                    \tag{7}
$$
On the increasing side the zero-energy clock would have $-2z'=1$. The only extra time at the requested precision comes from the turn at the starting point.

Fix $B>1$. Up to $f=a e^B$, use $s=ky$ and $F_k(s)=f(s/k)/a$, with initial data $1,0$. It satisfies
$$
       F_k''=\frac{\epsilon s}{k^2} F_k'
                 +F_k\left(1-\frac{1/2+\log F_k}{k^2}\right).
$$
Thus it converges on compact intervals to $\cosh s$. The time to reach $a e^B$ is $k^{-1}(\operatorname{arcosh}(e^B)+o(1))$ instead of $2(k-\sqrt{k^2-B})=B/k+O_B(k^{-3})$.

Between $a e^B$ and $1/2$, divide (2) and the energy lower bound of §6 into the integration element $df$. In $v=\log(f/a)$ the extra time is nonnegative and bounded above by
$$
 \int_B^{k^2-\log(2A)}
       \frac{1}{\sqrt{k^2-v}}
       \left[\left(1-\frac{k^2 e^{-2v}}{k^2-v}\right)^{-1/2}-1\right]dv .
$$
Up to $k^2/2$ this is at most $C e^{-2B}/k$ since the ratio is at most $2e^{-2v}$. The rest is $O(k^4 e^{-k^2})$ by the positive lower bound on $k^2-v$.

From $1/2$ to the peak the time differs from the zero-energy value $2\sqrt{\log(2A)}$ by $o(1/k)$ by §7 and transversality at $1/2$. Combining these estimates and then sending $B\to\infty$ proves (7), as $\operatorname{arcosh}(e^B)-B\to\log 2$.

Take logarithms in (3), using $a=Ae^{-k^2}$ and (6)–(7). Then
$$
      2k^2=L+\log k-\tfrac12\log(2\pi)+o(1),\qquad
      R^2=2L+\log L+\log(4/\pi)+o(1).                              \tag{8}
$$
Here the extra $4\log 2$ in $R^2$ from the turn matters.

\newpage

## 9. Correcting the odd mode at zero

On $[0,\infty)$ the Neumann eigenvalues of (4) at each fixed index tend to $0,1,2,\ldots$. Indeed translate $y=R+t$. The left endpoint goes to $-\infty$, and $Q(R+t)\to t^2/4-1/2$ locally uniformly with a common confining lower bound $c_1t^2-C_1$ by (5). Cut-off oscillator eigenfunctions give the upper bounds by min-max. For the lower bounds, any fixed finite family of normalized low eigenfunctions has bounded derivative norms and second moments. Local compactness, followed by the uniform second-moment tail bound, gives orthonormal limits on the full line along a subsequence; extension by zero for this $L^2$ assertion needs no derivative bound at the receding endpoint. Testing on compact supports gives eigenfunctions of the limiting oscillator, whose simple spectrum is the nonnegative integers. This proves the assertion.

Let $\lambda_D=1-\epsilon$, and put
$$
     h=e^{-\epsilon y^2/4} f',\qquad
     d_0=h'(0)=a(k^2-1/2),\qquad
     g=(d_0/k)e^{-ky}.
$$
Then $Hh=\lambda_D h$, $h(0)=0$, whereas $v=h+g$ satisfies $v'(0)=0$. It belongs to the Neumann operator domain. By (6), $\|v\|^2=J+O(k^{-5})$, since $\|g\|=d_0/(\sqrt2\, k^{3/2})$. We have
$$
   \|(H-\lambda_D)v\|^2
       =\|(Q-\lambda_D-k^2)g\|^2=O(d_0^2/k^3).
$$
Indeed at $y=s/k$ the multiplier equals
$$
       -\tfrac32 -\log F_k(s)+\epsilon/2+\epsilon^2 s^2/(4k^2),
$$
bounded by $C(1+s+s^2)$ throughout by $|z(s/k)-k|\le s/(2k)$. The exponential factor in $g$ is $e^{-s}$.


Thus the Rayleigh quotient of $v$ differs from $\lambda_{\mathrm{ev},1}$ by $O(d_0^2/k^3)=O(\epsilon/k^2)$ by (3), (6). Explicitly, on every other spectral subspace $|\lambda-\lambda_{\mathrm{ev},1}|\le C|\lambda-\lambda_D|^2$ by the gap just proved. Integrate against the spectral measure of $v/\|v\|$. A bound merely linear in the residual norm would be insufficient.

\newpage

## 10. The constant in the thermal exponent

The Dirichlet mode $h$ belongs to the Neumann **form** domain. Its diagonal contribution to the form shifted by $\lambda_D$ vanishes. By integration by parts the mixed contribution before doubling is $-h'(0)g(0)=-d_0^2/k$. For the last term,
$$
 \begin{aligned}
 \int_0^\infty \left[g'^2+(Q-\lambda_D)g^2\right]dy
   &=\frac{d_0^2}{k}
         +\frac{d_0^2}{k^3}\int_0^\infty e^{-2s}
                         (Q(s/k)-\lambda_D-k^2)\,ds\\
   &=\frac{d_0^2}{k}\left(1-\frac{C_0+o(1)}{k^2}\right),\\
 C_0&=\int_0^\infty e^{-2s}(3/2+\log\cosh s)\,ds
        =\frac{1+\log2}{2}.
 \end{aligned}
$$
The limit follows by §8 and the domination of §9. For the integral use $\log\cosh s=s-\log2+\log(1+e^{-2s})$ and substitute $v=e^{-2s}$ in the last term.

Adding the three terms and applying §9 gives
$$
   \lambda_D-\lambda_{\mathrm{ev},1}
       =\frac{d_0^2}{kJ}\left(1+\frac{C_0+o(1)}{k^2}\right)+o(\epsilon).
$$
Since $d_0^2=a^2 k^4(1-1/k^2+O(k^{-4}))$, (3) and (6) give
$$
 \begin{aligned}
  \frac{\lambda_D-\lambda_{\mathrm{ev},1}}{\epsilon}
      &=2Rk\left(1+\frac{C_0-1+o(1)}{k^2}\right)+o(1)\\
      &=4k^2+2\log2+4(C_0-1)+o(1)\\
      &=R^2-2+o(1).
 \end{aligned}
$$
Finally $1-\lambda_D=\epsilon$, so $\tau/\epsilon=R^2-1+o(1)$. This proves §1 by (8).

The analysis also separates the other levels: the next even eigenvalue tends to two, hence the first nonconstant even perturbation is the only relevant nonconstant even one for all sufficiently small $\epsilon$. This count is within the potential sector. The gradient coupling at the Lifshitz point is not among these perturbations.

\newpage

## 11. A regulator crossover

In §§11–21 use $L=\log(1/\epsilon)$, $d=4/(1-2\epsilon)$. Let the regulator in §2 vary with $0\le\alpha\le1$:
$$
     r_\alpha(s)=(1-\alpha)(1-s)_+ +\alpha\frac{s}{e^s-1}.
$$
The endpoint $\alpha=1$ is the shape $r_W$ at unit amplitude in [1], written in $s=(q/k)^4$. The parameter here is an interpolation, **not** that paper's amplitude. Use the prescriptions of §§1–2, including freezing the wave-function coefficient. Denote the minimum on the positive field axis by $R$; for the optimized threshold this agrees with the previous $R$ since $x=y$ at stationary points.

**Geometric result.** For all sufficiently small $\epsilon$, uniformly in $\alpha$, there is at least one admissible potential. All such potentials satisfy
$$
        R^2=2L+\log L-2\log(1+\alpha L)+O(1).                    \tag{9}
$$
We give a formula with $o(1)$ error as well. Thus the correction for the position has opposite logarithmic signs at the two endpoints even though the leading estimate is the same.

Put $\mu=\mu_{\epsilon,\alpha}$ as in §2, $A(s)=s+r_\alpha(s)\ge1$. Use the functions
$$
 \begin{aligned}
 H(p)&=-F^{-1}(p),\qquad 0<p<F(-1+),\\
 U(p)&=pH(p)+\int\log(A-H(p))\,d\mu,\\
 T(p)&=\exp(-1-U(p)),\qquad p_* = F(0),\qquad p_b=F(1).
 \end{aligned}
$$
Here $H,U$ are new scalar functions, not the operator and mechanical potential of §§3–10. Differentiation gives $U'=H$ and
$$
       0<H'(p)=\left(\int (A-H(p))^{-2}d\mu\right)^{-1}
                  \le p^{-2},\qquad 1-p^{-1}\le H(p)<1 .
$$
The estimates below are uniform, including for parameters depending on $\epsilon$.

\newpage

## 12. Uniform threshold estimates

Writing $\gamma=d/4-1=2\epsilon/(1-2\epsilon)$, the unnormalized density of $\mu$ is
$$
 s^\gamma\left[(1-\alpha){\bf1}_{s<1}+\alpha s^2 e^s/(e^s-1)^2\right] .
$$
The kink has no delta contribution because the regulator is continuous. The normalization is bounded above and away from zero. All fixed positive moments of $A$ and the expectation of $|\log s|$ are uniformly bounded. On $0<s<1$, $A-1=\alpha h(s)$ with $h(s)=s/(1-e^{-s})-1$ comparable to $s$; on $s\ge1$ it is $(1-\alpha)(s-1)+\alpha h(s)$. Thus
$$
    F(-1+)\ge C/\epsilon,\qquad
    \mathbb E_\mu(A-1)\le C'\alpha .
$$
The first bound follows already by integration on $(0,1)$ and includes infinity at $\alpha=0$. Both $p_b$ and $p_*-p_b$ are bounded below by positive constants.

As $p\downarrow0$, with $B(p)=-H(p)$, one has
$$
     B(p)=1/p+O(1),\quad U(p)=-1-\log p+O(p),
     \quad T(p)=p(1+O(p)),\quad T'(p)=B(p)T(p)=1+O(p).
$$
Use $1/(B+\mathbb E_\mu A)\le F(B)\le1/(B+1)$ for $B>0$, then $\log(1+A/B)\le A/B$. On $(0,p_b]$, $B$ is comparable to $1/p$, and $T'$ is bounded above and away from zero. These statements on compact subintervals follow from $B\ge1$ and the uniform integral bounds.

For large $P<F(-1+)$ we have the exact variational expression
$$
   U(P)-P=\max_{\beta>0}\left[\int\log(A-1+\beta)d\mu-\beta P\right]
             =\log(\alpha+1/P)+O(1).                            \tag{10}
$$
Strict concavity gives the maximizer $\beta=1-H(P)\le1/P$. Jensen at the maximizer gives the upper estimate. For the lower use $\beta=1/P$, $A-1\ge c\alpha s$ and the log moment. The mass near a flat minimum in the optimized regulator is why the two limits need not agree beyond leading order.

\newpage

## 13. Shooting in the threshold variable

Set $p=u-\epsilon xu'$, $q=-u'$, $a_1=1-\epsilon$. Start at $p(0)=P\in(p_*,F(-1+))$, $q(0)=0$. The system and reconstruction are
$$
 q'=H(p),\qquad p'=-a_1q+\epsilon xH(p),\qquad
 u=p-\epsilon xq .                                                \tag{11}
$$
While $p>p_*$ the function $p$ decreases, since $q\ge xH(p)$ as long as it is decreasing and hence $-p'\ge(1-2\epsilon)q$. This starts at zero by $p''(0)<0$. The crossing of $p_*$ occurs in finite time $x_*$ as $q$ has increased to a positive value. Write $q_*=q(x_*)$. By integrating $q\,dq$ in $p$,
$$
 \frac{2[U(P)-U(p)]}{1-\epsilon}
     \le q^2 \le\frac{2[U(P)-U(p)]}{1-2\epsilon}
                     \qquad(p_*\le p\le P).                       \tag{12}
$$
For $P\to\infty$, $q_*\asymp\sqrt P$ and $x_*\asymp\sqrt P$. For the latter use $q\le x$, and for the upper bound $H(p)\ge1/2$ from $P$ to $P/2$, followed by $-p'\ge c\sqrt P$.

After crossing $p_*$ and until a turn of $p$, $q$ decreases and is a valid independent variable. Then
$$
 \frac{dx}{dq}=-\frac1{B(p)},\qquad
 \frac{dp}{dq}=\epsilon x+\frac{a_1 q}{B(p)},\qquad
 \frac{d}{dq}\left(T(p)e^{-a_1 q^2/2}\right)
                   =\epsilon x T'(p)e^{-a_1 q^2/2}.             \tag{13}
$$
For large $P$ the solution reaches $p_b$ at $x_b=x_*+O(P^{-1/2})$, with $q_b=q(x_b)=q_*+O(P^{-1/2})$. Indeed $|q'|\le1$ between those crossings and $-p'\ge a_1q$.

A turn while $0<p<p_*$ requires $q<0$ and is transverse since at it $p''=-(1-2\epsilon)H(p)>0$. It is incompatible with admissibility. After the turn $p$ must increase to $p_*$, as $p''>0$ there while $p'>0$. Then $q$ is still negative and, if it stays negative, $p$ keeps increasing and $q'=H(p)$ becomes bounded below by a positive number. Either the solution ends or $q$ acquires an additional zero.

\newpage

## 14. Selection of a global trajectory

The two open shooting events after crossing $p_*$ are a turn at $p>0$ and arrival at $p=0$ at finite $q$ without a turn. The latter is transverse in (13) with $dp/dq=\epsilon x>0$ at the endpoint. In fact $1/B$ extends $C^1$ there: write $p=\int v/(1+vA)d\mu$ with $v=1/B$ and invert near zero. Thus both events persist under small changes of $P$.

If neither occurs, the solution continues down to $q=-\infty$ with $p$ decreasing to zero. Indeed at finite $q$ below $q_*$ the first equation in (13) precludes escape in $x$ after any fixed decrease in $p$. A positive limiting $p$ at $q=-\infty$ is impossible, since $q'$ would then stay between two negative constants, $x\to\infty$, and (11) would force $p'$ eventually positive (use $q/x\to H(p_{\rm lim})$). Also $x$ must tend to infinity: if it stayed bounded, then $-q=u'$ would diverge at finite positive $x$ whereas $p=u-\epsilon xu'>0$ bounds $u'/u$ from above once $q<0$. This would bound $u$ and $u'$ there. The resulting trajectory is admissible since $q$ has exactly one positive-axis zero, and $u'=-q\to\infty$. Reflection gives the even solution. Conversely every admissible solution avoids both events.

For $P=p_*+\delta$ with a sufficiently small fixed $\delta>0$, the turn occurs for small $\epsilon$. At $\epsilon=0$ the orbit is periodic by the conserved energy $U(p)+q^2/2$, with a nondegenerate minimum of $U$ at $p_*$. This argument is uniform in $\alpha$ by compactness: the threshold functions and derivatives converge on compact ranges of $t>-1$ by dominated convergence along any sequence $\epsilon\to0,\ \alpha\to\alpha_0$. The same reasoning implies $P\to\infty$ on admissible solutions. For an interior bounded limit use the same periodic orbit argument ($U$ diverges at zero and $F(-1+)=\infty$ at $\epsilon=0$). For $P-p_*\to0$, divide $(p-p_*,q)$ by $P-p_*$ and use convergence to the harmonic linearization of (11) on bounded intervals.

For $P=3L$, in the allowed range by §12, a solution reaching $q=0$ without earlier arrival at $p=0$ would satisfy by (13)
$$
           T(p_b)e^{-a_1 q_b^2/2}
               \ge \epsilon\int_0^1 x T'(p)e^{-a_1 q^2/2}\,dq
               \ge c\epsilon\sqrt P .
$$
But (10), (12) and §13 bound the left side by $\exp(-3L+O(\log L))$. No turn can precede $q=0$. Thus the other open event occurs, proving existence by connectedness.

\newpage

## 15. Matching the potential height

For every admissible trajectory, the argument with $q\in[0,1]$ in §14 gives $P=O(L)$, since the left side there is at most $\exp(-cP)$. In particular $\epsilon P=o(1)$. We record two estimates:
$$
 \frac{a_1 q_b^2}{2}=U(P)-U(p_b)+o(1),\qquad
                 R=x_*+O(P^{-1/2}).                             \tag{14}
$$
The first follows from (12) and $(U(p)+a_1q^2/2)'=\epsilon x H^2$ integrated from $x_*$ to $x_b$. For the second, (13) implies on $0\le q\le q_b$,
$$
         p(q)\le C\exp[-a_1(q_b^2-q^2)/2].
$$
Here $T$ is comparable to $p$ on $(0,p_b]$. Integrating $1/B\le C p$ gives $R-x_b=O(1/q_b)$.

For $-1\le q\le0$ one has $x(q)\le R+1$ as $B\ge1$. For $q<-1$, monotonicity $dp/dq>0$ implies $1/B\le\epsilon x/(a_1|q|)$, so $x(q)\le(R+1)|q|^{\epsilon/a_1}$. Therefore the integrated identity from (13) gives
$$
  T(p_b)e^{-a_1 q_b^2/2}
   =\epsilon\int_{-\infty}^{q_b} x(q) T'(p(q)) e^{-a_1q^2/2}\,dq
   =\epsilon R(\sqrt{2\pi}+o(1)).
$$
Indeed $x(q)/R\to1$ and $p(q)\to0$ for fixed $q$ by the preceding bounds and monotonicity. A fixed polynomial times a Gaussian dominates after division by $\epsilon R$. By (14) the left side is $\exp(-1-U(P)+o(1))$. Thus
$$
                     U(P)=L-\log R-1-\tfrac12\log(2\pi)+o(1).    \tag{15}
$$


Since $R\asymp\sqrt P$, (10) and (15) imply $P=L+O(\log L)$. This also shows that the central amplitude lies far from the upper endpoint of the domain of $F^{-1}$ at all smooth weights, even though its image under $-H$ may be extremely close to $-1$.

\newpage

## 16. Turning the height into a field distance

First,
$$
                 \sqrt{2P}(R-x_*)=p_*+o(1).
$$
For fixed small $\delta>0$, follow from $p_*$ down to $\delta$. Here $|H|$ is bounded in terms of $\delta$, so $q/\sqrt{2P}\to1$ and $-p'/\sqrt{2P}\to1$ uniformly by (11)–(12) and (14). For the remaining time to $q=0$, repeat the bound of §15 starting at $p=\delta$. This costs at most $C\delta/\sqrt P$ since $T(\delta)\le C\delta$. Then send $\delta\downarrow0$.

Let $\beta(p)=1-H(p)$, and
$$
             I(P)=\int_0^1\frac{\int_{Pt}^P \beta(p)\,dp}{(1-t)^{3/2}}\,dt .
$$
Here $0\le I(P)\le4\log2$ by $\beta(p)\le1/p$. The time taken to reach $p_*$, by (11)–(12), is
$$
 \begin{aligned}
 x_*&=(1+O(\epsilon))
      \int_{p_*}^P\frac{dp}{\sqrt{2(U(P)-U(p))}}\\
    &=\sqrt{2P}-\frac{p_*}{\sqrt{2P}}
        +\frac{I(P)}{2\sqrt{2P}}+o(P^{-1/2}).
 \end{aligned}
$$
For detail write $U(P)-U(p)=P-p-\int_p^P\beta$. The integral divided by $P-p$ is $O(\log P/P)$ uniformly from $p_*$ to $P$ by splitting at $P/2$. The squared relative error in the binomial expansion is negligible and the linear term gives the integral displayed, using $p=Pt$. Extending its lower endpoint to zero costs $o(1)$ in $I(P)$ by the integrable logarithmic bound.

Consequently $R^2=2P+I(P)+o(1)$. Combining with (15) gives the more precise result
$$
  R^2=2L-\log L-\log(4\pi)-2-2[U(L)-L]+I(L)+o(1).                \tag{16}
$$
Indeed $[U(P)-P]-[U(L)-L]=O(|\log(P/L)|)$; the same replacement in $I$ follows by dominated convergence since the two inner integrals differ by at most $2|\log(P/L)|$ at fixed $t$. Equation (10) proves (9).

\newpage

## 17. The thermal crossover with a fixed kinetic term

For the entire interpolation of §11, the thermal exponent of §2 satisfies
$$
 \frac{\tau}{\epsilon}
   = R^2+1-2R^2\beta(P)
       +R\int_0^{x_a}(R-t)^2 H'(p(t))\,dt+o(1),                 \tag{17}
$$
where $p_a=R^{-6}$ and $x_a$ denotes the first crossing of $p_a$. Both correction terms after $+1$ are bounded uniformly. In particular
$$
        \frac{\tau}{\epsilon}
          =2L+\log L-2\log(1+\alpha L)+O(1).
$$
For **fixed** $\alpha>0$, (17) will give $R^2+1+o(1)$ instead of the $R^2-1+o(1)$ in §10. We give a direct proof in the original variable without a Legendre equivalence assumption.

Here $w=H'(p)$. Write $q_a=q(x_a)$. From $q_b$ to $q_a$ the value of $q^2$ drops by at most $O(\log R)$ by the bound on $p(q)$ in §15 applied at $q_a$ (the crossing precedes $q=0$ by that same bound there). Thus $q_a/R\to1$, $q_a^2=2L+O(\log L)$. Applying the bound again with $p_a$ as the starting threshold gives $R-x_a=O(p_a/R)$. On $0\le t\le x_a$ one has
$$
 p(t)\ge cR(R-t),\qquad
  \int_0^{x_a} w\,dt=O(1/(Rp_a)),\qquad
 \chi=1+O(\epsilon/p_a).                                         \tag{18}
$$
Indeed on the part with $p\ge P/2$ the first inequality follows from $P\asymp R^2$. Thereafter $q\ge cR$ by (12) and the bounds on $q_a$, so $-p'\ge cR$ there. Use $w\le1/p^2$ and integrate in $p$ on that last part, and use the definition of $\chi$.


The same argument as in §15 with $q_a$ in place of $q_b$ gives
$$
     T(p_a)e^{-a_1 q_a^2/2}
        =\epsilon R\sqrt{2\pi}\,(1+O(R^{-5})).                  \tag{19}
$$
Indeed $p\le p_a$ on this part, so $T'=1+O(p_a)$. Also $|x(q)-R|\le C p_a |q|$ there by $1/B\le C p_a$. The Gaussian tail past $q_a$ and the change from $a_1$ to one are smaller than any power of $R^{-1}$.

\newpage

## 18. The spectrum on the descending branch of $q$

On $x\ge x_a$ use $q$ as independent variable in $(-\infty,q_a]$. Define
$$
       m(q)=\chi(x)B(p),\qquad D(q)=w/B(p)^2 .
$$
The squared norm and energy there become $\int mD |v|^2dq$ and $\int m |v_q|^2dq$. By (13),
$$
       (\log m)'=-a_1 q D(q),\qquad 1\le D=1+O(p_a).
$$
Indeed $B'=-w$ as a function of $p$, and $D^{-1}=\int(1+A/B)^{-2}d\mu=1+O(1/B)$. By (18)–(19),
$$
 m(0)=\frac{1+O(R^{-4})}{\epsilon R\sqrt{2\pi}},\qquad
 \int_0^\infty \chi w q(x)^2\,dx=\frac{1+O(R^{-4})}{\epsilon R}.   \tag{20}
$$
For the first identity use $m(q_a)=p_a^{-1}(1+O(p_a))$, integrate the log derivative and note $q_a^2p_a=O(R^{-4})$. For the second, $m(q)/m(0)$ lies between the two Gaussians of precisions $a_1$ and $a_1(1+C p_a)$. The part $x<x_a$ costs only a polynomial in $R$ by (18).

The Neumann levels converge again to $0,1,2,\ldots$. We detail why no bounded-energy states are lost. On the $q$ interval,
$$
    \int q^2 mD |v|^2dq \le C\int m(D|v|^2+|v_q|^2)dq .
$$
Integrate $-q m' |v|^2$ by parts, dropping the nonpositive endpoint term at $q_a>0$, and absorb the mixed term by Cauchy–Schwarz. Start on compactly supported tests and pass by closure. This gives compactness in the tail. At fixed parameters the remaining finite intervals have positive smooth bounded weights, so the full form has compact embedding. Constants and the function $q$ itself belong to the form domain by Gaussian decay and cutoff in $q$.

For normalized states of bounded energy, $|v(x_a)|^2=O(p_a)$ by the unit-interval Sobolev bound on $[q_a-1,q_a]$, where $m\ge m(q_a)$. On $[0,x_a]$, $|v(x)-v(x_a)|^2\le C(x_a-x)$ by (18) and the energy bound. Thus
$$
 \int_0^{x_a}w\chi|v|^2dx
      \le C/R+C\int_0^{x_a}(x_a-x)w\,dx=o(1).
$$
The integral is $O(\log R/R^2)$ using $w\le C/[p_a+R(x_a-x)]^2$ from §17.

\newpage

## 19. A test function for the Neumann condition

Rescale $v$ on the $q$ interval by multiplying by $\sqrt{m(0)}$. On compacts the measures for norm and energy after rescaling converge uniformly in density to $e^{-q^2/2}dq$. The estimates in §18 give tightness and local compactness, so the min-max and weak eigenfunction argument of §9 applies, now with limiting operator $-\partial_q^2+q\partial_q$ on the Gaussian space. Upper bounds use tests compact in $q$, extended by zero through the remaining region. Thus in particular there is only one Neumann eigenvalue near one.

The exact Dirichlet mode is $q=-u'$ with eigenvalue $a_1$, by differentiating the fixed point equation. Write $h=H(P)=q'(0)$. Correct the derivative at zero by solving on $[0,x_a]$
$$
       -(\chi g')'=a_1 w\chi g,\qquad g'(0)=-h,\quad g(x_a)=0 .
$$
Its integral equation is
$$
 g(x)=h\int_x^{x_a}\frac{ds}{\chi(s)}
     +a_1\int_x^{x_a}\frac{ds}{\chi(s)}
                         \int_0^s w(t)\chi(t)g(t)\,dt .
$$
In the norm $\sup |g(x)|/(x_a-x)$ the integral operator has norm $O(\log R/R^2)$ by §18. Thus $g$ exists uniquely, $g'=O(1)$, and a single iteration gives
$$
          g(0)=h\left[R+\int_0^{x_a}(R-t)^2w(t)\,dt\right]+o(1/R). \tag{21}
$$
Indeed the second iteration error costs $O(R(\log R/R^2)^2)$. Replacing $\chi$ and $a_1$ by one costs less than every inverse power. Replacing $x_a$ by $R$ in the factors uses $R-x_a=O(p_a/R)$ and the last integral bound of §18, or $\int w=O(1/(Rp_a))$ for the squared difference.

Extend $g$ past $x_a$ for a distance $\ell=c_2p_a/R$ with a small fixed $c_2>0$ by the cubic Hermite interpolant from value zero and its current derivative to value and derivative zero; then set $g=0$. Here $p\asymp p_a$, $w\asymp p_a^{-2}$, $\chi\asymp1$: by (13), $|p'|\le C R$ while $p\ge p_a/2$ and $|q|\le 2R$, and $|q'|\le C/p_a$. Take $c_2$ small enough for both bounds to persist by continuity. The extension satisfies $|g|\le C\ell$, $|g'|\le C$, $|g''|\le C/\ell$.

\newpage

## 20. Computing the shift

The sum $v=q+g$ satisfies the Neumann condition and is in the operator domain: it belongs to the form domain and the differential expression is in the weighted space with continuous flux across the joins. For the operator $\mathcal A=-(w\chi)^{-1}\partial_x(\chi\partial_x)$, the residual $(\mathcal A-a_1)v$ is supported on the extension. Its squared norm there is
$$
 O\left(\frac{\ell}{p_a^2}
        \left[\frac{p_a^2}{\ell}+\epsilon R+\ell\right]^2\right)
                      =O(p_a R).
$$
By (20), $\|v\|^2=(1+O(R^{-4}))/(\epsilon R)$ since $\|g\|$ costs only a polynomial in $R$. Thus the residual squared divided by the norm squared is $o(\epsilon)$. By §§18–19 and the spectral bound of §9, the Rayleigh quotient gives the desired eigenvalue up to $o(\epsilon)$.

In the form shifted by $a_1$ the diagonal for $q$ is zero; the mixed term before doubling is $-h g(0)$. Integration by parts gives $h g(0)$ for $g$ on the inner interval; the extension costs $O(\ell+\ell^3/p_a^2)=o(1/R)$. Therefore
$$
             \frac{\tau}{\epsilon}=1+R h g(0)+o(1).
$$
Use (21), $1-h=\beta(P)\le1/P$, and
$$
              R\int_0^{x_a}(R-t)^2w(t)\,dt=O(1)
$$
by (18) to get (17). For fixed $\alpha>0$ the limiting distribution of $A$ has no atom at 1. Thus as $p\to\infty$ within its domain, $\beta(p)p\to0$ and $p^2 H'(p)\to0$ along our limit.


Indeed $\beta p$ is the expectation of $\beta/(A-1+\beta)$, giving the first limit by domination. For the second, on $A>1+\delta$ the contribution to $p$ is at most $1/\delta$. On its complement Cauchy–Schwarz bounds the contribution by $\sqrt{\mu\{A\le1+\delta\}/H'(p)}$. Divide by $p$ and send $\delta\downarrow0$ after the limit. Now apply dominated convergence to the bounded integral above in $t/R$, using (18). This proves $\tau/\epsilon=R^2+1+o(1)$ at every fixed positive smoothing weight.

\newpage

## 21. Endpoint checks

For the optimized endpoint, $H=1-1/p$, $U=p-1-\log p$, $I=4\log2$. Hence (16) gives exactly (8) up to $o(1)$. In (17), $R^2\beta(P)\to 2$. At fixed $0\le z<1$, $p(Rz)/P\to1-z^2$: by (18) $p$ is uniformly large up to there, so $H=1+o(1)$, $q(t)=t+o(R)$ and $p(Rz)=P-R^2 z^2/2+o(P)$ by (11). The integral in (17) therefore has limit
$$
                4\int_0^1\frac{(1-z)^2}{(1-z^2)^2}\,dz=2 .
$$
Use (18) for domination as before. This recovers $\tau/\epsilon=R^2-1+o(1)$ by a different spectral argument.


For each fixed $\alpha>0$, $I(L)\to0$ by the $\beta(p)p$ estimate and domination. Also
$$
       U(L)-L\to\int\log(A-1)\,d\mu_{0,\alpha}
$$
by (10), using $\beta(L)L\to0$, $A-1\ge c\alpha s$ and dominated convergence. Equations (16)–(17) now give
$$
 \frac{\tau}{\epsilon}
   =2L-\log L-\log(4\pi)-1
              -2\int\log(A-1)\,d\mu_{0,\alpha}+o(1).
$$
The $\log L$ coefficient changes when the cutoff becomes flat. This does not contradict exact regulator independence: the calculations concern a flow after truncation. They use neither a nonzero anomalous dimension nor the extra relevant direction from the quadratic gradient term in [1].

The comparison also points to a different issue. Even for the same rational threshold shape at a fixed point, one may keep the kinetic coefficient fixed **during** the stability calculation or allow the anomalous dimension to respond. The next sections distinguish these by retaining the normalization condition at a moving minimum.

\newpage

## 22. A running kinetic coefficient: the ordinary scalar LPA prime

We now change models. Use the ordinary scalar LPA prime with an optimized Theta regulator of unit amplitude, not a four-derivative flow. Denote its spatial dimension by $D$ and anomalous dimension by $\eta$. In [5, (9), (12), (B1)] the dimensionless potential $U$ in field $\phi$ obeys
$$
 \begin{aligned}
  \partial_{\log k} U&=-D U+\tfrac12(D-2+\eta)\phi U'
              +\frac{D C(\eta)}{1+U''},\\
  C(\eta)&=\frac{4v_D}{D^2}(1-\eta/(D+2)),\qquad
      v_D^{-1}=2^{D+1}\pi^{D/2}\Gamma(D/2),\\
  \eta&=\frac{4v_D}{D}
          \left[\frac{U'''(\phi_m)}{(1+U''(\phi_m))^2}\right]^2 ,
 \end{aligned}
$$
where $\phi_m$ is the positive minimum. Set $\epsilon=(D-2+\eta)/(2D)$. The parameter of [5, (15)] is $\epsilon/(1-2\epsilon)$. At a fixed point put $U=C(\eta)u(x)$, $x=\phi/\sqrt{C(\eta)}$. We recover §1 with the optimized threshold and
$$
  \eta=\frac{D(D+2)}{D+2-\eta}\,[\epsilon R u''(R)]^2,
  \qquad \eta=2-D+2D\epsilon .                                    \tag{22}
$$
Indeed $p=1/(1+u'')=u-\epsilon xu'$ has $p'(R)=-\epsilon R u''(R)$.

For each profile of §3 at sufficiently small $\epsilon$, the equations have a unique $D$ near
$$
                   D_0=\frac{2(\pi-1)}{\pi+1}.
$$
To see this, reuse $X,\rho$ of §5, and let $b_0=\epsilon R$, $J_0=\sqrt{\pi/2}$. Then
$$
 p_R:=p(R)=X'(R),\qquad
 \frac{p_R}{b_0}=\int_0^\infty
        \frac{\rho(R+t)}{\rho(R)}\frac{X(R+t)}R\,dt\longrightarrow J_0. \tag{23}
$$
On the decreasing side $R\le X(R+t)\le R+t$ and §7 supplies Gaussian domination. Thus $\epsilon R u''(R)=b_0(1-p_R)/p_R\to1/J_0$. Substituting in (22) gives $2-D=(D+2)/\pi$ in the limit, a simple root, proving the assertion by continuity and the implicit function theorem in the scalar parameters. This endpoint is the prediction of [5, (50)].

\newpage

## 23. An eigenvalue with the feedback included

Keep the change of units at the fixed point **fixed** during perturbation. Let $v(x)$ and $j$ be perturbations of $u$ and $\eta$ proportional to $k^{-D\tau}$. Write
$$
   \lambda=1-\tau,\quad \sigma=1/(2D),\quad B=D+2-\eta,\qquad
   S(x)=\sigma x u'-p/B.
$$
Linearizing the flow gives
$$
    (\mathcal A-\lambda)v=-jS,\qquad
      \mathcal A v=-p^2 v''+\epsilon x v'.                         \tag{24}
$$
Use the even domain of §2. In the linearized normalization the minimum moves by $-v'(R)/u''(R)$:
$$
 \frac{j}{2\eta}p'(R)
       =(-p^2v'')'(R)-p''(R)v'(R)/u''(R).
$$
One cannot differentiate the second equality of (22) here; it labels the family of fixed points, not its off-shell perturbations.

Use $\widehat v(y)=v(X(y))$, $h(y)=V'(y)=u'(X(y))=y-X(y)$, $h'(R)=1-p_R$. In this variable (24) uses $\mathcal D$ of §5, and the normalization is
$$
 0=(\epsilon-\tau)\widehat v'(R)
     +\frac{b_0\lambda}{p_R}\widehat v(R)
     +j R\left[\epsilon\left(\frac{1-p_R}{2\eta}+\frac{p_R}{B}\right)
                                       -\sigma(1-p_R)\right].     \tag{25}
$$
Indeed substitute $-p^2v''=\lambda v-\epsilon x v'-jS$ in the moving-minimum derivative, using $p''(R)=(1-2\epsilon)u''(R)-b_0 u'''(R)$ and $u'''(R)/u''(R)=b_0/p_R^2$. The $v'(R)$ terms with coefficient $b_0^2/p_R^2$ cancel. Then multiply by $p_R$.

**Claim for review.** There is exactly one eigenvalue in $|\tau|\le C b_0$ for each sufficiently large **fixed** $C$ and all sufficiently small $\epsilon$. It is real and
$$
               \frac{\tau}{\epsilon R}\longrightarrow
                    \frac{2(J_0-1/J_0)}{\log 2}.                  \tag{26}
$$
This identifies a soft even mode. We do not infer global spectral ordering for the non-self-adjoint feedback problem from the self-adjoint calculation.

\newpage

## 24. Global projection and exterior response

For this proof divide $\rho$ by $\rho(R)$, and shift to $t=y-R$. Write $S$ also for its pullback. On the full interval $t\ge-R$ let $P_1$ be the spectral projection of $\mathcal D$ for the second Neumann level $1-\tau_0$ at the left endpoint. By §10, $\tau_0\sim\epsilon R^2\gg b_0$. Work uniformly on $|\tau|\le C b_0$. No frozen eigenvalue lies there. Thus every nonzero solution of (24) has $j\ne0$, and we can set
$$
             j=(\tau_0-\tau)/(\sigma R).
$$
Inverting (24) gives $\widehat v=P_1[S/(\sigma R)]+o(1)$ in the weighted norm and locally in $C^1$ around $t=0$. Indeed the resolvent on the complement is bounded by §9 and $\|S\|=O(R)$; the differential equation gives the local derivative bound by interior regularity. Also $S/(\sigma R)$ tends locally to $t$ and has uniformly small weighted tails. For this use §7, $h=-f'/(cf)$, $X=y-h$ and $X'=1-h'$, bounded by polynomials in $1+|t|$ uniformly on this interval by (1)–(2) and (5). After conjugation the limiting profile is $t e^{-t^2/4}$, the first excited oscillator eigenfunction. The compactness argument of §9 therefore gives
$$
          a=\widehat v'(R)/h'(R)=1+o(1),\qquad
          E=(\tau-\epsilon)a+j\sigma R\sim\tau_0 .
$$
Here and below primes of functions of $y$ evaluated at $R$ mean derivatives at $t=0$.


Restrict now to $t\ge0$. Let $\mathcal N$ be the Neumann realization of $\mathcal D$ on this exterior interval. Its first three eigenvalues tend to $0,2,4$ by §9's argument on this fixed half-line. In particular its resolvent at $\lambda$ is uniformly bounded, also into $C^1$ on compact intervals. Set
$$
    s=S-\sigma R h,\quad
    C_\epsilon(\tau)=-[(\mathcal N-1+\tau)^{-1}h](0),\quad
    J_\epsilon(\tau)=-[(\mathcal N-1+\tau)^{-1}s](0).
$$
Since $\widehat v-a h$ has Neumann data there and $\mathcal D h=(1-\epsilon)h$, we get the exact identity
$$
           \widehat v(R)= E C_\epsilon(\tau)+j J_\epsilon(\tau).
$$

\newpage

## 25. The first cancellation at the moving minimum

In this section write $M=\int_0^\infty \rho\,dt$ with $\rho(0)=1$ in the translated variable. On $t\ge0$ we have $X'=O(b_0)$, and on compact subsets
$$
       X'/b_0\longrightarrow I(t)= e^{t^2/2}\int_t^\infty e^{-z^2/2}\,dz .
$$
Indeed by §7's lower bound for $z'$ away from the peak, $(\log\rho)'\le -c_1t$ for large $t$ by (5) (here $z=\sqrt{\log(A/f)}$). Thus the tail integral in §5 divided by the current $\rho$ is bounded by $C(R+t)/(1+t)$ using $X\le R+t$. The local limit follows from §7 and the formula in §5. Consequently $s=\sigma(X-R)h-X'/B$ has norm $O(b_0)$ on the exterior, and $J_\epsilon(\tau)=O(b_0)$. Further,
$$
 \frac{p_R}{b_0}=M+O(\epsilon),\qquad
 \int_0^\infty \rho X'\,dt=b_0(1+o(1)).
$$
For the first relation use (23) and $|X-R|\le Cb_0 t$; for the second, $\int_0^\infty e^{-t^2/2}I(t)dt=1$.

To evaluate $C_\epsilon(\epsilon)$, let $w=-(\mathcal N-1+\epsilon)^{-1}h$. Take the inner product of $(\mathcal N-1+\epsilon)w=-h$ with $h$. Integration by parts uses $w'(0)=h(0)=0$, with the boundary term $-h'(0)w(0)$. These operations can also be made in the weak form, testing first against cutoffs and using finite norm and energy to drop the tail. Thus
$$
 C_\epsilon(\epsilon)=\frac{\int_0^\infty\rho h^2 dt}{1-p_R}.
$$
But $(\log\rho)'=-h+\epsilon(y-2X)$, $h'=1-X'$. Integrating $(\rho h)'$ gives
$$
  \int_0^\infty\rho h^2 dt=M-2b_0+o(b_0).
$$
Here the second $-b_0$ comes from $y-2X=-R+O(t)$ and $\int \rho h\to1$. As $M\to J_0$, this proves
$$
 \frac{b_0(1-\epsilon)}{p_R} C_\epsilon(\epsilon)-(1-p_R)
               =2(J_0-1/J_0)b_0+o(b_0).                       \tag{27}
$$
The two leading terms before subtraction separately tend to one.

\newpage

## 26. The slope and the soft mode

For $\tau$ in a fixed disk about zero of radius less than $1/2$, the functions $C_\epsilon$ converge locally uniformly, with derivatives, to their analog for the Gaussian measure on the positive half-line with $h(t)=t$. Indeed the resolvents there have a common norm bound for small $\epsilon$. Conjugate as in (4), taking account of the Robin term induced by conjugating the Neumann boundary condition: the conjugated derivative at zero is $-b_0/2$ times the value. The corresponding boundary contribution to the form is controlled by the one-dimensional trace bound $|g(0)|^2\le 2\|g\|\|g'\|$ and tends to zero on energy-bounded sets. Thus §9's compactness argument gives both the stated spectral convergence of §24 and convergence of resolvent solutions by testing the equations against compactly supported functions. The limiting solution is unique; local derivative estimates give convergence of the values at zero. Holomorphy and common local bounds give the derivative assertion.

Write $\mathcal N_0=-\partial_t^2+t\partial_t$ with Gaussian Neumann condition. For $\lambda=1-\tau$ near one let $g_\lambda$ solve the homogeneous differential equation with eigenvalue $\lambda$, square integrable at infinity, $g_\lambda'(0)=1$. Then $(g_\lambda-t)/\tau$ has Neumann data and source $-t$. By the parabolic cylinder solution [7],
$$
   C_0(\tau)=\frac{g_\lambda(0)}{\tau}
       =-\frac{\Gamma((\tau-1)/2)}{\sqrt2\,\tau\,\Gamma(\tau/2)}
       =J_0(1+(1-\log2)\tau+O(\tau^2)).
$$
Indeed take $e^{t^2/4}D_\lambda(t)$ divided by its derivative at zero. The linear term follows by gamma duplication and recurrence. Thus the derivative in $\tau$ of $b_0(1-\tau)C_\epsilon(\tau)/p_R$ tends to $-\log2$ at zero.

Insert §24 into (25) and divide by $E$. The resulting analytic function is
$$
 \frac{b_0\lambda C_\epsilon(\tau)}{p_R}-(1-p_R)
  +\frac{j}{E}\left[
    \frac{b_0\lambda J_\epsilon(\tau)}{p_R}
     +b_0\left(\frac{1-p_R}{2\eta}+\frac{p_R}{B}\right)\right].
$$
The last term is $O(b_0/R)$ by §24. By (27) and the slope, at $\tau=b_0 z$ the expression divided by $b_0$ converges uniformly on fixed disks to $2(J_0-1/J_0)-z\log2$. Rouché's theorem gives (26) with uniqueness, and conjugation gives reality. Since (24) is invertible there before the scalar condition, no additional eigenmodes have been discarded.

\newpage

## 27. A check one order beyond the soft limit

A useful diagnostic is
$$
    \frac{\tau}{b_0}=c_*+\frac{c_1}{R}+o(1/R),\qquad
    c_*=\frac{2(J_0-1/J_0)}{\log2},\quad
    c_1=1+\frac{\pi-1}{2\log2}.                                  \tag{28}
$$
We give details since the approach to (26) is slow. Put $K(t)=\int_0^t I(s)\,ds$, $G_0=e^{-t^2/2}$, $A_0=\int_0^\infty G_0 K$. Then §§7, 25 give, on the exterior,
$$
 \begin{aligned}
  M&=J_0+o(R^{-2}),&
  p_R/b_0 &= M+\epsilon A_0+o(\epsilon),\\
  \int\rho X' &= b_0+o(\epsilon),&
  \int\rho h^2 &= M-2b_0+\epsilon J_0+o(\epsilon).
 \end{aligned}
$$
For the second identity use $(X-R)/b_0\to K$ under the integral. For the third use §5 exactly, $\int \rho X'=\epsilon\int t\rho X$. The last follows from the integration by parts of §25, with $\int\rho h=1+O(b_0)$ and $\int\rho th\to J_0$. All moments of the exterior density differ from the Gaussian ones by less than any fixed inverse power by §7. The slope used in §26 also has error $o(1/R)$: after conjugation the potential on the exterior differs from $t^2/4-1/2$ by at most $C b_0(1+t)^2$, since $h=t+O(b_0t)$, $f'/f=-ch$ and $|\log(f(R)/A)|=O(k^2a^2)$. The boundary form error is $O(b_0)$ in the oscillator form norm. The conjugated sources differ by $O(b_0)$ in $L^2$ by integration of these log bounds. The resolvent identity as a map from the dual form space to the form space on a fixed disk as in §26 gives the same $O(b_0)$ for the boundary value, also for its derivative in $\tau$ by Cauchy's formula.


The first two terms of the scalar equation in §26 are therefore
$$
  2(J_0-1/J_0)b_0-\epsilon A_0/J_0
                          -(\tau-\epsilon)\log2+o(\epsilon).
$$
For the last term, $j/E\sim1/(\sigma R)$ and
$$
 J_\epsilon(\tau)/b_0=\int_0^\infty G_0 t(\sigma t K-I/B)\,dt+o(1)
        =\sigma(A_0+J_0/2)-J_0/(2B)+o(1).
$$
Use §25's identity with source $s$, then $\int G_0 t I=J_0/2$ by Fubini. The last term thus adds $\epsilon(A_0/J_0+D_0/(2-D_0))+o(\epsilon)$ since $B\sigma\to1$. The $A_0$ terms cancel, giving (28).

\newpage

## 28. A scalar characteristic function away from the real frozen spectrum

The soft root does **not** account for all modes of (24)–(25). For every fixed integer $n\ge0$, we obtain a conjugate pair with upper member
$$
   \tau_n=2+\frac{-\log(\pi-1)+(2n+1)i\pi+o(1)}{\log R}.           \tag{29}
$$
All statements concern the specified approximation with the minimum moving. These are not assertions of complex exponents in the exact Ising model.

Use $z=\tau-1$ with $\Re z>0$, $p=p(x)$ of §22 and $\mathcal A$ of (24). The real nonnegative self-adjoint operator $\mathcal A$ on the even space has a regular resolvent here. Let
$$
         V_z=(\mathcal A+z)^{-1}p^2,\qquad
         Y_z(y)=V_z(X(y)).
$$
For a perturbation $v$ let $\mathcal M v$ be the variation of $\eta$ given in §23, explicitly
$$
    \mathcal M v=\frac{2\eta}{p'(R)}
       \left[(-p^2 v'')'(R)-p''(R)\frac{v'(R)}{u''(R)}\right].
$$
This functional is only needed on smooth functions. With $G=xu'-u$ the following identities are exact:
$$
     S=G/B,\qquad (\mathcal A-1)G=p^2,\qquad \mathcal M G=4\eta p_R .
$$
Indeed $1-\epsilon=B/(2D)$. For the operator identity use $G'=x u''$ and $p'=-p^2u'''$. For the last, $-p^2G''=p^2-p+xp'$ and the minimum moves by $-R$. These functions and derivatives have at most polynomial growth in $y$ where required, by §§3, 5; equivalently check the domain of $G$ directly after pullback.

By (24), $v=j(V_z-G)/(B\tau)$ with $j\ne0$. Hence the analytic characteristic function is
$$
 \begin{aligned}
   \mathcal F_\epsilon(z)
    &=1+z-\frac{\mathcal M V_z-4\eta p_R}{B}\\
    &=1+z-\frac{2\eta}{B(1-p_R)}
         \left[\frac{(1+z-\epsilon)Y_z'(R)}{b_0}
                       +\frac{z Y_z(R)}{p_R}-p_R\right].        \end{aligned}\tag{30}
$$
Zeros are equivalent to modes. For the second line differentiate $-p^2 V_z''=p^2-z V_z-\epsilon xV_z'$ in $\mathcal M$. Local ODE regularity gives analyticity of the value and derivative evaluations.

\newpage

## 29. Propagation through the low-density region

Take $z$ on compact subsets of $\Re z>0$. Use the shifted density normalization of §24, but write its argument in the original $y$ variable, so $\rho(R)=1$. Let $l$ solve
$$
        (\rho l')'=z\rho l,\qquad l(0)=1,\quad l'(0)=0 .
$$
Define
$$
       g_z(t)=\frac{1}{\Gamma(z)}\int_0^\infty e^{-t v-v^2/2}v^{z-1}dv .
$$
Then, uniformly on compact sets in $t$ in $C^1$,
$$
                   R^{-z}l(R+t)\longrightarrow g_z(-t).         \tag{31}
$$
We prove the amplitude, as local Gaussian convergence would not by itself determine it.

Write $m=(\log\rho)'$. On $y_0\le y\le R-T$ with $y_0$ the crossing $f=2a$ and $T$ a sufficiently large fixed number,
$$
         c_2(R-y)\le m(y)\le C(R-y),\qquad
         \int_{y_0}^{R-T}\frac{|m(y)-(R-y)|}{(R-y)^2}dy=O(1/T).   \tag{32}
$$
Indeed with $Z=\sqrt{\log(A/f)}$, (2), (5) and §6 give $c_3\le-2Z'\le1$ on that range. The energy inequality gives
$$
          0\le 1+2Z'\le \frac{a^2 k^2}{f^2 Z^2}.
$$
Until $y_0$ the clock correction is $O(1/k)$, and thereafter its integral is $O(1/k)$ up to $f=1/2$ by the estimate in §8 (use a fixed starting $B>1$ there and bound the intervening bounded range of $\log(f/a)$ directly). Thus $2Z=R-y+O(1/k)$ throughout by (7). Now $m=-4ZZ'-\epsilon y$, giving (32). On $[0,y_0]$ one has $|m|=O(k)$, $y_0=O(1/k)$, so $l(y_0)=1+O(k^{-2})$, $l'(y_0)=O(1/k)$ by the integrated equation.


On the remaining interval $l$ cannot vanish: integrate its equation against $\bar l$ up to any alleged zero and take real parts. Moreover $|l|$ is nondecreasing, by the same calculation with the boundary term retained. Thus $u=l'/l$ satisfies $|u|\le C/(R-y)$ by integrating $(\rho l')'$ and using (32), since the ratio $\rho(s)/\rho(y)$ for $y_0\le s\le y$ is at most $\exp[-c_2(y-s)(R-y)]$.

\newpage

## 30. Amplitude and source mass

The difference $e=u-z/(R-y)$ satisfies
$$
       e'+m e= z[1-m/(R-y)]-u^2-z/(R-y)^2 .
$$
In the integrating-factor solution, the kernel from $s$ to $y\ge s$ is bounded by $\exp[-c_2(y-s)(R-s)/2]$ for $y\le R-T$. Its integral in $y$ is $O(1/(R-s))$. Thus (32) gives $\int_{y_0}^{R-T}|e|=O(1/T)$, and
$$
          R^{-z} l(R-T)= T^{-z}\exp(O(1/T)).
$$
Together with the derivative bound this gives compactness on every fixed translated interval. Any limit solves $l_0''-t l_0'-z l_0=0$ and has $l_0(-T)\sim T^{-z}$ as $T\to\infty$. This specifies $g_z(-t)$: it has that behavior by its integral and satisfies the equation by parts. An independent solution grows exponentially at the left end by reduction of order (or the Gaussian Wronskian). The argument works along any converging sequence of $z$ in the compact set, proving (31).


Next, by (3), (6)–(7) and §5,
$$
 \rho(0)\sim b_0\sqrt{2\pi}/(2k^2),\quad
 \rho(s/k)/\rho(0)\to\cosh^2 s,\qquad
 \rho(s/k)X'(s/k)\sim b_0\sqrt{2\pi}
$$
for bounded $s\ge0$. For the last relation use the integral in §5, the Gaussian bounds and $X(R+t)/R\to1$ for bounded $t$. Also $l(s/k)\to1$ by the initial estimates. Therefore
$$
       \int_0^R l(y)\rho(y)X'(y)^2\,dy
                        \sim b_0 R\sqrt{2\pi}.                   \tag{33}
$$


To justify integration, $\rho X'\le C b_0$ on $[0,R]$ by the same integral. On $[0,R/2]$ we have $|l|\le C$ by the logarithmic estimates and $\rho(y)/\rho(0)\ge c e^{c k y}$ by (32) past $y_0$ and $y_0=O(1/k)$. On $[R/2,R]$, $|l|\le C R^{\Re z}$ and $\rho(y)/\rho(0)\ge c\exp(c k^2)$ by (32) and compact convergence at the peak. Thus the substitution $s=ky$ gives (33) by $\int_0^\infty\operatorname{sech}^2 s\,ds=1$.

\newpage

## 31. The limiting determinant

Let $r$ be the exterior square-integrable homogeneous solution, normalized by $r(R)=g_z(0)$. It converges in translated $C^1$ on compacts to $g_z(t)$. Indeed impose the boundary value with a smooth compact lift, subtract the Dirichlet resolvent applied to its residual, and use the compactness argument of §26, now with Dirichlet condition. The Dirichlet resolvent at $-z$ is bounded on these compact parameter sets by positivity. In particular $\|r\|_{L^2(\rho;[R,\infty))}=O(1)$. Define the Wronskian $W=l'(R)r(R)-l(R)r'(R)$. Then
$$
      R^{-z}W\to-2g_z(0)g_z'(0)=\sqrt{2\pi}/\Gamma(z).
$$
For the identity, integrate the defining Gaussian powers and use gamma duplication. Green's formula at $R$ gives
$$
        Y_z(R)=
         \frac{r(R)\int_0^R l\rho(X')^2+
                   l(R)\int_R^\infty r\rho(X')^2}{W},
$$
and the derivative uses the same expression with the two outside factors differentiated. The two endpoint terms from differentiation of the limits cancel. The exterior integral is $O(b_0^2)$ by §25. Therefore with $M_z=R^{1-z}$,
$$
 \frac1{b_0}\binom{Y_z(R)}{Y_z'(R)}
    = M_z\left[\Gamma(z)\binom{g_z(0)}{g_z'(0)}+o(1)\right]+O(b_0).
$$
Combining with (30) gives, uniformly on compact subsets of $\Re z>0$,
$$
 \begin{aligned}
   \mathcal F_\epsilon(z)&=1+z-R^{1-z}[K(z)+o(1)]+O(b_0),\\
     K(z)&=\frac{2}{\pi-1}\Gamma(z)
             \left[(1+z)g_z'(0)+\frac{z}{J_0}g_z(0)\right].      \end{aligned}\tag{34}
$$
Since $g_1(0)=J_0$, $g_1'(0)=-1$, $K(1)=-2/(\pi-1)$. At $z=1+w/\log R$ the limit is $2+2e^{-w}/(\pi-1)$. Its zeros are simple. Applying Rouché on small circles about each fixed zero proves (29), including the existence of distinct conjugate pairs for any prescribed fixed number of indices once $\epsilon$ is sufficiently small.


\newpage

## 32. Counting roots in bounded windows

The function $K$ does not vanish in this half-plane. Indeed the ratio of the magnitude of the first term in its brackets to the second equals
$$
       \sqrt\pi\,\left|\frac{\Gamma((z+3)/2)}{\Gamma((z+2)/2)}\right|>1 .
$$
At fixed real part the modulus is minimized at imaginary part zero by the product formula for $|\Gamma(a+ib)|/\Gamma(a)$: each factor $(1+b^2/(a+n)^2)^{-1/2}$ increases with $a$. On the positive real axis the ratio increases by log convexity, starting at $\pi/2$.

Fix $T>0$. Count distinct roots with $1/2\le\Re z\le 2$ and $0<\Im z\le T$. By (34) their number is
$$
                 \frac{T\log R}{2\pi}+O_T(1).                     \tag{35}
$$
To justify this use a slightly larger closed rectangle still in $\Re z>0$. The $O(b_0)$ term can be absorbed in the bracket since $R$ grows only like $\sqrt L$. Define $K_\epsilon=(1+z-\mathcal F_\epsilon)R^{z-1}$. The ratio $K_\epsilon/(1+z)$ admits an analytic logarithm $J_\epsilon$ with uniformly bounded value and first derivative on the original rectangle and a small enlargement, by convergence to a nonvanishing function and Cauchy's estimate. Every zero solves
$$
           (z-1)\log R=J_\epsilon(z)+2\pi i j,\qquad j\in\mathbb Z .
$$
Each center $1+2\pi i j/\log R$ near the original rectangle has one solution within a disk of radius $C_T/\log R$ there in the enlargement, by contraction. These solutions are distinct and simple by the equation and derivative bound. Conversely the bound on $J_\epsilon$ precludes any others. Endpoint ambiguity costs only $O_T(1)$.

For fixed $\epsilon$ only finitely many zeros occur in $\Re z\ge1/2$. For example, $p^2$ belongs to the domain of every power of $\mathcal A$: after pullback all derivatives have at most polynomial growth by (1), (2), §5, with even parity for each iterate. The spectral theorem on $\Re z\ge1/2$ gives graph-norm bounds $O_\epsilon(1/|z|)$ there for $(\mathcal A+z)^{-1}p^2$ at every fixed order. Local one-dimensional elliptic regularity therefore gives $\mathcal M V_z=O_\epsilon(1/|z|)$. Use the first line of (30). The implied constant is not uniform towards the endpoint.

\newpage

## 33. Question: how many strongly growing oscillatory modes?

In the optimized scalar LPA prime of §22, write $H=\log R$ and let $N_\epsilon$ count **distinct** zeros of (30) with
$$
                   \Re z\ge1/2,\qquad \Im z>0 .
$$
Thus one counts one member of each complex pair, and requires a growth exponent $\Re\tau\ge 3/2$. The cutoff lies strictly above the constant perturbation $\tau=1$. We ask whether, on every admissible sequence,
$$
 N_\epsilon=\frac{H^2}{\pi^2}
       +\frac{1/2+2\log(2\sqrt\pi/(\pi-1))}{\pi^2}\,H+o(H).         \tag{36}
$$
For comparison, (35) only implies $N_\epsilon/H\to\infty$. We explain the second term using a model determinant. No uniform continuation of (34) in the imaginary direction is assumed.


**Comparison calculation.** Replace $K_\epsilon$ by $K$ in §32 and restrict to $1/2\le x=\Re z\le2$. Use an analytic logarithm $J(z)$ of $K(z)/(1+z)$. With $t=\Im z\to+\infty$, uniformly in this strip, Stirling's formula gives
$$
 \begin{aligned}
 \Re J(x+it)&= -\pi t/4+(x/2)\log t+C+O(t^{-1/2}),\\
 \Im J(x+it)&= (t/2)\log t-t/2+O(1),\\
 C&=\log(2\sqrt\pi/(\pi-1)).
 \end{aligned}
$$
Indeed after factoring out $-2^{(z-1)/2}\Gamma((z+1)/2)$ in the kernel divided by $1+z$ (besides the constant $2/(\pi-1)$), the remaining factor is $1+O(t^{-1/2})$. Use the same estimates on a slightly larger strip to differentiate the remainder, and the digamma expansion for the leading term. In particular $J'=O(\log(2+t))$ for $t\ge0$, and $\partial_t \Re J\to-\pi/4$.

The modulus equation $(x-1)H=\Re J(x+it)$ excludes $t>C' H$ for large fixed $C'$. Below that bound its left side minus right side is strictly increasing in $x$, and positive at $x=2$. At $x=1/2$ it is negative for all bounded $t$ and changes sign once at
$$
       T=\tfrac{2}{\pi}H+\tfrac1\pi\log T+\tfrac4\pi C+o(1).
$$
Thus the allowed line $x=x(t)$ runs from $t=0$ to $T$. Its slope is $O(\log H/H)$. The phase $tH-\Im J(x(t)+it)$ is increasing, so the number of upper roots is
$$
       \frac{TH-(T/2)\log T+T/2}{2\pi}+O(1).
$$
Substitution gives (36) for this strip model: the two contributions of order $H\log H$ cancel. Explicitly the $C$ term gives $2CH/\pi^2$ and $(T/2)/(2\pi)$ gives $H/(2\pi^2)+o(H)$. This comparison concerns neither the far right of the true spectrum nor the actual kernel at $t$ growing with $H$.

\newpage
## Sources and scope

1. K. Kockler and V. V. Skokov, [Lower critical dimension of the isotropic Lifshitz point from the functional renormalization group](https://arxiv.org/pdf/2612.28490v1), (9)–(13), Fig. 8, (19), Appendix B.

2. T. R. Morris, [Equivalence of Local Potential Approximations](https://arxiv.org/pdf/hep-th/0503161v3), (7)–(14).

3. H. Osborn and D. E. Twigg, [Reparameterisation Invariance and RG equations: Extension of the Local Potential Approximation](https://arxiv.org/pdf/0901.0450v2), (2.1)–(2.7).

4. G. Felder, [Renormalization group in the local potential approximation](https://doi.org/10.1007/BF01239018), Commun. Math. Phys. **111** (1987), 101–121.

5. L. N. Farkaš, G. Tarjus and I. Balog, [Approach to the lower critical dimension of the $\phi^4$ theory in the derivative expansion of the Functional Renormalization Group](https://arxiv.org/pdf/2307.03578v1), (9)–(15), (50), (54), Fig. 7, Appendices B and D.

6. I. Balog, L. N. Farkaš, M. Marohnić and G. Tarjus, [The effect of droplet configurations within the Functional Renormalization Group of the Ising model approaching the lower critical dimension](https://arxiv.org/pdf/2506.23415v3), §VI and Appendix E.

7. NIST Digital Library of Mathematical Functions, [§12.2](https://dlmf.nist.gov/12.2), (12.2.4)–(12.2.7), [§12.9](https://dlmf.nist.gov/12.9), and [§5.11](https://dlmf.nist.gov/5.11).

The regulator formulas, lower-dimensional endpoint prediction and earlier motivations for studying the small eigenvalue come from [1–6]. In particular [5] reports only one relevant even direction in its numerical discussion around Fig. 7, which displays the exponential regulator. We use the optimized Theta shape and specify the weighted function space. The extra pairs here concern those precise choices. We make no claim that these are observable modes of the untruncated theory. Only (36) for the actual determinant is posed as the open question here.

**Contribution and tools.** The proposers contributed equally to supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proofs, calculations, verification and writing. The arguments are for expert review. Finite-window tests are diagnostic only.
