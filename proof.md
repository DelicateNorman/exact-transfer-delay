# Shaping a wave at the speed limit

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Consider one excitation on a chain of sites $0,\ldots,n$. In units with $\hbar=1$, the only nonzero Hamiltonian entries allowed are
$$
 H_{j,j+1}(t)=H_{j+1,j}(t)=u_j(t),\qquad |u_j(t)|\le1 .
$$
The real measurable couplings can be chosen independently. In the gauge $\psi_j=(-i)^j x_j$ the Schrödinger equation is
$$
                 \dot x_j=u_{j-1}x_{j-1}-u_jx_{j+1}, \tag{1}
$$
with nonexistent terms omitted. Starting at $x(0)=e_0$, let $T_n$ be the infimum of the times for exact arrival $x(T)=e_n$ or $-e_n$. Every finite chain permits such a transfer, by a sequence of two-site rotations. All solutions from this initial state are real and have norm one.

**Open question.** Does the limit
$$
                \lim_{n\to\infty}\frac{T_n-n/2}{n^{1/3}}
$$
exist? The time, the controls and the number of simultaneously active bonds may all depend on $n$.

## Results for review

Write $C_0=\frac34(4\pi^2/3)^{1/3}$. We prove
$$
 \boxed{\displaystyle
  \frac{31}{100}\ \le\
  \liminf_{n\to\infty}\frac{T_n-n/2}{n^{1/3}}
  \ \le\
  \limsup_{n\to\infty}\frac{T_n-n/2}{n^{1/3}}
  \ <\ C_0 .} \tag{2}
$$
We also obtain $C_0$ as the optimal coefficient for a class of protocols based on translating a confined packet by one site repeatedly. Section 4 gives the precise restriction. The strict upper bound in (2) uses a packet that changes shape during its traversal. In particular the improvement is on the scale of the first correction to the travel time.

\newpage

# 1. Two sides of a moving distribution

Let $p_j=x_j^2$ for a transfer in time $T$. Extend $p$ and $x$ by zero outside the chain. The probability current across bond $j$ is
$$
           J_j=2u_j x_j x_{j+1},\qquad
           \dot p_j=J_{j-1}-J_j . \tag{3}
$$
Consequently $d(\sum j p_j)/dt=\sum J_j\le2$ and $T\ge n/2$. All derivatives in physical time can be taken almost everywhere.

We will apply this speed argument to exponentially tilted distributions. Put $W=n^{1/3}$, $s>0$, $\lambda=s/W$, and
$$
 M(t,\lambda)=\sum_j p_j(t)e^{\lambda j},\qquad
 y_j(t,\lambda)=\frac{e^{\lambda j/2}x_j(t)}{\sqrt{M(t,\lambda)}},
 \qquad
 D(t,\lambda)=2-2\sum_j u_j y_j y_{j+1}.
$$
For both signs of $\lambda$, $\sum_j y_j^2=1$ and
$$
             D(t,\lambda)\ge
       \sum_j (|y_j|-|y_{j+1}|)^2,\qquad
 \partial_t\log M(t,\lambda)=
       2\sinh(\lambda/2)\,[2-D(t,\lambda)] . \tag{4}
$$

Write $V(t,\lambda)$ for the variance of the site under the probabilities $y_j^2$. Then
$$
                   (4V(t,\lambda)+1)D(t,\lambda)\ge1 . \tag{5}
$$
Indeed for their mean $m$ we have
$$
                 \sum_j (j+1/2-m)(y_j^2-y_{j+1}^2)=1.
$$
Factor the difference and use Cauchy–Schwarz. The sum with weight $(j+1/2-m)^2$ times $(|y_j|+|y_{j+1}|)^2$ is at most $4V+1$ by bounding the square by $2(y_j^2+y_{j+1}^2)$.

\newpage

# 2. A differential inequality in the tilt

Define the functions
$$
 \begin{aligned}
 H(s)&=4T\sinh(s/(2W))-s n/W,\\
 L(s)&=\frac1T\int_0^T\log\big(M(t,\lambda)M(t,-\lambda)\big)\,dt,\\
 U(s)&=H(s)-L(s).
 \end{aligned}
$$
They are smooth in $s$ since the distributions have finite support. Integrate (4) at the positive tilt from the start to $t$, and at the negative tilt from $t$ to the end. Here $M(0,\lambda)=1$ and $M(T,-\lambda)=e^{-\lambda n}$ by exact transfer. Averaging gives
$$
 U(s)=2T\sinh(\lambda/2)
   \left\langle (1-t/T)D(t,\lambda)+(t/T)D(t,-\lambda)\right\rangle, \tag{6}
$$
where angle brackets denote time average. In particular $U(s)>0$ for $s>0$. Differentiating the logarithms twice gives
$$
            W^2 L''(s)=\langle V(t,\lambda)+V(t,-\lambda)\rangle .
$$
By (5) and Cauchy–Schwarz the average in (6) times $4W^2L''+2$ is at least
$$
         \left(\int_0^1(\sqrt{1-v}+\sqrt v)\,dv\right)^2
               =16/9 .
$$
Since $H''=T\sinh(s/(2W))/W^2$, this proves
$$
 U''(s)\le H''(s)+\frac1{2W^2}-\frac{8 H''(s)}{9U(s)} . \tag{7}
$$
Also $U(0)=0$ and $U'(0)=(2T-n)/W$. For any sequence with bounded $U'(0)$ and $n\to\infty$, uniformly for $0<s\le6$,
$$
 H''(s)=s/4+o(1),\qquad H''(s)\ge s/4 .
$$
The latter follows from $T\ge n/2$. Thus the right side of (7) is at most $s/4-2s/(9U(s))+o(1)$, with the error uniform even near zero.

\newpage

# 3. A rational comparison curve

Use
$$
 \begin{aligned}
 10^5 P(x)={}&62000-107290 x+85903 x^2-12427 x^3\\
              &{}-63221 x^4+90165 x^5-55151 x^6.
 \end{aligned}
$$
Then $P(1)=-21/10^5$ and
$$
   R(x)=P(x)\left(\frac{(xP(x))''}{6}-\frac32 x\right)
                     +\frac29-\frac1{10000}>0 \quad(0\le x\le1). \tag{8}
$$
Here derivatives in (8) are in $x$. For an integer check, for each $j=0,\ldots,7$ form
$$
  18\cdot10^{10}\,8^{11}(1+z)^{11}
       R\!\left(\frac{j+(j+1)z}{8(1+z)}\right).
$$
All twelve coefficients in each case are positive integers. Their minimum over the eight rows is $200284247761940480$. Expanding by the binomial theorem suffices, and the supplied verifier reproduces the test. The substitutions cover the closed subintervals using $z\ge0$ and the limit at infinity.

Let $V_*(s)=sP(s/6)$ up to its first positive zero $s_*\le6$. Before that zero,
$$
       V_*''(s)>\frac s4-\frac{2s}{9V_*(s)}
                  + \frac{1}{10000 P(s/6)} .
$$
The last term is bounded below by a positive constant. If a sequence of transfers gave $\limsup U'(0)<31/50=V_*'(0)$, then for sufficiently large $n$ it would have $U<V_*$ immediately to the right of zero. While this holds, (7)–(8) imply $U''<V_*''$, since $-2s/(9U)$ increases with $U>0$. The strict slope ordering persists up to $s_*$, contradicting $U(s_*)>0$.

This proves the lower bound in (2), since a failure for infima would give such a sequence by approximating the infima.

\newpage

# 4. The cost of a repeated packet

Here is a precise translation benchmark. On the infinite chain take a unit state satisfying (1), with the same bounds on all couplings, and probabilities $p_j$ such that
$$
 p_{j+1}(t+1/v)=p_j(t),\qquad
             p_j(t)=0\quad\text{unless}\quad
             a\le j-vt\le a+L.
$$
These conditions hold for all real $t$, where $v>0$, $L>0$ and $a$ are constants. The packet may change during each step. For a protocol on $0,\ldots,n$ collect all probability at and to the left of site 0 into that site, and similarly at the right end. Time the journey from $a+L+vt=0$ to $a+vt=n$. Call this a strip protocol. Its duration is $(n+L)/v$. An $O(1)$ adjustment of the two strip endpoints at bounded nonzero speed would leave the asymptotic comparison unchanged.

The collection of probability is feasible. Keep the original currents at each internal cut of the finite chain. The new endpoint probabilities are at least the old ones. Hence (3) holds with $|J_j|\le2\sqrt{p_j p_{j+1}}$ for the new probabilities. Section 5 explains how this gives controls.

## A speed bound within the strip

Set $\theta=\pi/(L+2)$ and $\theta_j=\theta(j-vt-a+1)$. For the occupied sites put $g_j=-\cot\theta_j$. These angles are between $\theta$ and $\pi-\theta$. For differentiation one may extend the cotangent expression smoothly outside this angle interval, keeping its values and derivatives on it. Since currents vanish if either site is empty, (3) gives
$$
 \frac d{dt}\sum_j g_jp_j
 \le -v\theta\sum_j z_j^2
           +2\sin\theta\sum_j z_j z_{j+1},
 \qquad z_j=\sqrt{p_j}/\sin\theta_j
$$
on the strip, with $z_j=0$ elsewhere. This uses $g_{j+1}-g_j=\sin\theta/(\sin\theta_j\sin\theta_{j+1})$ on neighboring occupied sites.

\newpage

There are at most $\lfloor L\rfloor+1$ consecutive sites available. The largest eigenvalue of the adjacency matrix on $m$ sites is $2\cos(\pi/(m+1))$, by the sine basis. Hence the right hand side is at most
$$
        (-v\theta+\sin(2\theta))\sum_j z_j^2 .
$$
The weighted sum on the left returns to its original value in one step, and $\sum_j z_j^2\ge1$. Consequently
$$
                      v\le\frac{\sin(2\theta)}{\theta}. \tag{9}
$$

## Attaining the coefficient

For integer $L\ge3$, set $\theta_0=\pi/L$, $v=\sin(2\theta_0)/\theta_0$, and take
$$
 x_j(t)=\sqrt{8/(3L)}\sin^2\!\left(\theta_0(j-vt)\right)
       \quad(0\le j-vt\le L),
$$
zero elsewhere. Its squared norm is one by summing the first two Fourier harmonics of $\sin^4$ over a period. Away from the isolated times when a strip endpoint is a lattice site, label the $L$ occupied amplitudes in order $b_1,\ldots,b_L$. If these amplitudes were periodically continued, controls one would give their exact derivatives, since $\sin^2(x-\theta_0)-\sin^2(x+\theta_0)=-\sin(2x)\sin(2\theta_0)$.

On the actual chain subtract the wraparound current $2b_L b_1$ from each of the periodic currents. This leaves the same derivatives of the probabilities and zero current through the ends. Every interior product $b_jb_{j+1}$ is at least $b_L b_1$. Indeed log concavity of the sine on $(0,\pi)$ puts the minimum interior product at one of the two ends, and $b_2\ge b_L$, $b_{L-1}\ge b_1$ by their distances to the nearer zero. Thus the adjusted currents respect the bounds. The piecewise construction obeys (1) almost everywhere.

For the infimum of strip protocol times, (9) and the construction give
$$
                      n/2+C_0 n^{1/3}+o(n^{1/3}). \tag{10}
$$
Indeed bounded excess in units of $n^{1/3}$ requires $L=O(n^{1/3})$ by $v\le2$, and $L\gtrsim n^{1/3}$ by (9) since $2-\sin(2\theta)/\theta$ is bounded below by a positive constant times $\theta^2$ on $[0,\pi/2]$. With $L/n^{1/3}\to l\in(0,\infty)$ the excess coefficient is bounded below by
$$
                  \Phi(l)=\frac l2+\frac{\pi^2}{3l^2}
$$
and the integer-width construction attains this in the limit. The unique minimizer is $l_0=(4\pi^2/3)^{1/3}$ and $\Phi(l_0)=C_0$.

\newpage

# 5. Constructing controls from a smooth packet

For an improvement over (10) it is helpful to prescribe cell probabilities exactly. For finitely many nonnegative absolutely continuous probabilities with (3) and $|J_j|\le 2\sqrt{p_jp_{j+1}}$, take $x_j=\sqrt{p_j}$ and
$$
       u_j=\frac{J_j}{2\sqrt{p_jp_{j+1}}}
$$
where the denominator is positive, using zero otherwise. In fact $\sqrt{p_j}$ is Lipschitz. On the positive set its derivative has magnitude at most $|x_{j-1}|+|x_{j+1}|\le2$, by (3). This bound extends across the zeros by continuity, and the derivative vanishes almost everywhere on the zero set. Thus (1) holds almost everywhere including at the zeros. The same reasoning applies on an infinite chain when only finitely many sites are used on each bounded time interval.

## Collecting the two tails

We use the endpoint reduction of Haselgrove [2, Eqs. (17)–(21)], expressed in terms of probability currents. For an infinite path with probabilities $p$ write
$$
    \widehat p_0=\sum_{j\le0}p_j,\qquad
    \widehat p_j=p_j\quad(1\le j<n),\qquad
    \widehat p_n=\sum_{j\ge n} p_j .
$$
Then $\dot{\widehat p}_0=-J_0$ and $\dot{\widehat p}_n=J_{n-1}$. Use the same currents on bonds $0,\ldots,n-1$ and apply the formula above with $\widehat p$ in the denominator. In particular the method requires no separate sequence of rotations to prepare the initial packet. All probability initially stored in the left tail becomes a single unit amplitude at site 0. At the final time all probability is stored at site $n$.

For example, the uncollected control on an interior pair in Section 4 is
$$
                   1-\frac{b_L b_1}{b_j b_{j+1}} .
$$
At the ends of the finite chain the denominators in the current-to-control conversion can only increase. Both the protocol of Section 4 and the improved protocol below can therefore use nonnegative controls throughout. The lower bound in Section 3 allows signed controls.

\newpage

## Translating and deforming a density

Use a slow time $\tau$ in a fixed compact interval starting at zero. Suppose a smooth function $g(\tau,y)$ is positive for $A(\tau)<y<B(\tau)$ with simple zeros at the two smooth endpoints. Assume smooth continuation to a neighborhood, and require
$$
             g_{yy}(\tau,A(\tau))=g_{yy}(\tau,B(\tau))=0.
$$
Use the unit density $f=g^4/Z$ on the interval and zero elsewhere, where $Z=\int_A^B g^4\,dy$. Write $F(\tau,y)=\int_{-\infty}^y f(\tau,z)\,dz$. The quantity
$$
              \mathcal V=-\frac{4g_{yy}}{3g}-\frac{F_\tau}{f} \tag{11}
$$
extends smoothly to both endpoints from inside. For the second term, near the left endpoint $F$ is $(y-A)^5$ times a smooth function, so its partial derivative at fixed $y$ is divisible by $(y-A)^4$. At the right use $1-F$ instead. The simple zeros and the condition on $g_{yy}$ give the assertion for the first term.

**Cell lemma.** Fix $c>\sup\mathcal V$. Let $R$ be large, $h=1/R$, $\tau=t/R^3$ and $X(t)=X(0)+(2-c/R^2)t$. Place the density
$$
                  R^{-1} f(\tau,(x-X(t))/R)
$$
on the real line and give site $j$ the mass of the cell $[j,j+1]$. Then these probabilities are feasible in (1) throughout the stated slow-time interval for all sufficiently large $R$.

At a cut $x=j+1$, set $y=(x-X)/R$. The rightward current is the negative time derivative of $F(\tau,y)$,
$$
                 J=h f\left[2-h^2(c+F_\tau/f)\right]. \tag{12}
$$
This is positive inside for large $R$. At and outside the density endpoints the current is zero. To prove the lemma, it suffices to bound (12) by twice the geometric mean of the neighboring cell masses.

\newpage

## A uniform cell estimate

Suppress $\tau$ and set
$$
     P_-=\int_{y-h}^y f(z)\,dz,\qquad
     P_+=\int_y^{y+h} f(z)\,dz.
$$
We claim, uniformly at all interior cuts, that
$$
 \frac{2\sqrt{P_-P_+}}{hf(y)}
           \ \ge\ 2+\frac{4g_{yy}}{3g}h^2-o(h^2). \tag{13}
$$
Here the error subtracted on the right is nonnegative and independent of the cut and time. Substitution in (12) with the strict margin in (11) proves the cell lemma. Away from the endpoints ordinary Taylor expansion gives the term
$$
       h^2\left(\frac{f''}{3f}-\frac{(f')^2}{4 f^2}\right)
             =h^2\frac{4g_{yy}}{3g}
$$
and an $O(h^4)$ remainder. The cancellation in this identity need not control the error near an endpoint. We check the boundary separately.

Consider any sequence of cuts with distance $d$ to the nearer endpoint tending to zero. Measured inwards from that endpoint, $f(z)=z^4 a(z)$ for $z\ge0$ nearby, with $a$ smooth and uniformly positive. We can pass to subsequences so that $d/h$ has a limit in $[0,\infty]$.

If $d/h\to r$ with $0<r<\infty$, the limit of $P_-P_+/(h^2 f(y)^2)$ is
$$
       \frac{[r^5-(r-1)_+^5][(r+1)^5-r^5]}{25r^8}>1 .
$$
For $r\ge1$ the product of the brackets minus $25r^8$ equals $10r^4-5r^2+1$, strictly positive. For $0<r\le1$ use $(r+1)^5/r^3\ge32$ by logarithmic differentiation, and $r^5/r^3\le1$. When $d/h\to0$ the same ratio tends to infinity by comparison with the pure fourth power, since the maximum and minimum values of $a$ on the two cells have ratio tending to one. These cases give strict slack in (13).

\newpage

If $d/h\to\infty$, write $z=d(1+\xi)$, with $z$ still measured inwards. The rescaled density ratio on $|\xi|\le1/2$ is
$$
              (1+\xi)^4 a(d(1+\xi))/a(d).
$$
This tends to $(1+\xi)^4$ in $C^6$ uniformly in the time parameter as $d\to0$. Expand the left side of (13) in $h/d$ through fourth order. This expression is twice the square root of the product of the two one-sided averages of the ratio, hence smooth and even in the averaging radius near zero. Its constant and second-order terms are precisely those in (13). Its fourth-order coefficient tends to $2/5$, by expanding the pure fourth-power formula just obtained. The remainder is $O((h/d)^6)$ uniformly by the $C^6$ bound. The correction beyond second order is therefore positive eventually. This last case completes the sequential proof of (13).

# 6. A deformation faster than repeated translation

We give a family satisfying the cell lemma in which the two ends of the packet move inward to first order while the loss of speed is only of second order.

For $0\le y\le1$ put
$$
 g_0(y)=\sin(\pi y),\quad \psi_0(y)=g_0(y)^2,\quad
 c_0=4\pi^2/3,\qquad
 \tau_*=\frac{1}{2l_0^3}.
$$
For this stationary profile (11) equals $c_0$. Work throughout $0\le\tau\le2\tau_*$. Choose
$$
 a=\pi\sqrt{5/3},\qquad \lambda=64\pi^2 a/9,\qquad
 u(\tau,y)=-e^{a y+\lambda\tau}\sin(3\pi y).
$$
This function is zero at both ends and satisfies
$$
             u_\tau+c_0 u_y+\tfrac13 u_{yyy}=0. \tag{14}
$$
Indeed $(a+3\pi i)^3+4\pi^2(a+3\pi i)+3\lambda=0$. The time-independent $\psi_0$ also solves (14).

\newpage

## Moving the simple zeros

Start from
$$
       \widetilde g_\epsilon=g_0+\epsilon\,u/(2g_0).
$$
The quotient extends smoothly since $\sin(3\pi y)/\sin(\pi y)=1+2\cos(2\pi y)$. The two nearby zeros $A_\epsilon,B_\epsilon$ depend smoothly on the parameter and time. At $\epsilon=0$ their respective parameter derivatives are
$$
              A_1(\tau)=\frac{3 e^{\lambda\tau}}{2\pi},\qquad
              B_1(\tau)=-\frac{3 e^{a+\lambda\tau}}{2\pi}. \tag{15}
$$
Positivity persists between them for small $\epsilon$ by compactness and the two simple zeros.

The values of $\widetilde g_{\epsilon,yy}$ at the moving zeros are $O(\epsilon^2)$, uniformly in time. To see this, let $r$ be either 0 or 1. At $r$, $g_0''=0$, $g_0'''=-\pi^2g_0'$ and $u'''=-4\pi^2 u'$ by (14) and $u_\tau=0$ there. Taylor division gives
$$
     \left(\frac{u}{2g_0}\right)''(r)
            =-\pi^2\frac{u'(r)}{2g_0'(r)}.
$$
The displacement of the zero to first order is $-u'(r)/(2g_0'(r)^2)$, giving exact cancellation.

Now add a polynomial of degree at most three to $\widetilde g_\epsilon$. Prescribe zero endpoint values at the two moving zeros, and second derivatives there cancelling the two residual curvatures. This determines the polynomial uniquely by linear interpolation of its second derivative and two integrations. Its coefficients are smooth and $O(\epsilon^2)$, with the same order for any fixed number of time derivatives by smooth dependence. Thus the resulting $g_\epsilon$ retains its two simple zeros and positivity, satisfies the hypotheses of the cell lemma, and
$$
                 g_\epsilon^2=\psi_0+\epsilon u+O(\epsilon^2).
$$

\newpage

## Why the first-order speed cost vanishes

Write $Z_\epsilon=\int_{A_\epsilon}^{B_\epsilon} g_\epsilon^4\,dy$. Then $Z_\epsilon=Z_0+O(\epsilon^2)$. Indeed the first derivative is $2\int_0^1\psi_0 u\,dy=0$. To see the vanishing, multiply (14) by $\psi_0$ and integrate by parts. The terms at the ends vanish since $\psi_0=\psi_0'=u=0$ there, and $c_0\psi_0'+\psi_0'''/3=0$. This gives $\lambda\int_0^1\psi_0 u=0$.

Use $\psi=g_\epsilon^2/\sqrt{Z_\epsilon}$, so $f=\psi^2$. For each interior point the exact identity
$$
 \partial_y\!\left(F_\tau+c_0 f+\tfrac43 f\,g_{\epsilon,yy}/g_\epsilon\right)
        =2\psi\left(\psi_\tau+c_0\psi_y+\tfrac13\psi_{yyy}\right)
                                                        \tag{16}
$$
follows by differentiating the products. Both the zeroth and first variations in $\epsilon$ of the right side vanish by (14). The expression inside the derivative is zero at the left endpoint, with its zeroth variation identically zero throughout. Its first variation thus vanishes as well, by integration from the moving endpoint. Consequently at fixed interior points
$$
                  \mathcal V_\epsilon=c_0+O(\epsilon^2).
$$
This estimate holds uniformly, including up to the moving endpoints. Indeed substitute $y=A_\epsilon+(B_\epsilon-A_\epsilon)x$, $0\le x\le1$. As in Section 5 the two quotients in (11) are smooth up to the endpoints in these coordinates jointly with $\tau,\epsilon$, by division by the vanishing powers. The zeroth variation is constant, so the first variation is still zero for $0<x<1$, hence at both endpoints by continuity. The second derivatives in $\epsilon$ are bounded on the compact parameter range.

Take $c_\epsilon=c_0+C\epsilon^2$ with a fixed sufficiently large $C$. For every sufficiently small fixed $\epsilon>0$ this gives the strict margin in the cell lemma.

\newpage

# 7. Timing the transfer

Take $R=l_0 n^{1/3}$ in the cell lemma, with $X(0)=1-R B_\epsilon(0)$. The starting density is supported at $x\le1$ and hence gives the initial site state after collection of the cells as in Section 4. Stop when
$$
          X(0)+(2-c_\epsilon/R^2)T+R A_\epsilon(T/R^3)=n .
$$
The density is then supported at $x\ge n$ and gives the exact target state. This time exists and satisfies $T=n/2+O(n^{1/3})$. Indeed the left side has derivative $2+O(R^{-2})$ and the contributions beyond $2T$ are $O(R)$ for $0\le T\le2\tau_* R^3=n$. In particular $T/R^3\to\tau_*$.

Expanding the stopping equation for each fixed sufficiently small $\epsilon$ gives
$$
 \limsup_{n\to\infty}\frac{T_n-n/2}{n^{1/3}}
 \le \frac{l_0}2\big[B_\epsilon(0)-A_\epsilon(\tau_*)\big]
          +\frac{c_\epsilon}{4l_0^2}.
$$
At $\epsilon=0$ the right side is $C_0$. Its right derivative there is
$$
       -\frac{3l_0}{4\pi}\big(e^a+e^{\lambda\tau_*}\big)<0 .
$$
Thus a sufficiently small fixed positive $\epsilon$ gives a strict improvement, proving the upper bound in (2). Only after fixing this parameter do we require a large chain. No finite threshold for the improvement is asserted.

## What remains

The tilt bound uses separate variance estimates for each tilt. The packet construction instead requires simultaneous control of the cell currents in a moving frame. We do not know whether all near-optimal paths yield a common limiting cost in that frame. Concatenating transfers establishes the leading speed, but the errors of order $n^{1/3}$ do not scale additively under concatenation.

\newpage

# 8. Context and verification

Osborne and Linden [1] study high-fidelity transmission on a ring and the role of a packet width on the cube-root scale. Haselgrove [2] gives a way to replace extensions of a chain with time-dependent end controls. Kay [3,4] analyzes injection of a traveling packet and the use of extensions for perfect transfer. Acosta Coden et al. [10] numerically optimize pulses for near-perfect transfer. Exact arrival is essential to our lower bound. Even a small probability left far behind could dominate the moment at the negative tilt in Section 2.

Yung [5] treats perfect transfer with static couplings. Petrosyan and collaborators [6] compare specific static and dynamic protocols with bounded exchange strengths. A separate line of work [7,8] and our earlier problem [9] use a quadratic budget on all couplings taken together. Our question permits each bond to reach unit strength simultaneously and concerns the first correction to the leading time.

The integer check of (8) is in \texttt{verify.py} with data in \texttt{bounds.json}. A separate calculation in \texttt{independent.py} recovers all 96 coefficients by rational interpolation, checks identities in Sections 4–6, and numerically integrates (1) for five strip protocols. The simulations test the construction in Section 4 only. The strict inequality in (2) follows analytically in Sections 5–7.

## References

1. T. J. Osborne and N. Linden, [The Propagation of Quantum Information Through a Spin System](https://arxiv.org/abs/quant-ph/0312141).
2. H. L. Haselgrove, [Optimal state encoding for quantum walks and quantum communication over spin systems](https://arxiv.org/abs/quant-ph/0404152).
3. A. Kay, [Interfacing with Hamiltonian Dynamics](https://arxiv.org/abs/0807.4025).
4. A. Kay, [Incorporating Encoding into Quantum System Design](https://arxiv.org/abs/2207.01954).
5. M.-H. Yung, [Quantum Speed Limit for Perfect State Transfer in One Dimension](https://arxiv.org/abs/quant-ph/0603179).
6. D. Petrosyan, G. M. Nikolopoulos and P. Lambropoulos, [State transfer in static and dynamic spin chains with disorder](https://arxiv.org/abs/1001.2444).
7. A. A. Stepanenko, K. S. Chernova and M. A. Gorlach, [Time-optimal transfer of the quantum state in long qubit arrays](https://arxiv.org/abs/2501.11933v1).
8. A. A. Stepanenko, K. S. Chernova, M. Mazanov and M. A. Gorlach, [Efficient computation of quantum time-optimal control](https://arxiv.org/abs/2511.11508v2).
9. X. Zhang and Z. Cui, [Physics Commons PC-090244, proposal #2414](https://github.com/OpenRSI-Foundation/physics-commons/issues/2414).
10. D. S. Acosta Coden, S. S. Gómez, A. Ferrón and O. Osenda, [Controlled quantum state transfer in XX spin chains at the Quantum Speed Limit](https://arxiv.org/abs/2005.07819).
