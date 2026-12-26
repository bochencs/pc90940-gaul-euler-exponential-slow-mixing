# Exponentially slow mixing of Euler–Maruyama GAUL on smooth strongly convex potentials

## 1. Statement and Gaussian constraints

Consider exactly the Euler chain in the question. In position and momentum coordinates its step is

\[
 (x,p)\longmapsto
 (x-A\nabla U(x)+hp,\ (1-G)p-h\nabla U(x))
 +(\sqrt{2A}\,\xi,\sqrt{2G}\,\xi'),\qquad A=ha,\quad G=h\gamma ,
\]
with fresh independent standard normal vectors.

**Theorem (PC-090940).** No positive tuning depending only on \(d,\kappa\) satisfies the proposed invariant-law and total-variation guarantees for every smooth \(I\preceq \nabla^2 U\preceq \kappa I\).

We argue by contradiction. Assume both guarantees hold, with the constants \(C,p,q\) of the question. Put
\[
 L=C\sqrt\kappa\log^p(2+\kappa),\qquad R=\kappa^{1/4}.
\]
We first take \(R\) large uniformly in \(d\). We then fix it and use dimensions \(d=2n+1\) tending to infinity. The parameters can change arbitrarily with \(n\).

The construction uses two Gaussian oscillators of frequencies \(R,2R-1\). Their Euler stationary variances differ after normalization. A cubic observable has a large integrated response because of this difference and the nearly resonant frequencies. Couple many such pairs to a common coordinate. We arrange two stable mean positions by making the common potential locally steeper near those positions. For every sufficiently large fixed \(\kappa\), the Gaussian rates assumed in (1) below force an exponential obstruction on this family. Two initial laws of second moment \(O_\kappa(n)\) have TV distance tending to one after
\[
 H=\left\lfloor\exp\left(\frac{n}{R(\log R)^D}\right)\right\rfloor
\]
steps, for a constant \(D\) depending only on the proposed constants. Section 5 converts this into a lower bound from deterministic starts to the chain's own invariant law.

For the quadratic \(s\|x\|^2/2\), write \(X=\sqrt{s}\,x\) in one coordinate. The normalized deterministic matrix and noise covariance are
\[
 B_s=\begin{pmatrix}1-As&h\sqrt{s}\\-h\sqrt{s}&1-G\end{pmatrix},
 \qquad Q_s=2\operatorname{diag}(As,G).
\]
For every \(s\in[1,\kappa]\),
\[
 \rho(B_s)\le e^{-1/L}. \tag{1}
\]
Indeed, existence of an invariant law first gives \(\rho(B_s)<1\). Otherwise the sum
\(\sum_{j<t}B_s^j Q_s (B_s^j)^T\) has unbounded trace. Some fixed diagonal entry then diverges since the sums increase. Iterating the characteristic function identity forces the stationary characteristic function to vanish at every nonzero point of the corresponding coordinate axis. This contradicts continuity at zero. Stability gives the centered stationary Gaussian by iteration.

For each fixed deterministic start the assumed mixing bound gives TV distance at time \(t\) at most a finite start-dependent constant times \(e^{-t/L}\) for all large \(t\). Take the accuracy equal to that expression with prefactor \(C(d+\kappa)^q(1+W_2)\), and use TV monotonicity. Compare starts differing by either normalized basis vector in the chosen coordinate. At time \(t\) their projected laws have common covariance bounded above by the stationary covariance. Projecting onto the mean difference gives TV at least a positive constant times \(\|B_s^t e_j\|\) for large \(t\), by the one-dimensional Gaussian formula. The triangle inequality and the spectral radius formula give (1).

Write
\[
 h=w/R^2,\qquad a=u/R^2,\qquad \gamma=g .
\]
Throughout the large-\(R\) estimates, \(O_*(R^b)\) allows a factor \(c(\log R)^c\) depending only on the proposed constants. The notation \(\Omega_*(R^b)\) denotes a positive lower bound with the reciprocal factor, and \(\Theta_*\) denotes both bounds. We claim
\[
 w,u,g=\Theta_*(1),\qquad u\ge w-g/R^2. \tag{2}
\]
At \(s=\kappa\), the trace and determinant bounds imply
\[
 A\kappa+G<4,\qquad h^2\kappa<A\kappa(1-G)+G<4 .
\]
In particular \(w<2\) and \(w^2<wu+G\), giving the second part of (2). At \(s=1\) the two eigenvalues of \(I-B_1\) have real parts at least \(\eta=1-e^{-1/L}\ge 1/(2L)\) for large \(R\). Their sum and product obey
\[
 A+G\ge 2\eta,\qquad AG+h^2\ge \eta(A+G)/2 .
\]
The product inequality holds for both a real pair and a conjugate pair. Since \(A<4/R^4<\eta/4\), we have \(G\ge\eta\) and \(h^2\ge \eta G/4\). Thus \(w\) has the required lower bound and \(G=\Theta_*(R^{-2})\). Now \(g=G/h\), \(u<4/w\) and the lower bound on \(u\) prove (2).

## 2. A large stationary response

Use two independent stationary normalized Gaussian chains \(Y_i(t)=(X_i(t),P_i(t))^T\) for
\[
 \nu_1=R,\qquad \nu_2=2R-1,\qquad s_i=\nu_i^2,\qquad i=1,2.
\]
Write \(M_i=B_{s_i}\), \(e=(1,0)^T\), \(\alpha_i=As_i\), \(\theta_i=h\nu_i\), \(b_i=(\alpha_i,\theta_i)^T\) and
\[
 D_i=g+(a-h)s_i,\qquad T_i=\frac{g+a s_i}{D_i}.
\]
In the bath, a perturbation to the gradient with respect to \(X_i\) enters the step with coefficient \(-b_i\). By (2), \(D_i\ge g(1-s_i/R^4)\ge g/2\) for large \(R\), and
\[
 T_2-T_1=\frac{gh(s_2-s_1)}{D_1D_2}=\Omega_*(1). \tag{3}
\]

Here are the covariance and impulse estimates used below. Define
\[
 \begin{split}
 r_i^2&=\det M_i=1-hD_i+\alpha_iG,\qquad
 c_i=1-(\alpha_i+G)/2,\\
 d_i&=\sqrt{\theta_i^2-(\alpha_i-G)^2/4},\qquad
 \omega_i=\arg(c_i+\mathrm i d_i).
 \end{split}
\]
Take positive square roots. Since \(\theta_i=\Theta_*(R^{-1})\), \(\alpha_i,G=\Theta_*(R^{-2})\), these are well-defined with
\[
 1-r_i=\Theta_*(R^{-2}),\qquad
 \omega_i=\theta_i+O_*(R^{-3}).
\]
Exactly,
\[
 M_i^k=r_i^k\{\cos(k\omega_i)I+\sin(k\omega_i)J_i\},\qquad
 J_i=(M_i-c_iI)/d_i=\begin{pmatrix}0&1\\-1&0\end{pmatrix}+O_*(R^{-1}).
\]
The stationary covariance \(\Sigma_i\) is the sum of \(M_i^k Q_{s_i}(M_i^k)^T\) over \(k\ge0\). Replacing \(J_i\) with the displayed skew matrix costs \(O_*(R^{-1})\) after summation, since \(\|Q_{s_i}\|/(1-r_i^2)=O_*(1)\). The constant angular term gives \((\alpha_i+G)I/(1-r_i^2)=T_i I+O_*(R^{-2})\). The double-frequency terms cost at most a constant times
\((\alpha_i+G)/|1-r_i^2 e^{2\mathrm i\omega_i}|=O_*(R^{-1})\). Hence
\[
 \Sigma_i=T_i I+O_*(R^{-1}).
\]
In particular, uniformly in \(k\ge 1\),
\[
 \begin{split}
 C_i(k)&=\mathbb E[X_i(k)X_i(0)]
   =r_i^k\{T_i\cos(k\omega_i)+O_*(R^{-1})\},\\
 L_i(k)&=e^TM_i^{k-1}b_i
   =r_i^k\{h\nu_i\sin(k\omega_i)+O_*(R^{-2})\}.
 \end{split} \tag{4}
\]
For the second estimate the one-step phase shift costs \(O_*(R^{-2})\).

For a smooth real function \(f\) of \(X=(X_1,X_2)\), let \(f_i=\partial_i f\). Define the scalar response coefficients
\[
 K_k=\sum_{i=1}^2 L_i(k)\,\mathbb E[f_i(X(k))f_i(X(0))],
 \qquad K(z)=\sum_{k\ge1}K_k z^k. \tag{5}
\]
We construct bounded smooth \(f\), odd in \(X_2\), with
\[
 \|f\|_{C^2}=O_*(1),\qquad K(1)=\Omega_*(R). \tag{6}
\]

First use the polynomial \(f^0=(X_1^2-V_1)X_2\), where \(V_1=(\Sigma_1)_{11}\). Independence and the centered Gaussian fourth moment give
\[
 K_k^0=4 L_1(k) C_1(k) C_2(k)+2 L_2(k) C_1(k)^2.
\]
Let \(r=r_1^2 r_2\), \(x=k\omega_1\), \(y=k\omega_2\). By (4),
\[
 r^{-k}K_k^0
 =4h\nu_1 T_1T_2\sin x\cos x\cos y
 +2h\nu_2 T_1^2\sin y\cos^2 x +O_*(R^{-2}).
\]
The coefficient of \(\sin(2x-y)\) is
\[
 h\nu_1 T_1\left(T_2-\frac{\nu_2}{2\nu_1}T_1\right)=\Omega_*(R^{-1})
\]
by (3). All other sines have frequencies \(\omega_2\) or \(2\omega_1+\omega_2\), each \(\Theta_*(R^{-1})\). Their coefficients are \(O_*(R^{-1})\), so summing them with weights \(r^k\) costs \(O_*(1)\). The total error is also \(O_*(1)\). But \(\phi=2\omega_1-\omega_2=h+O_*(R^{-3})=\Theta_*(R^{-2})\) and \(1-r=\Theta_*(R^{-2})\). Thus
\[
 \sum_{k\ge1}r^k\sin(k\phi)
 =\frac{r\sin\phi}{(1-r)^2+2r(1-\cos\phi)}=\Omega_*(R^2).
\]
This proves the gain in (6) for \(f^0\).

Multiply \(f^0\) by \(\chi(X_1/M)\chi(X_2/M)\), with a fixed smooth even cutoff equal to one on \([-1,1]\) and supported on \([-2,2]\). Take \(M=(\log R)^B\) for a sufficiently large fixed \(B\). Because all variances are \(O_*(1)\), Gaussian tails make the \(L^2\) changes to each first derivative at most \(R^{-10}\). Cauchy–Schwarz and \(\sum_k|L_i(k)|=O_*(R)\) then change the gain by \(o(1)\). The resulting \(f\) satisfies (6) and \(\mathbb E f(X)=0\).

## 3. Two stationary responses and one strongly convex potential

Let
\[
 \lambda=\sqrt{2/K(1)}=O_*(R^{-1/2}),\qquad
 q_*=\frac{R^{-1/2}}{(\log R)^J}
\]
with a fixed sufficiently large \(J\) chosen below. Temporarily hold the common coordinate at \(q\), \(|q|\le q_*\). The pair of bath chains then follows
\[
 Y_i^q(t+1)=M_iY_i^q(t)-\lambda b_i q f_i(X^q(t))+\xi_i(t), \tag{7}
\]
where \(\xi_i(t)\) have the independent laws \(N(0,Q_{s_i})\), \(X_i^q=e^TY_i^q\), and \(X^q=(X_1^q,X_2^q)\). Let
\[
 S=\sum_i\sum_{k\ge1}\|M_i^{k-1}b_i\|=O_*(R),\qquad
 F=1+\|f\|_{C^2}=O_*(1),
\]
taking the derivative bounds in Euclidean operator norms. Use stationary Gaussian references \(\bar Y_i\) formed causally from the same two-sided noises. We build a stationary solution by
\[
 Y_i^q(t)=\bar Y_i(t)-\lambda q\sum_{k\ge1}
    M_i^{k-1} b_i f_i(X^q(t-k)). \tag{8}
\]
On the space of bounded corrections to the reference path, in the supremum over times of the sum of the two Euclidean norms, the right side has Lipschitz constant \(\lambda q_* SF\). Choose \(J\) so large that this is at most \(1/4\). Iteration from zero correction gives a stationary solution of (7) depending only on the noises strictly before \(t\). Its correction is bounded by \(\lambda |q| SF\).

Let \(m(q)=\mathbb E f(X^q(0))\). Reflection of the second oscillator, including its noise, takes \(q\) to \(-q\), since \(f\) is odd in the second variable. Thus \(m\) is odd. More precisely,
\[
 m(q)=-\lambda q K(1)+O\big(F(\lambda q SF)^2\big). \tag{9}
\]
To see this, replace each \(f_i(X^q(t-k))\) in (8) by \(f_i(\bar X(t-k))\). The correction changes by at most \((\lambda q SF)^2\) in norm. Taylor-expand \(f\) at \(\bar X(t)\). The constant term has zero expectation. The mean of the linear term with the replacement is exactly \(-\lambda q K(1)\) by (5). All sums converge absolutely in this calculation.

In particular
\[
 b_*=-\lambda m(q_*)/q_*=2+O_*(R^{1/2}q_*)\in[1.9,2.1] . \tag{10}
\]
Increase \(J\) if necessary. The implicit powers of \(\log R\) in the preceding estimates were independent of \(J\).

Choose another large fixed exponent \(N\), specified in Section 4. Put
\[
 \nu_0=(\log R)^N,\qquad s_0=\nu_0^2,\qquad
 \ell=q_*/(100s_0).
\]
Take a smooth even function \(\varphi\) supported in \([-2,2]\), between zero and one, and equal to one on \([-1,1]\). Define
\[
 \begin{split}
 \eta_*&=\frac{\ell}{q_*}\int_{-2}^0\varphi(v)\,dv,\qquad
 \tau=\frac{b_*-s_0\eta_*}{1-\eta_*},\\
 V''(z)&=\tau+(s_0-\tau)
 \left[\varphi\left(\frac{z-q_*}{\ell}\right)
      +\varphi\left(\frac{z+q_*}{\ell}\right)\right],
 \qquad V'(0)=V(0)=0 .
 \end{split}
\]
Then \(\tau\in[1.8,2.2]\) for large \(R\). The even, strongly convex function \(V\) has the following properties at both \(\bar q=\pm q_*\),
\[
 V'(\bar q)+\lambda m(\bar q)=0,\qquad
 V''(z)=s_0\quad\text{if } |z-\bar q|\le\ell . \tag{11}
\]

Now use one position \(y\) and \(n\) pairs \(x_{ji}\), and put \(X_{ji}=\nu_i x_{ji}\), \(X_j=(X_{j1},X_{j2})\). Let \(\Psi\) be a fixed smooth odd function of compact support equal to the identity on \([-1,1]\). Our potential is
\[
 U=nV(y/\sqrt n)+\tfrac12\sum_{j,i}s_i x_{ji}^2+
 \lambda\Psi(y/\sqrt n)\sum_{j=1}^n f(X_j). \tag{12}
\]
In variables \((y,(X_j)_j)\) the coupling Hessian has norm \(O_*(\lambda)\). Indeed its first diagonal entry contains an average of \(f\), the off-diagonal row contains \(n\) blocks of norm \(O_*(\lambda/\sqrt n)\), and the remaining block is diagonal by pairs with norm \(O_*(\lambda)\). Thus for large \(R\) the full Hessian in these variables lies between \(\operatorname{diag}(1.5,I/2)\) and \(\operatorname{diag}(s_0+1,2I)\). In original variables it lies between \(I\) and \(\kappa I\), since \(2\le s_i\le4R^2\). This proves admissibility globally.

## 4. Persistence for exponentially many steps

For each \(\bar q=\pm q_*\) use an initial distribution with \(y_0=\sqrt n\,\bar q\), \(p_{y,0}=0\), and \(n\) independent copies of the stationary bath in (8) at \(q=\bar q\). Use each copy's future noises also in the actual bath. All starting states are independent of future noises.

Write \(q_t=y_t/\sqrt n\), \(Y_{ji}(t)=(X_{ji}(t),p_{ji}(t))^T\). While \(|q_t-\bar q|\le\ell\), the actual bath update is (7) with \(q=q_t\). For
\[
 u_t=(\nu_0(q_t-\bar q),p_{y,t}/\sqrt n)^T,\qquad
 b_0=(As_0,h\nu_0)^T,\quad M_0=B_{s_0},
\]
the common-coordinate update in this interval is exactly
\[
 u_{t+1}=M_0u_t
 -\frac{\lambda b_0}{\nu_0}\left[n^{-1}\sum_j f(X_j(t))-m(\bar q)\right]
 +\frac{1}{\sqrt n}\xi_0(t). \tag{13}
\]
Here \(u_0=0\), \(\xi_0(t)\) are independent \(N(0,Q_{s_0})\) noises, independent of the stationary references and their driving noises. This follows directly from (11) and \(\Psi(q_t)=q_t\).

We will use
\[
 S_0=\frac1{s_0}\sum_{k\ge0}\|M_0^k b_0\|
 \ \le\ \frac{C_1 Lh}{\nu_0}, \tag{14}
\]
with a numerical \(C_1\). Indeed,
\[
 \frac{As_0+G}{h\nu_0}=a\nu_0+g/\nu_0=o(1)
\]
for sufficiently large \(N\) by (2). The exact matrix power formula in Section 2 then has \(\|J_0\|\le 2\), with \(r_0\le e^{-1/L}\) by (1). Also \(\|b_0\|\le2h\nu_0\), proving (14). In particular we can choose \(N\) large enough that
\[
 2 S_0\lambda^2 S F^2\le 1/4 . \tag{15}
\]
Indeed \(Lh\lambda^2 S F^2=O_*(1)\) independently of \(N\). Fix this \(N\) from now on.

For \(T\ge0\) let \(E_T=\max_{0\le t\le T}|q_t-\bar q|\). Suppose \(E_T\le\ell\). Denote by \(D_T\) the maximum over \(j\) and \(t\le T\), \(t\ge0\), of
\(\sum_i\|Y_{ji}(t)-Y_{ji}^{\bar q}(t)\|\), where the superscript denotes the coupled stationary copy. Variation of constants using the common initial baths gives
\[
 D_T\le\lambda SF(E_T+q_*D_T),\qquad
 D_T\le 2\lambda SF E_T.
\]
This uses \(q_tf_i(X_j)-\bar q f_i(X_j^{\bar q})=(q_t-\bar q)f_i(X_j)+\bar q(f_i(X_j)-f_i(X_j^{\bar q}))\).
Consequently, with
\[
 W_t=n^{-1}\sum_j f(X_j^{\bar q}(t))-m(\bar q),\qquad
 Z_t=\frac1{\sqrt n\,\nu_0}\sum_{k=0}^{t-1} e^TM_0^k \xi_0(t-1-k),
\]
iteration of (13) and (14)–(15) give
\[
 |q_{T+1}-\bar q|
 \le E_T/4+ S_0\lambda\max_{0\le t\le T}|W_t|+|Z_{T+1}|. \tag{16}
\]
The factor \(1/s_0\) in (14) comes from the force coefficient \(1/\nu_0\) in (13) and the conversion from \(u_t\) to \(q_t\).

At every fixed time \(t\), \(W_t\) is a centered average of \(n\) independent random variables bounded in absolute value before centering by \(F\). Hoeffding's inequality gives
\[
 \mathbb P(S_0\lambda |W_t|>\ell/4)
 \le 2\exp\left(-\frac{c n\ell^2}{S_0^2\lambda^2 F^2}\right).
\]
Also \(Z_t\) is centered Gaussian with
\[
 \operatorname{Var} Z_t\le
 \frac{C_2 L(As_0+G)}{n s_0}=\frac{O_*(1)}{n}
\]
by the same matrix bound as in (14). Since \(\ell=R^{-1/2}/[100(\log R)^{J+2N}]\), \(S_0=O_*(1)\), \(\lambda=O_*(R^{-1/2})\) and \(F=O_*(1)\), both the preceding probability and \(\mathbb P(|Z_t|>\ell/4)\) are at most
\[
 2\exp\left(-\frac{3n}{R(\log R)^D}\right)
\]
for some fixed large \(D\) and sufficiently large \(R\). These bounds use only the stationary copies and the linear noise sum. They require no conditioning on persistence.

Fix such an \(R\) and take \(H=\lfloor\exp(n/[R(\log R)^D])\rfloor\). With probability tending to one, both deviations in (16) are at most \(\ell/4\) for every \(0\le T<H\), by a union bound. Since \(E_0=0\), induction in (16) yields \(E_H\le\ell\) on this event. Thus \(q_H>0\) distinguishes the two initial laws with error tending to zero. Their TV distance after \(H\) steps tends to one.

## 5. From the two laws to a deterministic start

Write \(\mu_\pm\) for these initial laws and \(\widetilde\pi\) for the invariant law whose existence and uniqueness we now verify directly for (12). We need the following estimates in the original variables, uniformly in \(n\) for the fixed \(\kappa\),
\[
 \int\|z\|^2\,d\mu_\pm(z)\le C_\kappa n,\qquad
 \int\|z\|^2\,d\widetilde\pi(z)\le C_\kappa n. \tag{17}
\]
The first follows from the initial common coordinate and the bounded correction to the Gaussian reference in (8).

For the second, write the full update as a stable block diagonal linear map \(M_*\) plus a bounded nonlinear term and Gaussian noise. Use curvatures \(\tau,s_1,s_2\) in its linear part. By (1) each block has spectral radius at most \(e^{-1/L}\), with entries bounded uniformly for fixed \(\kappa\). Hence \(\sum_{k\ge0}\|M_*^k\|\le C_\kappa\). For example, integrate each two-by-two resolvent on a circle of radius strictly between \(e^{-1/L}\) and 1. The adjugates are uniformly bounded and the determinant moduli are bounded below by the square of the distance to the smaller disk.

The function \(V'(q)-\tau q\) is uniformly bounded by the integrated bumps in Section 3. Both \(\Psi\) and \(\Psi'\) are bounded. Thus the nonlinear term is bounded everywhere by \(C_\kappa\sqrt n\) in Euclidean norm. The Gaussian noise has \(L^2\) norm at most \(C_\kappa\sqrt n\). Start from zero and iterate the update. The triangle inequality in \(L^2\) and summability of the matrix powers give the bound \(C_\kappa\sqrt n\) on the \(L^2\) norm of the state, uniformly over all times. Thus the Cesàro averages of the laws are tight. The kernel maps bounded continuous functions to bounded continuous functions, so a weak limit of a subsequence of averages is invariant by telescoping. Lower semicontinuity gives (17). Uniqueness follows from the strictly positive Gaussian transition density. Indeed, for any two distinct invariant laws, the positive and negative parts of their difference have nonzero equal masses. After one step both parts would have everywhere positive densities, strictly decreasing the total variation norm of their difference, a contradiction.

For \(\|z\|\le n\), (17) gives \(W_2(\delta_z,\widetilde\pi)\le n+C_\kappa\sqrt n\). Each \(\mu_\pm\) gives probability \(O_\kappa(1/n)\) to the complement of this ball. If every deterministic start in the ball were within TV distance \(1/4\) of \(\widetilde\pi\) at time \(H\), convexity and the triangle inequality would give
\[
 \operatorname{TV}(\mu_+ P^H,\mu_- P^H)\le 1/2+o(1).
\]
Section 4 contradicts this. Therefore for each sufficiently large \(n\) some deterministic start in the ball has mixing time greater than \(H\) at accuracy \(1/4\), by TV monotonicity. The proposed upper bound there is \(O_\kappa(\log n)\). This contradiction proves the negative answer.
