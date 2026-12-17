# A lower bound for two-velocity zero modes

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

**Partial result for PC-90234.** We prove $J\ge119/25=4.76$ in the unrestricted plane problem, improving the lower endpoint $4.59$ of [Jiewen Wang's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2384). We give no new upper endpoint and do not reach the requested width $0.10$.

We build on Wang's [scalar inverse and change of amplitude](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/lower.md), [weighted sphere method](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/spherical.md) and [parity comparison](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/parity.md). The key here is to use **two changes of amplitude on the same fields**. The first keeps separate weights for the common and alternating parity terms in the determinant. The second removes the common diagonal at the slower speed. The diagonal costs from both tests are then compared together, frequency by frequency, with the original quadratic action. The only computer-assisted part is a certificate for explicit scalar and two-by-two inequalities in Section 6.

## 1. Setup and exact cost

On the entire $(t,X)$ plane take the [stated frame and coefficients](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/problem.md)
$$
 c_{1,2}=(13\mp\sqrt{19})/30,\quad D_j=\partial_t+i c_j\partial_X,
 \quad P(d)=B^t\operatorname{diag}(d)B .
$$
Here $B$ is an orthonormal frame of $\mathbf 1^\perp$ in $\mathbb R^3$ diagonalizing the compression of $\operatorname{diag}(.7,.4,.2)$ in increasing order. Assume $d_e,d_o\in L^2$ are real three-vectors, and $0\ne W\in L^4(\mathbb R^2;\mathbb C^2)$ satisfies
$$
 (D_jW_j)_{j=1,2}=P(d_e)\Re W+iP(d_o)\Im W
$$
in distributions. Write $p_{bj}=P(d_b)_{jj}$, $r_b=P(d_b)_{12}$ for $b=e,o$, and
$$
 h_j=(p_{ej}+p_{oj})/2,\qquad k_j=(p_{ej}-p_{oj})/2,\qquad
 q=(r_e^2+r_o^2)^{1/2},\quad Z_0=\|q\|_2^2.
$$

Thus the diagonal action on $W_j$ is $h_jW_j+k_j\bar W_j$. With $h=(h_1,h_2)^t$ and similarly $k$, the exact cost is
$$
 \mathcal A=\tfrac14\int(|d_e|^2+|d_o|^2)
 =\int(h^tMh+k^tMk)+\tfrac32Z_0,\qquad
 M=\tfrac18\begin{pmatrix}9&-3\\-3&9\end{pmatrix}. \tag{1}
$$
Indeed $\sum_i v_i^4=|v|^4/2$ on $\mathbf1^\perp$, by squaring $\sum_{i<j}v_i v_j=-|v|^2/2$. Expand on linear combinations of the columns $b_1,b_2$ of $B$. The site vectors $b_1^2,b_2^2,b_1 b_2$ (entrywise products) have Gram matrix with upper block $\left(\begin{smallmatrix}1/2&1/6\\1/6&1/2\end{smallmatrix}\right)$, last diagonal $1/6$, and remaining entries zero. Inverting it and summing the two parities gives (1).

## 2. Two inverse tests at one speed

Let $D=\partial_t+ic\partial_X$ for $c>0$, $A u=H u+K\bar u$ with $H$ complex and $K$ real, both in $L^2$. Let $\Lambda$ multiply real and imaginary parts separately by nonnegative $L^2$ functions $e,o$. All operators use the real pairing. Write
$$
 R=(D-A)^{-1}:L^{4/3}\longrightarrow L^4,\quad
 N=\|\sqrt\Lambda R\sqrt\Lambda\|_{2\to2},\qquad
 L(a,b)=\int_0^1\frac{dz}{\sqrt{[a+(1-a)z^2][b+(1-b)z^2]}} .
$$
For every $m,n>0$ we claim
$$
 \left[4\pi c\,L(1+m+n,\tfrac12+m)-\|H\|_2^2/m-\|K\|_2^2/n\right]N^2
 \le\int(e^2+o^2). \tag{2}
$$
When $K=0$ and $e=o=q$, a better test is
$$
 \left[4\pi c\,L(1+m,1+m)-\|H\|_2^2/m\right]N^2\le\int q^2. \tag{3}
$$
Equation (3) is Wang's scalar estimate with $m=\sinh^2 T$, since $L(1+m,1+m)=2T/\sinh(2T)$. We give the details together to justify (2) with a complex common diagonal.

**Sphere inequality.** We use Wang's [weighted degree inequality (7)](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/spherical.md). For a smooth nontrivial $L^4$ spinor $w=(w_1,w_2)$, with $Dw$ compactly supported and $|Dw|\le C|w|$, put $S=|w|^2$ and
$$
 (X_s,Y_s,Z_s)=\nu=\frac{(2\Re(w_1\bar w_2),2\Im(w_1\bar w_2),|w_1|^2-|w_2|^2)}S .
$$
For continuous $g\ge0$ on the unit sphere with area element $d\omega$,
$$
 c\int_{\mathbb S^2}g\,d\omega\le
 \int_{S>0}g(\nu)\,|\det(w,Dw)|^2/S^2\,dt\,dX . \tag{4}
$$
Here is the degree argument for clarity. Use $x=t,\ y=X/c,\ z=x+iy$, and $\eta=\Im(w^*dw)/S$. Up to orientation $2d\eta$ is the pullback of area: in the chart $\zeta=w_2/w_1$ it is $4\,d\Re\zeta\wedge d\Im\zeta/(1+|\zeta|^2)^2$. Projecting the derivatives perpendicular to $w$, the nonnegative square of the projection of $w_x-iw_y$ gives $|\det(w,Dw)|^2 dx\,dy/S^2\ge-2d\eta$.

Locally $Dw=G w$ with bounded $G=(Dw)w^*/S$, zero at zeros. On a small disk solve $U=I+(1/(2\pi z))*(\mathbf1_{\rm disk}G U)$ by contraction on bounded matrices. The convolution has sup norm bound proportional to disk radius times the source bound; $U$ is close to identity and continuous by local integrability and translation continuity of the kernel. It belongs locally to $W^{1,2}$ by the bounded Fourier gradient multipliers. Thus $U^{-1}w$ is holomorphic there. Holomorphic uniqueness and overlapping disks exclude open zero sets. Common zeros are isolated and locally $w=(z-p)^j V$ with $j\ge1$, $V$ nonvanishing, continuous and locally $W^{1,2}$. At infinity $w$ is holomorphic and tends to zero by the mean value inequality and $L^4$, so $w=z^{-l}(b+O(1/z))$ with $l\ge1,\ b\ne0$. In particular there are only finitely many zeros.

The map $\nu$ extends continuously in $W^{1,2}$ across the zeros and smoothly at infinity. Stokes on punctured disks gives $\int 2d\eta=-4\pi(l+\sum j)$: at a finite zero the remainder after $j\,d\arg(z-p)$ is square integrable, so its boundary integral vanishes along a sequence of shrinking circles by Cauchy–Schwarz and logarithmic divergence. At infinity $\int\eta\to-2\pi l$. Subtracting the spherical mean from a smooth $g$ makes its area form exact, so its pullback integrates to zero on the compactified plane. This follows also for the extended map by smooth approximation (mollify in charts and project to the sphere; uniform and $W^{1,2}$ convergence give $L^1$ convergence of pullbacks). Uniform approximation then covers continuous $g$. This proves (4).

**Inversion.** The free inverse $C_c$ is the above convolution after rescaling, bounded $L^{4/3}\to L^4$ by [Frank and Lieb, (1.1)](https://arxiv.org/abs/1010.5821v3) with dimension two and kernel exponent one. There is no free $L^4$ kernel by holomorphicity. First take smooth compact $H$ with $K=0$: $R f=\exp(C_c H) C_c(\exp(-C_c H)f)$, since $C_c H$ is smooth bounded. We derive (3) for this inverse before extending it.

Whenever the inverse exists, $\sqrt\Lambda R\sqrt\Lambda$ is compact for smooth compact data. Indeed $C_c A$ on $L^4$ is compact: truncate the kernel within distance $\epsilon$ for $O(\epsilon)$ norm error by Young, then restrict output to a large ball (the output tail is uniformly $O(1/|z|)$ on the unit ball). Smooth cutoffs give compact approximations. The same near-diagonal argument on $L^2$ with compactly supported weights gives compactness for $\sqrt\Lambda C_c\sqrt\Lambda$, and $R=C_c+C_c A R$ proves the assertion.

**Determinant calculation.** For $N>0$ take a pair of unit singular vectors realizing the norm. Apply $R\sqrt\Lambda$ to the right vector and $R^*\sqrt\Lambda$ to the left to obtain $u,v\in L^4$; their images by $\sqrt\Lambda$ are $N$ times the left and right vectors. Because $D^*=-\bar D$, $A^*v=\bar H v+K\bar v$ and $\Lambda$ commutes with conjugation, they satisfy
$$
 Du=Hu+K\bar u+\Lambda v/N,\qquad
 D\bar v=-H\bar v-Kv-\Lambda\bar u/N.
$$
These hold distributionally by testing the adjoint on compact test functions. For smooth compact data, localized elliptic regularity (iterate the Fourier gradient estimate with cutoffs) gives smoothness, so $w=(u,\bar v)$ qualifies for (4).

Write $\alpha=2u\bar v/S,\ \gamma=(u^2+\bar v^2)/S$. Direct expansion gives $|\alpha|^2=1-Z_s^2,\ |\gamma|^2=1-Y_s^2$ and
$$
 -\det(w,Dw)/S=H\alpha+K X_s+
 \frac{(e+o)+(e-o)\gamma}{2N} .
$$
By Cauchy–Schwarz the squared modulus is at most
$$
 \left(\frac{|H|^2}m+\frac{K^2}n+\frac{e^2+o^2}{N^2}\right)
 \left(m(1-Z_s^2)+nX_s^2+1-\tfrac12Y_s^2\right).
$$
The last factor is $aX_s^2+bY_s^2+Z_s^2$ with $a=1+m+n,\ b=1/2+m$. Its reciprocal has spherical mean $L(a,b)$: $|Z_s|$ is uniform on $[0,1]$, and the azimuthal mean of $(P\cos^2\theta+Q\sin^2\theta)^{-1}$ equals $(PQ)^{-1/2}$ by tangent substitution. Use this reciprocal for $g$ in (4). In the isotropic scalar case the determinant expression reduces to $H\alpha+q/N$; bound its square by $(|H|^2/m+q^2/N^2)(1+m(1-Z_s^2))$. This proves (2) and (3) whenever used above, with $N=0$ trivial.

**Extension to rough data.** In the smooth scalar case, (3) gives $N\le C(c,R_0)\|q\|_2$ whenever $\|H\|_2\le R_0$ by choosing $m$ large: $m L(1+m,1+m)\to\infty$ by monotone convergence. The inequality extends to all $q\ge0$ in $L^2$ by continuity of the square root into $L^4$. For unit $f,g$ in $L^{4/3}$ take $q=|f|^{2/3}+|g|^{2/3}$, so both $f/\sqrt q$ and $g/\sqrt q$ have $L^2$ norm at most one (use zero at common zeros). Then $|\langle g,Rf\rangle|\le2C(c,R_0)$. Approximating $H$ in $L^2$, the resolvent identity gives norm convergence of the inverses and the limit solves the equation. Uniqueness follows by applying the smooth inverses to $(H-H_{\rm smooth})u$ for any null solution.

For general $A$, any null solution would solve the scalar equation with $H+K\bar u/u$ in $L^2$ (ratio zero at zeros), hence vanishes. Compactness of $C_c A$ extends by approximation in $L^2$, and Fredholm inversion gives $R=(I-C_c A)^{-1}C_c$. This depends continuously on $H,K$ in $L^2$. Approximating all coefficients by smooth compact data, preserving nonnegativity of the weights, now proves (2) and (3) as stated.

## 3. The two pairs of inequalities

One useful observation applies twice. Suppose the two equations have diagonal inverses $R_j$ and each off-diagonal term is $\sqrt\Lambda E_j\sqrt\Lambda$ applied to the opposite component, with a common $\Lambda$ and pointwise real-linear contractions $E_j$. Then
$$
 \|\sqrt\Lambda W_j\|_2\le N_j\|\sqrt\Lambda W_{3-j}\|_2,\qquad N_1N_2\ge1 .
$$
Indeed if one norm vanishes, one equation is homogeneous and then both components vanish. Thus for $\rho=N_2/N_1$, $1/N_1^2\le\rho$ and $1/N_2^2\le1/\rho$. These bounds use the same ratio for **all** choices of the test weights $m,n$.

**First change (real).** Multiply both components by $e^{-\psi}$ with $\psi$ real smooth compact. Use $\Lambda=\operatorname{diag}(|r_e|,|r_o|)$ on the real and imaginary parts, and $E_j$ the diagonal signs. The diagonal terms become $H_j=h_j-D_j\psi$ and $K_j=k_j$. Write $U_j=\|H_j\|_2^2,\ B_j=\|k_j\|_2^2$. Equation (2) gives, with $\rho_1=\rho,\rho_2=1/\rho$,
$$
 4\pi c_j L(1+m+n,\tfrac12+m)
 \ \le\ U_j/m+B_j/n+\rho_j Z_0 . \tag{5}
$$

**Second change (with phase).** Start again from the original equation. Now multiply $W_j$ by $e^{-\phi-i\chi_j}$ with real smooth compact changes and **common** $\phi$. The off-diagonal action has operator norm at most $q$ since its only changes are rotations. Use $\Lambda=qI$, defining the contraction by division by $q$ where positive and zero otherwise. Absorb the conjugate term into a scalar coefficient using $\bar W_j/W_j$ for the original field (zero at zeros). The resulting complex scalar coefficient has norm at most
$$
 \|h_j-D_j(\phi+i\chi_j)\|_2+\sqrt{B_j}.
$$
We will take the first summand to zero for $j=1$ and to $\sqrt V$ for $j=2$. Equation (3) and Young's inequality give a second family with $\sigma_1=\sigma,\sigma_2=1/\sigma$ for some $\sigma>0$:
$$
 \begin{aligned}
 4\pi c_1 L(1+m,1+m)&\le B_1/m+\sigma_1 Z_0,\\
 4\pi c_2 L(1+m,1+m)&\le ((1+b)V+(1+1/b)B_2)/m+\sigma_2 Z_0,\quad b>0 .
 \end{aligned} \tag{6}
$$
Here and below we use (5) and (6) at limiting diagonal costs. This is legitimate: the diagonal coefficients converge in $L^2$ (the ratios involving the original fields are fixed), so by Section 2 the weighted inverse norms converge to finite values. Their products are at least one, hence the limits are positive and both ratios converge as well. The transformed solutions themselves need not converge.

## 4. Choosing the changes in frequency space

Use the unitary Fourier transform in $(t,X)$ at $(\xi,\eta)$, applied separately to real and imaginary parts. For nonzero frequency set
$$
 \lambda_j=\xi^2+c_j^2\eta^2,\quad x=\xi^2/\lambda_1,\quad
 r=\lambda_2/\lambda_1=x+(1-x)(c_2/c_1)^2,\quad
 R=x+(1-x)4.03558205 .
$$
Then $1\le r\le R$ and $1/r\le1/R+\epsilon$ with $\epsilon=10^{-8}$ by squaring rational bounds on $\sqrt{19}$. In this section write $u_j=\widehat h_j$, a Fourier scalar, and $u=(u_1,u_2)^t$. The two real coordinates of $D_j$ acting on a real function have symbol $i(\xi,c_j\eta)^t$; those of $D_j$ on $i$ times a real function have symbol $i(-c_j\eta,\xi)^t$.

For (5) choose $\widehat\psi=-i\xi(u_1+u_2)/[\lambda_1(1+R)]$. With $D_0=1+R,\ s=x/D_0,\ t=x/D_0^2$, expand the squared lengths of the residuals $(u_j,0)^t-i(\xi,c_j\eta)^t\widehat\psi$. This gives $U_j\le\int u^*P_j u\,d\xi\,d\eta$ with
$$
 P_1=\begin{pmatrix}1-2s+t&t-s\\t-s&t\end{pmatrix},\qquad
 P_2=\begin{pmatrix}Rt&Rt-s\\Rt-s&1-2s+Rt\end{pmatrix}.
$$
In $P_2$ we bounded the last square $rt|u_1+u_2|^2$ by using $R$ in place of $r$.

For (6), set $\widehat\phi=-i\xi u_1/\lambda_1$ and $\widehat\chi_j=i c_j\eta u_j/\lambda_j$. The latter removes the perpendicular projection of $(u_j,0)^t$. Thus the first residual vanishes and the second has squared length $\xi^2\lambda_2|u_2/\lambda_2-u_1/\lambda_1|^2$. Consequently
$$
 V=\int\frac{x}{r}|u_2-r u_1|^2\,d\xi\,d\eta
 \ \le\int u^*P_3 u\,d\xi\,d\eta,\qquad
 P_3=x\begin{pmatrix}R&-1\\-1&1/R+\epsilon\end{pmatrix}.
$$
All prescriptions have real symmetry and square-integrable gradients since the differentiated multipliers are bounded. Restricting to frequency annuli and approximating the resulting real $H^1$ functions by smooth compact functions gives the convergence used in Section 3. In particular no exponential of a rough limiting gauge is required.

## 5. A certificate on a square

Put $p=\rho/(1+\rho),\ q'=\sigma/(1+\sigma)$. The certificate covers the closed unit square in these two parameters. A row $(i,m,t,l)$ in **weights.json** means a nonnegative multiple $w=l/10^9$ of one inequality. The following list specifies its left side and the coefficients on $U_1,U_2,V,B_1,B_2$ **before** multiplying by $w$. Unlisted coefficients are zero.

* $i=0,1$: use (5) at $j=i+1$, with $n=t$. Charge $1/m$ to $U_j$, $1/t$ to $B_j$.
* $i=2$: use the first line of (6). Charge $1/m$ to $B_1$; $t=0$ is a placeholder.
* $i=3$: use the second line of (6) with $b=t$. Charge $(1+t)/m$ to $V$, $(1+1/t)/m$ to $B_2$.

Denote the summed five coefficients by $a,b,c,d,e$ (local notation), the sum of weights of each type by $w_0,\ldots,w_3$, and the weighted left side by $G$. It suffices throughout each box to prove
$$
 \begin{aligned}
 G&\ge119/25,\\
 w_0\rho+w_1/\rho+w_2\sigma+w_3/\sigma &\le3/2,\\
 M-\operatorname{diag}(d,e)&\succeq0,\\
 M-aP_1-bP_2-cP_3&\succeq0\qquad(0\le x\le1).
 \end{aligned} \tag{7}
$$
Indeed the weighted right sides are bounded by (1), by Plancherel and the simultaneous cost estimates of Section 4. This proves $\mathcal A\ge119/25$ and hence the asserted infimum bound.

## 6. Exact checks and error bounds

Run **python3 -IBS submission/verify.py** with the supplied weights. Only integer operations and rational comparisons are needed. Decimal parameters are read directly as rational numbers. The optimizer used to find the certificate is not part of the proof.

**Cover and coupling.** The empty prefix denotes the whole square. Each digit $2i+j$ selects the lower ($0$) or upper ($1$) half on the first coordinate using $i$ and on the second using $j$. The checker requires either a leaf or all four children and checks that no unused keys remain. For the coupling coefficient take the maximum separately in each coordinate, at the two endpoints: the map $u\mapsto A u/(1-u)+B(1-u)/u$ is convex for $A,B\ge0$. At 0 the coefficient $B$ must vanish, at 1 the coefficient $A$ must vanish; in each case the remaining endpoint limit is zero.

**Left sides.** We use $\pi>3.14159265$ by the alternating series in Machin's formula and
$4.35889894354<\sqrt{19}<4.35889894355$ by squaring. For $L(A,B)$ partition $[0,1]$ into 384 equal intervals. Write $v,w$ for the exact interval averages of $z^2,z^4$. Convexity of $u^{-1/2}$ on the positive axis gives the lower bound on each interval mean
$$
 [A B(1-2v+w)+(A+B)(v-w)+w]^{-1/2}.
$$
The checker rounds each lower bound down at scale $10^{11}$ using integer square root on the scaled reciprocal of the bracket, first taking its integer part. This is one-sided, with no estimate from mesh convergence.

**Matrix signs.** Use nonnegative diagonal entries and determinant for each real symmetric two-by-two matrix. For the last matrix of (7) multiply by the positive factor $R(1+R)^2$. The entries become polynomials of degree at most five, since $R$ is affine and the highest degree comes from $xR^2(1+R)^2$. Interpolate at $x=j/5$, $0\le j\le5$, in the degree-five Bernstein basis and check the six values exactly. The basis polynomials $\binom5j x^j(1-x)^{5-j}$ are nonnegative and sum to one. Thus positive semidefinite coefficient matrices suffice. If this test fails on an interval, bisect and retry on both halves. To obtain the two new coefficient arrays, repeatedly average adjacent matrices, collecting the left edge in forward order and the right edge in reverse order. This is the midpoint Bernstein subdivision identity, obtained by substituting $x=y/2$ and $x=(1+y)/2$ and expanding by the binomial theorem. Failure to certify by depth 12 is an error.

The exact replay uses **28 ratio leaves** to depth 5 and **88 frequency leaves** in total to depth 4. The minimum certified left side rounded down to six decimals is $4.763041$ and the largest coupling coefficient rounded up is $1.498097$. These checks prove (7). An optional independent calculation in **audit.py** also counts real roots in another frequency variable and compares the sphere integrals numerically; none of its floating-point tests enter the bound.

**Scope.** This is a uniform lower bound for independent parity controls on the whole plane. There is no identification of an optimizer, lattice comparison, or use of the proposal's numerical trial.
