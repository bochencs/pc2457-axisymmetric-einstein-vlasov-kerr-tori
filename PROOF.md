# Distant Vlasov tori around a slowly rotating horizon

## Statement and idea

Use unit rest mass and $G_{ab}=8\pi T_{ab}$. We construct smooth, stationary, asymptotically flat axisymmetric Einstein–Vlasov exteriors for which
\[
 \Omega_H=\epsilon>0,\qquad J_H\ne0,\qquad
 M_{\rm mat}=\frac3{20}+O(\epsilon),\qquad
 M_{\rm ADM}=\frac{23}{20}+O(\epsilon).
\]
Here $M_{\rm mat}$ is the trace-adjusted Killing integral in the question. The horizon is a connected nondegenerate Killing horizon with a smooth vacuum extension. The distribution is nonnegative, smooth, and compactly supported on the future unit mass shell over each time slice. We obtain a solution for each sufficiently small $\epsilon>0$. No continuity of this choice is needed.

The limiting fraction $3/23$ exceeds $1/10$. Motivated in part by separated multi-shell constructions in spherical symmetry ([Andréasson, `arXiv:2102.08170`](https://arxiv.org/abs/2102.08170)), we fix the sum of the Euclidean normalizations first and move a **finite** collection of tori to large radii around a slowly rotating horizon. On the scale of a torus, all the inner tori act almost as a point mass, and the outer ones contribute little even to the value of the potential. Each torus has small individual mass. This yields a convex set of potentials invariant under solving the field equations with the old sources. The entire support moves out as $\epsilon$ decreases. Local convergence toward vacuum near the hole is compatible with a finite change in the mass at infinity.

## 1. Unknowns and field equations

In mass-one Schwarzschild units put
\[
 y=\log(2r),\quad 0<y<∞,\quad 0<\theta<\pi,\quad
 R_0=1+\cosh y,\quad N_0=\tanh(y/2),\quad \sigma_0=\sinh y\sin\theta .
\]
Here $r$ is an isotropic coordinate radius and $\phi$ has period $2\pi$. Use
\[
 \begin{split}
 g&=-N^2dt^2+X(d\phi-Wdt)^2+e^{2q}(dy^2+d\theta^2),\\
 N&=N_0 e^u,\quad \nu=\log N,\quad \sigma=\sigma_0e^b,\quad
 X=\sigma^2/N^2,\quad \lambda=\tfrac12\log X,\quad
 q=\log R_0-u+s .
 \end{split}                                                     \tag{1}
\]
Thus $\sqrt X=R_0\sin\theta\, e^{b-u}$. The four zero perturbations give Schwarzschild. Denote the slice normal by $n=(\partial_t+W\partial_\phi)/N$. Use orthonormal spatial momentum $v=(v_y,v_\theta,v_\phi)$ and $p^0=(1+|v|^2)^{1/2}$. The two Killing first integrals for future geodesics are
\[
 L=\sqrt X v_\phi,\qquad E=Np^0+WL .
\]
For a distribution depending on the meridional momenta through their squared norm put
\[
 \rho=\int fp^0\,dv,\qquad
 p=\int f v_y^2/p^0\,dv=\int f v_\theta^2/p^0\,dv,\quad
 P=\int f v_\phi^2/p^0\,dv,\qquad j=\int f v_\phi\,dv .
\]
In particular $T(n,e_\phi)=-j$ and $\operatorname{tr}_g T=-\rho+2p+P$.

All strip derivatives below are flat. Define
\[
 D_d=\Delta+(d-2)(\coth y\,\partial_y+\cot\theta\,\partial_\theta),\qquad
 D_W=D_5-4\operatorname{csch}y\,\partial_y,\qquad
 Q=X N^{-2}|\nabla W|^2 .
\]
Solve
\[
\begin{aligned}
 D_4 b &= 16\pi e^{2q}p-|\nabla b|^2,\\
 D_3 u &= 4\pi e^{2q}(\rho+2p+P)+Q/2-\nabla b\cdot\nabla\nu,\\
 D_W W &= -(3\nabla b-4\nabla u)\cdot\nabla W-16\pi e^{2q}(N^2/\sigma)j,\\
 \Delta s &= -2\operatorname{csch}y\,u_y-|\nabla u|^2+8\pi e^{2q}P+3Q/4 .
\end{aligned}                                                       \tag{2}
\]
All perturbations decay at infinity. At $y=0$ impose evenness, with $W(0,\theta)=\Omega=\epsilon$. At either axis take $u,b,W$ even in angular distance and prescribe $s=b$. Evenness of $s$ there will follow.

**Derivation.** Write $G$ for the $(t,\phi)$ metric block and $A_i=G^{-1}\partial_iG$ for $i=y,\theta$. The mixed-index Ricci block is
$-(2\sigma e^{2q})^{-1}\partial_i(\sigma A_i)$ with summation. The base Ricci components are
\[
 R_{ik}=-\delta_{ik}\Delta q-\operatorname{Hess}^{e^{2q}\delta}_{ik}\log\sigma
 -\nu_i\nu_k-\lambda_i\lambda_k+\tfrac12 X N^{-2}W_iW_k .
                                                               \tag{3}
\]
These follow by inserting the block Christoffel symbols $\Gamma^i_{AB}=-e^{-2q}\partial_iG_{AB}/2$, $\Gamma^A_{iB}=(A_i)^A{}_B/2$ and the two-dimensional conformal connection. All base-orbit Ricci components vanish. In the block, the trace, the $t,\phi$ component and the $t,t$ component plus $W$ times the $t,\phi$ component determine all entries by symmetry. Use
\[
 (A_i)^t{}_\phi=XW_i/N^2,\quad (A_i)^t{}_t+W(A_i)^t{}_\phi=2\nu_i,
 \quad T^t{}_\phi=\sqrt X j/N,\quad T^t{}_t+WT^t{}_\phi=-\rho .
\]
The trace gives $\Delta\sigma=16\pi e^{2q}\sigma p$. The lapse equation before subtraction has left side $\Delta\nu+\nabla\log\sigma\cdot\nabla\nu$. The rotation equation uses divergence weight $\sigma^3N^{-4}$. Combining these with $R_{yy}+R_{\theta\theta}=8\pi e^{2q}(\rho-P)$ gives
$\Delta(q+\nu)+|\nabla\nu|^2=8\pi e^{2q}P+3Q/4$.
Subtracting the background and using $(\log N_0)'=\operatorname{csch}y$ gives (2). The two remaining trace-free equations are verified in §6.

## 2. Linear inverses and uniformity of the constants

Put
\[
 \psi=(2/R_0)^3,\quad D=1-\psi,\quad W=\Omega(\psi+Dz).
\]
Indeed $H=\sinh^3 y\,N_0^{-4}$ has $H\psi'=-24$, so $D_W\psi=D_W D=0$. For $z$ the operator after division by $\Omega D$ is
\[
 \mathcal L=\partial_y^2+\frac{(HD^2)'}{HD^2}\partial_y+
                   \partial_\theta^2+3\cot\theta\,\partial_\theta .       \tag{4}
\]
Here $D=3y^2/4+O(y^4)$. The right side after division is regular in the vacuum collar, as shown in §4.

Fix $0<\alpha<1$, for instance $1/2$. On $I_m=[m,m+1]\times[0,\pi]$, $m=0,1,\ldots$, use the ordinary $C^{k,\alpha}$ norm of profiles. For a weight $w$ let $\|h\|_{k,w}$ be the supremum of these norms divided by $w(m)$. Use
\[
 w(y)=\exp[-3(y-Y)_+/4],\qquad v_*(y)=\exp(-5y/2),\qquad Y\ge1 .
\]
Local estimates on slightly larger slabs have comparable constants.

For $D_3,D_4,\mathcal L$ the angular operators are the polar Laplacians on $S^2,S^3,S^4$. At $y=0$ the radial variables lift respectively to dimensions $2,3,4$, since the coefficients are $k/y$ plus a smooth odd function with $k=1,2,3$. The last assertion follows from $HD^2\sim c y^3$ with a smooth even unit after extracting $y^3$. These are ordinary elliptic problems on products, including the corners. For an even $C^{2,\alpha}$ profile the Hessian of its radial lift involves $f_r/r=\int_0^1 f_{rr}(tr)\,dt$ and $(f_{rr}-f_r/r)$ times angular factors. The latter coefficient is $O(r^\alpha)$, so factoring the bounded angular terms preserves the Hölder bound by comparing separation with radius. Mixed derivatives have the same property since each odd derivative vanishes on its reflection face. This proves equivalence of the stated norms with lifted norms. The higher-order version follows by subtracting the Taylor polynomial in the radial variable and estimating the remainder on annuli of radius comparable to the distance to the face, also for each mixed derivative. Apply the argument successively at the two faces.

For $D_d$, $d=3,4$, the unique decaying even solution with source $F$ satisfies
\[
 \|h\|_{2,w}\le C\left(\|F\|_{0,w}
          +\sum_{m\ge0}\|F\|_{C^0(I_m)}\right).                         \tag{5}
\]
For $\mathcal L$ the bound is $C\|F\|_{0,v_*}$ in norm $\|\cdot\|_{2,v_*}$. The constants are independent of $Y$. To prove these claims let $J=\sinh^{d-2}y$ or $HD^2$ respectively. For a radial majorant $M$ of $|F|$ use
\[
 B(y)=\int_y^{∞}\frac1{J(t)}\int_0^t J(x)M(x)\,dx\,dt .                 \tag{6}
\]
One can smooth slab bounds by a partition of unity on overlapping intervals. This barrier has source $-M$. For $0<x<1$, $J(x)\int_x^{∞}J^{-1}$ is bounded by the power behavior at zero, including $x|\log x|$ when $k=1$. For $x\ge1$, $J$ is comparable to $e^{kx}$. Interchanging integration bounds $B$ by a constant times the integral of $M$ above $y$ plus its convolution below $y$ with $e^{-k(y-x)}$. For $y>Y$ split the convolution at $Y$ and use $3/4<k$. For (4) use $5/2<3$ from $Y=0$. This proves the weighted sup bounds. With only bounded sources the same argument and interior $W^{2,l}$ estimates give a $C^{1,\alpha}$ bound with the sup slab norms on the right of (5) in place of Hölder norms. Take $l$ larger than the lifted dimension divided by $1-\alpha$ and use Sobolev embedding.

For existence solve the lifted Dirichlet problems on a finite radial ball times the sphere with zero outer value by ordinary elliptic Dirichlet theory. The lifted lower-order radial drift after subtracting $k/y$ is smooth at zero. Uniqueness gives the symmetries. Exhaust by these balls, using (6), local Schauder estimates and subsequences. At large $y$ use intervals times the angular sphere with bounded coefficients. Uniqueness on the end follows by comparison as the outer radius tends to infinity. This proves (5) and the rotation estimate.

For $\Delta s=F$ with even extension across $y=0$ and side data $d_0,d_\pi$ use
\[
 \|s\|_{2,w}\le C\big(\|F\|_{0,w}+\|d_0\|_{2,w}+\|d_\pi\|_{2,w}\big).     \tag{7}
\]
Reflect in $y$, then use the positive barrier $w(|y|)\cos(c(\theta-\pi/2))$, $3/4<c<1$. Its negative Laplacian dominates a positive multiple of $w$, including favorable jumps at $\pm Y$. Subtract a linear angular interpolation of the data to get zero sides, exhaust by rectangles with zero boundary values, and apply local flat boundary estimates away from the distant ends. Reflection in $y$ involves no corner boundary estimate. Comparison gives uniqueness.

## 3. A distribution with adjustable normalization

To avoid confusion with the normal $n$, use $k$ for the number of tori. Fix $k$ large, then $A>2000$ large, and set
\[
 \mu=\frac3{20k},\qquad R_i=A^{i-1}/\epsilon,\quad
 x=r/R_i,\quad a_i=(i-1)\mu,\quad 1\le i\le k .
\]
The choices of $k,A$ will be made in §5 using estimates independent of them. All limits in $\epsilon$ thereafter hold with $k,A$ fixed. Use $Y=\log(40R_k)$ in §2. The input fields obey the small norm bounds of §4 and
\[
 |R_i u+a_i/x|\le 1/20\quad (1/20\le x\le 20).                       \tag{8}
\]
Choose $0\le\eta\le1$ smooth, supported in $[.05,20]$ and one on $[.06,18]$. Choose a smooth nonnegative bump $F(e,l)$ even in $l$, supported compactly in
\[
 -.30<e<-.20,\qquad .50<|l|<.80,
\]
positive near $(-.25,\pm .65)$. Write $\mathbf r$ for the Euclidean spherical coordinates interpreted in Cartesian space. Define
\[
 f_i=c_i R_i^{-3/2}\eta(x)F\left(R_i(E-1),L/\sqrt{R_i}\right),\qquad
 f=\sum_i f_i,\qquad \int \rho_i\,d^3\mathbf r=\mu .                  \tag{9}
\]
The last equation sets one positive constant $c_i$ per torus for the input metric. This Euclidean normalization is a device for the fixed point. We evaluate the proper Killing integral separately.

**Uniform support and transport.** On the $i$th annulus $N=1+O(1/R_i)$ by (8), $\sqrt X/R_i=x\sin\theta(1+o(1))$, and $W=O(\epsilon R_i^{-5/2})$ by the representation preceding (4) and the norm bounds below. The bound on $L$ gives $|WL|=O(\epsilon R_i^{-2})$. Thus on the support of the bump, $p^0=1+O(1/R_i)$ and $V=\sqrt{R_i}v$ is bounded by a universal constant. Uniformly for bounded $V$,
\[
 e=R_i(E-1)=|V|^2/2-1/x+R_i u+o(1),\qquad
 l=L/\sqrt{R_i}=x\sin\theta\,V_\phi(1+o(1)).                        \tag{10}
\]
In particular $|x\sin\theta\,V_\phi|\ge.49$ on support for small $\epsilon$, so there is a common vacuum cone at both axes. Allow an absolute $.01$ error in the energy expansion. For $x\le.06$ on the annulus the energy is at least $.49^2/(2x^2)-1.15/x-.06>0$. For $x\ge18$ it is at least $-1.15/x-.06>-.20$. This proves vanishing on both transitions of $\eta$ with a strict margin. Consequently the transport derivative of (9) vanishes identically. The derivatives of $E,L$ along the geodesic flow are zero, and the derivative of the radial cutoff is multiplied by zero. This argument applies to the very metric used in (9), without assuming a third integral or separability.

**Size and regularity of the moments.** For $x$ near one and $\theta$ near $\pi/2$ change variables from $(K,V_\phi)$ to $(e,l)$, with $K=(V_y^2+V_\theta^2)/2$. The velocity volume after meridional angular integration is $2\pi\,dK\,dV_\phi$. The Jacobian is $(N/p^0)(\sqrt X/R_i)$, uniformly positive and bounded there. At $x=1,\theta=\pi/2$, to leading order the target $(e,l)=(-.25,.65)$ requires
\[
 K=.75+a_i-d-.65^2/2,\qquad d=R_i u+a_i,\quad |d|\le.05 .
\]
This lies between $.4$ and $.8$. Uniformly on a fixed small neighborhood of the equator, radius and target momenta the inverse still exists with $K>0$. Indeed solve $V_\phi=lR_i/\sqrt X$ first and then use $p^0=(1+e/R_i-W\sqrt{R_i}l)/N$ to compute $K$. The error control in (8) suffices throughout the neighborhood. Thus the integral in (9) with $c_i=1$ is bounded above and below by positive universal constants, since the factors $R_i^{-3/2}$ from the ansatz and velocity change cancel $R_i^3$ in spatial volume. In particular
\[
 c\mu\le c_i\le C\mu,\quad
 0\le\rho_i\le C\mu R_i^{-3},\qquad
 0\le p_i+P_i\le C\mu R_i^{-4},\qquad
 j_i=W J_i,\quad |J_i|\le C\mu R_i^{-2}.                              \tag{11}
\]
For the last assertion hold $c_i$ and the other fields fixed and integrate the derivative in $W$ from zero to $W$. The moment vanishes at zero by parity, and differentiation of $e$ costs $R_i L=O(R_i^{3/2})$, with $v_\phi=O(R_i^{-1/2})$. All support bounds hold with $W$ replaced by $tW$, $0\le t\le1$, also on the support of bump derivatives.

The sup constants in (11) are independent of $k,A$ and of the norm constants once $\epsilon$ is sufficiently small for those choices. The same bounds in slab $C^{0,\alpha}$ hold with constants allowed to depend on $k,A$ and the input bound on $\|u\|_{1,w}/\epsilon$. To see this, integrate in bounded $V$ variables. Differentiating $e$ in strip coordinates involves $R_i\nabla u$, bounded by $A^{i-1}\|u\|_{1,w}/\epsilon$, and derivatives of $R_i^{3/2}W$, which tend uniformly to zero. The terms from $N_0$ have bounded scaled derivatives. Derivatives of $\sqrt X/R_i$ are bounded, and $c_i$ is spatially constant. The same reasoning applies to the integral defining $J_i$. This also gives continuity of all these expressions, including the normalizations, under local $C^2$ convergence for fixed parameters.

## 4. The invariant bounds

For inputs $u,b,s,z$ require (8), evenness at $y=0$ for all four, angular evenness for $u,b,z$, and
\[
 \begin{aligned}
 \|u\|_{1,w}&\le C_1\epsilon,& \|u\|_{2,w}&\le C_2\epsilon,\\
 \|b\|_{2,w}&\le C_b\epsilon^2,& \|s\|_{2,w}&\le C_s\epsilon,&
 \|z\|_{2,v_*}&\le C_z\epsilon .
 \end{aligned}                                                        \tag{12}
\]
Only first normal derivatives must vanish for even $C^{2,\alpha}$ extension. No axis condition on $s$ is needed for inputs, since these are coefficient profiles and the matter is away from both axes. The set is convex. For a seed take $u=-a_i/r$ on each annulus using rescaled smooth cutoffs supported in $.025<x<40$, equal to one on the whole annulus, and set other fields to zero. These enlarged annuli are disjoint. This satisfies all bounds for sufficiently large $C_1,C_2$.

Compute all right sides of (2) from the inputs and (9). For the new $z$ use (4) with the third right side divided by $\Omega D$. For the new $s$ use input $b$ as axis data. Use the linear solutions of §2. No part of this map uses the unknown output inside a source.

Here are the estimates in the order of choosing the constants. Constants implicit in lower-order errors may depend on **all** the fixed norm constants. The leading coefficients are independent of those still to be chosen. In particular $Y=O_{k,A}(1+|\log\epsilon|)$, so extra factors $1+Y$ on terms with a spare power of $\epsilon$ are harmless.

1. In the $u$ equation isolate $4\pi r^2\rho$. Its sum of slab sup norms is at most $C(k,A)\epsilon$ by (11), since the annuli occupy at most $k(2+\log 400)$ slabs up to rounding. Its weighted sup is bounded by the same quantity. The rest has weighted $C^{0,\alpha}$ norm $O(\epsilon^2)$ and sum of slab sup norms $O((1+Y)\epsilon^2)$. Indeed $e^{2q}/r^2=1+O(\epsilon)$ in slab $C^{0,\alpha}$ on support. The pressure terms use (11). Near zero $b_y\operatorname{csch}y$ is controlled by $\|b\|_{2,w}$ by division of the odd derivative by $y$. Away from zero the coefficient decays. The product $\nabla b\cdot\nabla u$ is $O(\epsilon^3 w^2)$. The term $Q$ is $O(\epsilon^2 e^{-3y})$ for $y\ge1$, since $X/N^2=O(e^{2y})$ and the first derivatives of $W$ are $O(\epsilon e^{-5y/2})$. Near zero use $W=\Omega+y^2\chi$ with even $\chi=O(\epsilon)$ in $C^{2,\alpha}$, so $W_y/y=2\chi+y\chi_y$ and $W_\theta/y=y\chi_\theta$ are regular. All bounds here hold in the indicated slab norms.
2. Use the $C^{1,\alpha}$ estimate following (6) on the preceding sup bounds to choose $C_1$ strictly above the leading constant and the seed bound. With $C_1$ fixed, (11) gives a $C^{0,\alpha}$ bound on the leading source by $C(k,A,C_1)\epsilon$. Use (5) to choose $C_2$ with slack, also accommodating the seed. This two-step estimate avoids requiring the scaled density to be a contraction in $u$.
3. For $b$ the pressure source has weighted $C^{0,\alpha}$ bound and sum of slab sup bounds at most $C(k,A,C_1)\epsilon^2$ by (11). Its factor $e^{2q}/r^2$ is bounded by a fixed constant for small $\epsilon$. The gradient square contributes $O((1+Y)\epsilon^4)$ to (5). Choose $C_b$.
4. For $s$ the linear term in $u_y$ costs at most $C C_2\epsilon$ in the source norm of (7), using the odd derivative at zero. All other sources and the side values cost $O(\epsilon^2)$ there. Choose $C_s$.
5. For $z$ the drift after division is bounded in $C^{0,\alpha}$ on each slab by
\[
 C(C_2\epsilon+C_b\epsilon^2)(1+C_z\epsilon)v_*(m).
\]
Indeed near zero the radial term contains $(3b_y-4u_y)/y$ times a bounded multiple of $W_y/(\Omega y)$ and $W_\theta/(\Omega D)=z_\theta$. Elsewhere $D$ is bounded below and $\psi$ decays as $e^{-3y}$. The matter term contains $e^{2q}N^2/\sigma=O(R_i)$ on support, $J_i=O(\mu R_i^{-2})$, and $(\psi+Dz)/D=O((1+C_z\epsilon)v_*)$. The vacuum cone justifies the division by $\sin\theta$ with uniform constants. Thus its weighted source norm is at most $C(k,A,C_1)\epsilon(1+C_z\epsilon)$. Apply (4)–(6) to choose $C_z$.

Take $\epsilon$ sufficiently small after choosing all five constants. This proves invariance of (12).

## 5. Preservation of the potential on every torus

Extend the Euclidean density by zero through the inner ball and put
\[
 U(\mathbf r)=-\int\frac{\rho(\mathbf r')}{|\mathbf r-\mathbf r'|}\,d^3\mathbf r'.
\]
By (11) the density has sup norm $O(\epsilon^3)$ and total integral $3/20$. Splitting the gradient integral at distance $\epsilon^{-1}$ gives $|\nabla_{\mathbf r}U|\le C\epsilon^2$. Near the origin the support distance is at least $.05/\epsilon-O(1)$, so the second derivatives there are $O(\epsilon^3)$. Modify $U$ to be $U(0)$ for $r\le1$ with a fixed smooth transition back to $U$ by $r=3$. This changes the function by $O(\epsilon^2)$ in $C^2$ on that fixed region. Denote the result by $\widetilde U$. It is even at the horizon and regular on the axes.

For $r\ge3$, the flat three-dimensional Laplacian in log radius gives
\[
 D_3\widetilde U=4\pi r^2\rho+(\coth y-1)\partial_y U .
\]
The error here is $O(\epsilon^2 e^{-y})$ by the gradient bound. On the fixed transition it is $O(\epsilon^2)$, also at the axes by angular regularity. Comparison by (6) with the residual from §4 yields
\[
 \sup |u_{\rm new}-\widetilde U|\le C(1+Y)\epsilon^2=o(\epsilon).        \tag{13}
\]
In particular the scaled error on all the annuli is $o(1)$ for each fixed $k,A$, even when $A^{k-1}$ is very large.

At $\mathbf r=R_i\mathbf x$ let $x=|\mathbf x|\in[.05,20]$. Split the integral for $R_i U$ into three groups.

* For $j<i$, $|\mathbf r'|/R_i\le20/A$. The difference from replacing the kernel by $1/x$ is bounded by $(20/A)/[x(x-20/A)]$ by the triangle inequality. The total mass of these terms is exactly $a_i$.
* For $j>i$ the kernel is at most $1/(.05 A-20)$. Their mass is bounded by $3/20$.
* On the torus's own annulus, $R_i^3\rho_i\le C\mu$. The translated integration region is inside a ball of radius $40$. Integrating the reciprocal distance there bounds the self potential by $3200\pi C\mu$.

Consequently
\[
 |R_i U+a_i/x|\le C_{\rm self}\mu+C_{\rm far}/A
\]
with universal constants for the chosen bump and cutoffs. Choose $k$ so the first term is less than $.01$, then $A>2000$ so the second is less than $.02$. Now choose the constants of §4 and finally $\epsilon$ so small that (13) contributes less than $.01$ after multiplication by every $R_i$. This gives (8) with slack. The order of choices entails no uniformity in the number of tori for the elliptic estimates.

**Fixed point.** For each such $\epsilon$ use the locally convex topology of local $C^2$ convergence of the four profiles on the closed strip. The input set is nonempty, convex and compact by diagonal Arzelà–Ascoli and preservation of all inequalities, including the Hölder bounds, on passing to a local limit. The topology is metrizable. The map is continuous. In fact local input convergence implies local uniform convergence of all sources including the quotients at the lifted faces by the integral formula for an odd derivative divided by its argument. The matter integrals involve only fixed compact regions for fixed $\epsilon$. Every subsequence of outputs has a convergent subsubsequence, and the limit solves the corresponding linear problems and decays by (12). Their uniqueness identifies it. The Schauder–Tychonoff fixed point theorem now yields a solution of (2), (8)–(12) in which the particles and the sources use the same metric.

## 6. Regularity and the two remaining Einstein equations

First obtain smoothness of the profiles up to the faces. In the interior this follows by ordinary elliptic bootstrapping. The velocity integrals are smooth functions of the local fields with fixed normalization constants and locally bounded integration domains. Near either axis and near the horizon the matter vanishes. There $D_4 e^b=0$, so $b$ is smooth by the lifts. Suppose $u,z$ are $C^{l,\alpha}$, $l\ge2$. The terms in $Q$ use only first derivatives of $z$ and smooth factors, by $W_y/y=\Omega[(\psi'+D'z)/y+(D/y)z_y]$. Thus the lifted $u$ problem gains one derivative. The divided drift in (4) uses $u_y/y$ near zero, now $C^{l-1,\alpha}$, so $z$ gains one derivative as well. All angular products of odd derivatives are even. Iteration gives smooth even profiles through the corners. Finally the $s$ problem has smooth data and source by even reflection in $y$ and flat Dirichlet regularity. At this stage its angular derivatives are one-sided.

Let
\[
 H_{ab}=R_{ab}-8\pi(T_{ab}-g_{ab}\operatorname{tr}_g T/2).
\]
Only its meridional block remains, with $H_{\theta\theta}=-H_{yy}$. Conservation of stress follows by integrating the geodesic transport equation against momentum with the invariant mass-shell measure, with no boundary term in velocity because of compact support. The contracted Bianchi identity and vanishing trace of $H$ therefore imply $\nabla^a H_{ab}=0$. In coordinates the volume factor is $\sigma e^{2q}$, raising a base index contributes $e^{-2q}$, and contraction with $\partial_i g$ vanishes by the base trace. Thus for $A_0=\sigma H_{yy}$ and $B_0=\sigma H_{y\theta}$,
\[
 \partial_y A_0=-\partial_\theta B_0,\qquad
 \partial_\theta A_0=\partial_y B_0 .                                  \tag{14}
\]

For clarity about the corners, put $h=q+\nu=\log\sinh y+s$ and $\ell=\log\sigma$. By (3) the trace-free base tensor equals the flat trace-free part of
\[
 -\sigma_{ik}/\sigma+h_i\ell_k+h_k\ell_i
       -2\nu_i\nu_k+\tfrac12 X N^{-2}W_iW_k.
\]
The matter part is isotropic on this plane. Subtract the zero background residual. In $H_{yy}$ and $H_{y\theta}$ respectively the only possibly unbounded terms are
\[
\begin{aligned}
 &\coth y\,s_y-2\operatorname{csch}y\,u_y+\cot\theta\,(b_\theta-s_\theta),\\
 &\cot\theta\,(s_y-b_y)+\coth y\,s_\theta-2\operatorname{csch}y\,u_\theta .
\end{aligned}                                                         \tag{15}
\]
The other terms are bounded at both faces, including the rotation products. Multiplication by $\sigma$ gives continuous boundary values even at their intersections. Evenness in $y$ gives $A_0=0$ at $y=0$. The side data $s=b$ give $B_0=0$ at both axes. At large $y$, (12), (15) and the factor $\sin\theta$ in $\sigma$ give $|A_0|+|B_0|\le C e^{y/4}$, uniformly in $\theta$, with constants for the fixed solution.

Reflect $A_0$ oddly and $B_0$ evenly in $y$ by the Schwarz reflection principle for (14). The harmonic function $B_0$ on the full strip is zero on the sides. On $|y|\le T$ compare its absolute value with
\[
 C e^{T/4}\frac{\cosh(y/2)}{\cosh(T/2)}
              \cos((\theta-\pi/2)/2)
\]
using a large enough fixed $C$. Let $T$ tend to infinity. Then $B_0=0$ and (14) makes $A_0$ constant, hence zero. This proves the full Einstein equations.

Taking the limits of (15) now yields $s_\theta=0$ at the axes and $s_\theta=2u_\theta$ at the horizon. The $s$ source is even near the axes, so its zero normal derivative permits smooth even reflection there by elliptic regularity. Since $X/(\sin^2\theta\, e^{2q})=e^{2(b-s)}$ equals one on both axes, the polar metric extends smoothly there with no angle defect. Indeed the even difference from one is divisible by the square of angular distance, and $X\,d\phi$ is regular as a one-form. At $y=0$,
\[
 \kappa=e^{-q}N_y=\tfrac14 e^{2u-s}
\]
is positive and independent of $\theta$.

## 7. The horizon and its rotation

Use the corotating angle $\phi'=\phi-\Omega t$ and let $\xi=\partial_t+\Omega\partial_\phi$ in the original coordinates. At the neck $W-\Omega=O(y^2)$ and $e^{2q}-(N/(\kappa y))^2=O(y^2)$ with smooth even coefficients. In $Z=y\cosh(\kappa t)$, $T=y\sinh(\kappa t)$ the combination $dy^2-\kappa^2y^2dt^2$ is $dZ^2-dT^2$, and $y^2 dt=(Z\,dT-T\,dZ)/\kappa$. These formulas give a regular one-sided limit at the bifurcation surface. The following additional argument ensures a vacuum extension across it.

On the $t=0$ slice double a **vacuum** collar of $y=0$. Extend $N$ as a signed odd function, and extend $X,q,W$ evenly. In the convention $K=(\mathcal L_\beta g_{\rm space}-\partial_t g_{\rm space})/(2N)$ with $\beta=-W\partial_\phi$, the only nonzero components up to symmetry are
\[
 K_{i\phi}=-X W_i/(2N),\qquad i=y,\theta .
\]
They are smooth by $W-\Omega=y^2\chi$ and axis regularity. Reflection pulls $K$ back to $-K$, so both vacuum constraints extend, including the central sphere by continuity. The two pairs of Killing initial data
\[
 (N,(\Omega-W)\partial_\phi),\qquad (0,\partial_\phi)
\]
satisfy the vacuum Killing initial data equations on both halves. For the first, reflection changes the signs of $K,N$ together and preserves the shift. In the first equation $\mathcal L_{(\Omega-W)\partial_\phi}g_{\rm space}=2NK$ both sides are unchanged, and in the evolution equation for $K$ both sides change sign. The second pair generates rotations of both spatial tensors. The equations hold at the central sphere by smoothness.

Apply local smooth vacuum Cauchy existence and the vacuum Killing initial data extension theorem, as in [Beig and Chruściel, §2, Case 2](https://arxiv.org/abs/gr-qc/9604040). The resulting two Killing fields commute by axial invariance of the data and uniqueness. The first vanishes on the central sphere and has differential a boost of magnitude $\kappa$ on the normal two-plane, since its tangential derivatives there vanish and its outward lapse derivative is $\kappa$. Exponentiating the two null normals thus produces null Killing horizons with that sphere as bifurcation surface.

Here are details of the collar identification. Choose smooth future null normal frames from the unit normal of the slice and its outward spatial normal on the sphere. In their normal exponential coordinates $(U,V,a)$, with $a$ on the sphere, the isometry generated by $\xi$ acts by
\[
 (U,V,a)\longmapsto(e^{-\kappa t}U,e^{\kappa t}V,a).
\]
This follows by equivariance of the exponential map. The right side of the initial slice has $U=-c(a)y+O(y^2)$ and $V=d(a)y+O(y^2)$ with $c,d>0$. Thus $(\sqrt{-UV},a)$ restricts to a collar diffeomorphism after shrinking uniformly by compactness. Flow from this slice identifies the right wedge locally with the given exterior. The spatial metric and lapse and shift of the Killing flow agree at time zero, and stationarity determines the metric along the flow. For a full future collar take $v_H=\kappa^{-1}\log V$, $\tau=-UV$ near a small fixed $V>0$. The coefficients are independent of $v_H$ and so extend for all real $v_H$ on $|\tau|<\delta$. They agree on $\tau>0$ with the original exterior by the flow identification, since the intervening boost orbits stay within the local rectangle when relating the slice to that section. This glues a vacuum band on the black hole side without prescribing an arbitrary continuation of smooth coefficients. The distribution extends there by zero.

The future branch $U=0,V>0$ is one-way. Choose the signs so that the raised normal of $U$ there is past null. Future causal curves have nonnegative $dU$ on the horizon and cannot cross from $U>0$ to $U<0$. Locally this follows also by normalizing causal vectors with a smooth time function, then using the smooth cone field to bound $dU/dt_{\rm loc}\ge-C|U|$ near the branch. Every exterior point can signal to arbitrarily large radius, taking $d\theta=0$, $d\phi=Wdt$ and $dy/dt=cNe^{-q}$ with $0<c<1$, then escaping through the asymptotically flat end. We justify access to future null infinity from that end below. No extension to a maximal interior is required.

Finally $W_{yy}(0,\theta)=-(3/2)\Omega(1-z(0,\theta))$ has strict sign by (12). On the bifurcation sphere $K_{y\phi}=-X W_{yy}/(2N_y)$ is therefore strictly positive off the poles. With the orientation corresponding to this convention the angular momentum is
\[
 J_H=\frac1{8\pi}\int_{S_H} K_{y\phi} e^{-q}\,dA >0 .
\]
More precisely $J_H=4\epsilon+O(\epsilon^2)$, since $X=4\sin^2\theta(1+O(\epsilon))$, $N_y=\tfrac12+O(\epsilon)$, $e^{-q}=\tfrac12+O(\epsilon)$ and $dA=4(1+O(\epsilon))\,d\omega$ there, with $d\omega$ unit sphere measure.

## 8. Infinity and the Komar balance

For each fixed solution (12) already gives decay faster than $r^{-1/2}$. We sharpen this to justify the mass comparison directly. On the vacuum end $D_4(e^b-1)=0$. Compare with a multiple of $\int_y^{∞}\sinh^{-2}t\,dt$ to obtain $b=O(e^{-2y})$. These and subsequent decay bounds carry two strip derivatives by the slab estimates. On the vacuum end the equations also give the corresponding estimates to any fixed higher order by induction on translated slabs using the sphere lifts and the side estimates for $s$. In this induction each product in (2) uses at most first derivatives with smooth coefficients on the slabs, and the growth of $X/N^2$ is absorbed by the two decaying rotation factors. The equations for $u,b,W$ there are independent of $s$. Thus $D_3u=O(e^{-11y/4})$ from (2), using the still weaker $O(e^{-3y/4})$ bound on $\nabla u$ in its product with $\nabla b$, while $D_W W=O(e^{-(5/2+3/4)y})$. The radial integral (6) on the end with the inner boundary value controlled by a multiple of $\int_y^{∞}J^{-1}$ gives
\[
 u=O(e^{-y}),\qquad W=O(e^{-3y}).
\]
For the second bound use $J=H$ away from zero. In both cases the source decays faster than the inverse radial weight at infinity.

Now $h_*=s-b$ vanishes at the axes and $\Delta h_*=O(e^{-2y})$. To track a possible first angular mode, set $t_*=y-Y_0$ for a fixed large $Y_0$ on the vacuum end. Sine coefficients solve $h_l''-l^2h_l=F_l$ with $|F_l(t_*)|\le C e^{-2t_*}$. Besides the decaying extension $h_l(0)e^{-lt_*}$ of the initial values, use the half-line kernel
\[
 -\frac{e^{-l|t_*-x|}-e^{-l(t_*+x)}}{2l}.
\]
For $l=1$ the integral is a constant times $e^{-t_*}$ plus $O(e^{-2t_*})$, by splitting at $x=t_*$. For $l=2$ it is $O((1+t_*)e^{-2t_*})$. For $l>2$ the bound is $C e^{-2t_*}/[l(l-2)]$ by integration on the two subintervals. These bounds are summable and the homogeneous tail for $l\ge2$ is $O(e^{-2t_*})$ for $t_*\ge1$. Thus
\[
 h_*=c e^{-y}\sin\theta+O((1+y)e^{-2y}).
\]
Local boundary Schauder estimates on the remainder give the same bound for its first derivatives. Since $(s-b)_\theta=0$ on the axes, $c=0$. Hence the spatial metric and lapse satisfy in asymptotically Cartesian coordinates
\[
 g_{\rm space}=(1+2/r-2u)\,\delta+o_1(r^{-1}),\qquad
 N=1-1/r+u+O_1(r^{-2}),\qquad |\beta|=O(r^{-2}).
\]
Subscript one means a Cartesian derivative gains one inverse radius. The polar tensor conversion is uniform by $s=b$, angular evenness and the two derivative bounds at the axes. For instance the angular projection term involves $e^{2(b-s)}-1$, vanishing quadratically at each pole.

For the metric $g_{\rm space}=(1+2f)\delta$ the ADM integrand $(\partial_j g_{ij}-\partial_i g_{jj})/(16\pi)$ equals $-\partial_i f/(4\pi)$. Here $f=1/r-u$. The stationary Komar flux at infinity is $(4\pi)^{-1}\int(\partial_{\rm out} N-K(\beta,\mathrm{out}))\,dA$ with unit normal in the slice. The shift term tends to zero and replacing the normal and measure by their Euclidean versions costs $o(1)$. Both masses therefore equal
\[
 1+\lim_{r\to∞} r^2\partial_r\left(\frac1{4\pi}\int_{S^2}u\,d\omega\right).
\]
The limit exists since the Komar flux is constant outside the compact matter support by the Killing identity in vacuum.

On the maximal slice $\Sigma$ ($\operatorname{tr} K = 0$, shift $\beta = -W\partial_\phi$, axial generator $\varphi = \partial_\phi$), the Killing identities $\nabla^a\nabla_a t_b = -R_{ba} t^a$ and $\nabla^a\nabla_a \varphi_b = -R_{ba}\varphi^a$ take the spatial divergence forms $D_i(D^i N - K^i{}_j \beta^j) = R(n, t)$ and $D_i(K^i{}_j \varphi^j) = -R(n, \varphi)$. Integrating the first identity between the horizon neck and infinity with the Einstein equation gives
\[
 M_{\rm ADM}=\frac{\kappa |S_H|}{4\pi}+2\Omega J_H+M_{\rm mat},\qquad
 M_{\rm mat}=\int_\Sigma \left[N(\rho+2p+P)+2W\sqrt X j\right]\,dV .      \tag{16}
\]
Indeed the inner flux tends to the two horizon terms by $\partial_{\rm out} N=\kappa$ and $\beta=-\Omega\partial_\phi$ there. The volume integrand is $2(T_{ab}-Tg_{ab}/2)n^at^b$, using $t=Nn-W\sqrt X e_\phi$. At the neck $|S_H|=16\pi+O(\epsilon)$ and $\kappa=1/4+O(\epsilon)$ by (12). The horizon flux is $1+O(\epsilon)$.

On the annuli
\[
 \frac{dV}{d^3\mathbf r}=(R_0/r)^3 e^{b-3u+2s}=1+O(\epsilon),\qquad
 N=1+O(\epsilon),\quad W\sqrt X=o(\epsilon).
\]
Also $|j|\le\rho$ and $2p+P\le C\epsilon\,\rho$ by the support bounds. Therefore (9) and (16) give $M_{\rm mat}=k\mu+O(\epsilon)=3/20+O(\epsilon)$. It follows that
\[
 \frac{M_{\rm mat}}{M_{\rm ADM}}\longrightarrow \frac{3}{23}>\frac1{10}.
\]
For a finite tolerance check take the annuli with Euclidean volume, set $D_V=dV/d^3\mathbf r$, $B=W\sqrt X$ and $S=2p+P$. For all sufficiently small positive $\epsilon$ the preceding bounds give
\[
 |D_V-1|,\ |N-1|,\ |B|\le 1/100,\qquad
 0\le S\le\rho/100,\qquad |j|\le\rho .
\]
Then $0.9\rho\le D_V[N(\rho+S)+2Bj]\le1.1\rho$. Integration against Euclidean volume gives $|M_{\rm mat}-3/20|\le 3/200<1/50$. With the horizon flux within $1/50$ of one, positivity of both terms gives a fraction at least $(3/20-1/50)/(1+1/50+3/20-1/50)=13/115>1/10$. This establishes the benchmark at finite radii with nonzero rotation. The construction does not prescribe a lower bound on the spin or an upper bound on the diameter of the matter region.

## 9. The asymptotic end and spherical symmetry

For completeness, the asymptotically flat vacuum end admits future null infinity in the usual conformal sense. The strip estimates in §8, with the smooth polar cancellations in §6, give $O_j(r^{-1})$ Cartesian metric falloff at every fixed derivative order $j$ and $K=O_j(r^{-3})$. To see uniformity of the polar estimates at higher orders, factor $(s-b)/\sin^2\theta$ near a pole by integrating the second angular derivative twice, using two additional strip derivatives. The slice is maximal since $K$ has only off-diagonal components. Thus the spatial hypotheses (4.9)–(4.11) of [Kennefick and Ó Murchadha](https://arxiv.org/abs/gr-qc/9311012) hold, for instance with weight $-1/2$. The Killing field tends to unit time translation and is timelike there. Their stationary end regularity result gives the analytic spatial asymptotics used in [Dain, Theorem 2.8](https://arxiv.org/abs/gr-qc/0107018) on the Damour–Schmidt completion. Only the vacuum neighborhood of infinity enters these results. In the connected far region one can follow a slow spatial path and wait along the timelike stationary field to join a sufficiently late translate of an outgoing causal arc to future null infinity. Together with the one-way property in §7, this identifies the future branch as the event horizon relative to this end.

There is also a check on genuine nonsphericity using only the end. Apply the angular Komar identity to $\partial_\phi$. Its trace term vanishes by $n\perp\partial_\phi$. By (11) and the rotation bound on each annulus,
\[
 |J_{\rm end}-J_H|\le\int \sqrt X |j|\,dV
 \le C\sum_i\mu R_i^2\sup_i|W|
 \le C\epsilon\sum_i\mu R_i^{-1/2}=O(\epsilon^{3/2}).
\]
Here $\sup_i$ denotes the supremum on the $i$th annulus, whose Euclidean volume is $O(R_i^3)$. Consequently $J_{\rm end}=4\epsilon+O(\epsilon^{3/2})\ne0$ for small positive $\epsilon$. A spherical vacuum end of positive mass would be Schwarzschild by Birkhoff's theorem. On such an end a periodic axial Killing field is a pure rotation. Indeed the curvature invariant proportional to $M^2/R^6$ fixes the areal radius $R$, and the Killing equations on the round spheres and in the radial direction leave just constant rotations and a constant time translation. Periodicity removes the translation. A half turn about a perpendicular axis reverses the generator while preserving the Komar integral on a round sphere, forcing it to be zero. Thus even the exterior vacuum end cannot be spherical.
