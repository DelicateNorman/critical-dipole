# Equal currents at the dipole limit

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Question and results for review. Equal contributions.*

## 1. A magnet with a fixed current budget

Place $N$ parallel straight filaments along the axial direction on the unit cylinder in vacuum. Each carries $1/N$ of the total positive current. In units of $\mu_0$ times total current divided by $2\pi$ (unit radius), the interior field at transverse position $z=x+iy$ is
$$
 B_y+iB_x=\frac1N\sum_{j=1}^N\frac1{z-e^{i\theta_j}} .
$$
This is the infinite straight-wire law. One may use a uniform coaxial return sheet at larger radius, which adds no interior field. We idealize the cross section: angles are freely chosen, with repetitions allowed and no thickness constraint. The infimum is the same for distinct angles by continuity.

Seek a uniform transverse field $B_y=1/2$, $B_x=0$. For fixed $0<a<1$ let $E_N(a)$ be the minimum RMS Euclidean field error on $|z|=a$ with uniform angular sampling. Put
$$
 \Lambda=(2\pi^2 N)^{1/3}.
$$
**Question.** Is it true that for every fixed $a\in(0,1)$,
$$
 \boxed{\displaystyle \sup_{N\ge1} a^{-\Lambda}E_N(a)<\infty\ ?} \tag{1}
$$
In other words, can one reach the limiting attenuation scale within a bounded factor, uniformly in the number of turns? The question concerns the best field including all harmonics. It does not require any exact matching.

\newpage

## 2. Why one half, and what is known here

Write $m_k=N^{-1}\sum e^{ik\theta_j}$. Expanding the wire law and using Parseval gives
$$
 E_N(a)^2=\min\left\{|m_1+1/2|^2+
 \sum_{k\ge2}a^{2k-2}|m_k|^2\right\}.
$$
For a continuous distribution of one unit of positive current, the unique measure producing a constant field of strength $b\ge0$ in the chosen direction is $(1-2b\cos\theta)d\theta/(2\pi)$ when nonnegative. This follows by Fourier uniqueness. Hence $1/2$ is the largest strength, the target density $W=1-\cos\theta$ has a quadratic zero, and no finite design has zero error.

Let $d_N$ be the greatest degree of exact matching, that is, the largest $n$ such that one can reproduce the first $n$ target moments. Gilboa and Peled [1] give the order $N^{1/3}$ by their theorem on doubling weights: $W$ is comparable to squared distance to the nearest multiple of $2\pi$, and the least mass in arcs of radius $1/n$ has order $n^{-3}$.

**Results of this note.** For all sufficiently large $N$ we obtain
$$
 \Lambda-O(\Lambda^{63/64})\le d_N\le\Lambda-2 ,
 \qquad
 c_a a^\Lambda\le E_N(a)\le C_a a^{\Lambda-O(\Lambda^{63/64})}.
$$
In particular $-\log E_N(a)/\log(1/a)\sim\Lambda$. The lower estimate for error allows every moment to be imperfect. We also prove a necessary clustering law and certify the exact values of $d_N$ at eleven sizes. The exponent $63/64$ in the loss is only a convenient choice. The bounds leave (1) open.

\newpage

## 3. An exact obstruction from a missing grid point

Fix an integer $M\ge4$ and write $h=2\pi/M$, $\omega=e^{ih}$. For any Laurent polynomial of degree at most $M-2$ the target integral $\langle\cdot\rangle$ against $W\,d\theta/(2\pi)$ equals the discrete sum with masses $W(jh)/M$ at $\omega^j$. Indeed multiplication by $W$ raises degree by at most one. The mass at $1$ is zero.

Any equal-weight rule exact to degree $M-2$ has a node in $|\theta|\le h$ (principal angles). To see this, use the polynomial
$$
 Q(z)=\frac{z^M-1}{M^3(z-1)(z-\omega)(z-\omega^{-1})}.
$$
The average of $|Q|^2$ is positive and that of $(\cos\theta-\cos h)|Q|^2$ vanishes, by the grid formula.

The evaluation norm squared for analytic polynomials $P$ of degree at most $M-2$ with norm squared $\langle |P|^2\rangle$ is
$$
 K_M(\theta)=
 \frac{M}{1-\cos\theta}
 \left[1-\left|\frac{1}{M}\sum_{j=0}^{M-1}e^{ij\theta}\right|^2\right].
$$
Indeed $(1-z)P$ ranges over polynomials of degree at most $M-1$ vanishing at one. Its unweighted squared norm is twice the weighted one. Project the evaluation vector off the constant vector in coefficient space and use continuity at zero.

On $[0,h]$, $K_M$ is nonincreasing: expand the bracket by differences to obtain a positive combination of $\sin^2(k\theta/2)/\sin^2(\theta/2)$, $1\le k<M$. Each ratio decreases weakly since $t\cot t$ decreases on $(0,\pi)$. One node in the arc forces
$$
 N\ge K_M(h)=\frac{M}{1-\cos h}>\frac{M^3}{2\pi^2}, \tag{2}
$$
by testing a norm-one extremizer and retaining its contribution.

\newpage

## 4. A test that tolerates moment errors

Now take any design of RMS error $E$. Write $\mathbb P$ for averaging over its wires, $B=E a^{-M}$. For $0<|k|\le M-2$ the individual moment error is at most $B a^{M+1-|k|}$. In what follows constants may depend on $a$, and $M\sim\Lambda$.

For nonzero integer $l$, $|l|\le M/4$, set
$$
 F_l(z)=\frac{(1-\omega^l)(z^M-1)}
                 {M(1-z)(z-\omega^l)} .
$$
On the grid excluding one this is zero except for a unit-modulus value at $\omega^l$. Thus $\langle |F_l|^2\rangle=W(lh)/M$ and distinct such polynomials are orthogonal. We claim
$$
 \begin{aligned}
 |(\mathbb P-\langle\cdot\rangle)(F_l\overline{F_j})|&\le C B |lj| M^{-4},\\
 |(\mathbb P-\langle\cdot\rangle)(T|Q|^2)|&\le C B M^{-6},
 \qquad T=1,\ \cos\theta-\cos h .
 \end{aligned} \tag{3}
$$

In the coefficient lists of $F_l,Q$ the entry a distance $s$ from either end is bounded respectively by $C|l|(s+1)M^{-2}$ and $C(s+1)^2 M^{-3}$. Expand the two or three reciprocal factors as geometric series at zero; reversing the polynomial yields the same bounds since all roots divided out have modulus one. In the product with a conjugate, coefficients $s$ places from an extreme frequency involve $s+1$ pairs. The bounds thus become $C |lj| (s+1)^3 M^{-4}$ and $C(s+1)^5 M^{-6}$. The extra cosine shifts by at most one. Summing against the geometric moment bound proves (3), since the highest degree used is $M-2$.

\newpage

## 5. Lower bound at the full exponential scale

Assume $B\le 1$. By the two surviving grid values at $\omega^{\pm1}$ we have $\langle |Q|^2\rangle\asymp M^{-3}$: at $\omega$ its modulus is $1/(M^2 |1-\omega||\omega-\omega^{-1}|)$. Equation (3) and the cosine test give a node at which $\cos\theta\ge \cos h-C B/M^3$. Hence after reflecting the design if needed, some scaled coordinate $x_*= \theta_*/h$ obeys
$$
 0\le x_*\le 1+C B/M.
$$
This follows by the cosine difference formula near $h$ and monotonicity on $[0,\pi]$.

At $x=\theta/h$ on bounded sets the modulus of $F_1$ is
$$
 \frac{\sin(\pi/M)|\sin(\pi x)|}
 {M|\sin(\pi x/M)\sin(\pi(x-1)/M)|}
 =\frac{|\sin(\pi x)|}{\pi |x(x-1)|}\,(1+O(M^{-2}))
$$
with removable values. The last quotient is at least one on $[0,1]$, strictly inside. Indeed $\sin(\pi x)-\pi x(1-x)$ is increasing on $[0,1/2]$ by concavity of cosine there and is symmetric. Just above one the loss is at most linear. Thus
$$
 1-O(M^{-2}+B/M)
 \le\sum_{\rm wires}|F_1|^2
 =N W(h)/M+O(B/M)
 \le(\Lambda/M)^3+O(B/M).
$$

Choose $M=\lceil\Lambda\rceil+1$. The difference $1-(\Lambda/M)^3$ is at least a constant times $1/M$. Consequently $B$ is bounded below by a positive constant, also trivially when $B>1$. This proves $E_N(a)\ge c_a a^\Lambda$ for large $N$ and hence for all $N$ by positivity and compactness.

\newpage

## 6. What a nearly optimal array must look like

Suppose $M\sim\Lambda$, $B\le1$, and set $\epsilon=|1-(\Lambda/M)^3|+1/M$. In units $x=\theta/h$, each fixed nonzero integer $l$ must attract exactly $l^2$ wires in the limit. We give a quantitative version. In particular this applies whenever $-\log E/\log(1/a)\sim\Lambda$, by taking $M$ to be the integer part of that expression. If (1) holds one may take $M=\lfloor\Lambda\rfloor-O_a(1)$.

Use the same reflection as in Section 5. The two columns of evaluations of $F_1,F_{-1}$ at the wires have Gram matrix $1+O(\epsilon)$, with $1$ denoting identity, by (3). Each row's squared norm is at most $1+O(\epsilon)$. Hence $x_*\to1$: the strict interior inequality of Section 5 rules out interior limits and at zero both moduli tend to one. The limit modulus for $F_1$ has left derivative $-1$ at one. The estimate of Section 5 now gives
$$
 |x_*-1|=O(\epsilon),\qquad
 \sum_{x\ne x_*}^{\prime}|F_1(e^{ihx})|^2=O(\epsilon), \tag{4}
$$
where the prime deletes just that one wire. In particular the compact interval $|x|\le1/3$ eventually contains no wires, and $|x-1|<1/3$ contains just the one. On compact sets disjoint from the nonzero integers no wires can persist, by the same modulus formula.

For $1\le |l|\le M/4$, $l\ne1$, put $J_l=\{x:|x-l|<1/3\}$. The ratio of moduli away from zeros, extended at common zeros, is
$$
 \frac{|F_l(z)|}{|F_1(z)|}
 =\frac{|1-\omega^l|\,|z-\omega|}
 {|1-\omega|\,|z-\omega^l|}.
$$

\newpage

## 7. Integer multiplicities on a growing window

Off $J_l$ the ratio is at most $C l^2$ by the triangle inequality and circle distance to $\omega^l$. At $x_*$ it is $O(\epsilon)$ since $|l|/|l-1|$ is bounded. Thus the squared $F_l$ mass off $J_l$ is $O(l^4\epsilon)$. On $J_l$, writing $t=x-l$, we have
$$
 |F_1|\ge c\,|t|/l^2,\qquad
 c\le |F_l|\le C,\qquad
 \big||F_l|^2-1\big|\le C(|t|/|l|+t^2).
$$
Indeed the last two bounds follow from
$$
 |F_l|=\frac{|\sin(\pi l/M)|}{|\sin(\pi(l+t)/M)|}
 \frac{|\sin(\pi t)|}{M|\sin(\pi t/M)|}.
$$
The first uses the analogous formula with grid label one. By (3),
$$
 \sum |F_l|^2=N W(lh)/M+O(l^2/M)
              =l^2+O(l^2\epsilon+l^4/M^2).
$$
Consequently the number $n_l$ of wires in $J_l$ is $O(l^2)$, and (4) gives $\sum_{J_l}t^2\le C l^4\epsilon$. By Cauchy–Schwarz on the linear error term,
$$
 |n_l-l^2|\le C(l^2\sqrt\epsilon+l^4\epsilon).
$$
Both counts are integers. For some $c_a>0$ we therefore have exactly $l^2$ wires for every $1\le |l|\le c_a\epsilon^{-1/4}$ once $M$ is large. Reflection merely exchanges the two sides. This conclusion needs no symmetry of the given design. In particular a bounded prefactor would force this pattern out to a constant times $\Lambda^{1/4}$ on each side.

\newpage

## 8. From unequal grid weights to whole turns

We prove the exact matching lower bound for $d_N$. From here on use
$$
 M=\lceil\Lambda\rceil,\quad
 \delta=M^{-1/64},\quad
 n=\lfloor(1-\delta)M\rfloor.
$$
Work for sufficiently large $M$, in particular $\delta<1/4$. Index the grid by $j\in\mathbb Z/M\mathbb Z$, taking $|j|$ to be the distance to zero in grid steps. Let $V_j=1+|j|^2$ and $\|y\|_V=\max |y_j|/V_j$.

The exact weighted rule of Section 3 assigns
$$
 w_j=(N/M)(1-\cos(2\pi j/M))
$$
turns to site $j$. Round the cumulative counts starting just after zero to the nearest integer, ending with $N$ at $M-1$. Thus $a_0=a_{M-1}=0$, where $a_j$ is the rounded minus true cumulative count through $j$, and
$$
 c_j=w_j+a_j-a_{j-1},\qquad |a_j|\le1/2 .
$$
The integer counts satisfy $c_0=0,\ c_{\pm1}=1$, and $2\le c_j\asymp V_j$ elsewhere. Indeed $w_j\asymp j^2$ away from zero, $w_j\to j^2$ for fixed $j$, and the weights increase up to the opposite side.

**Rounding gain.** We have $\|a\|_V=O(M^{-2/3})$. For $|j|\le M^{1/3}$ use
$$
 w_j=j^2+O(j^2/M+j^4/M^2).
$$
Comparison of the sum to the integer sum of squares gives $|a_j|\le C((1+|j|)^3/M+(1+|j|)^5/M^2)$. On the negative side subtract the short complementary sum from $N$. For larger indices use $|a_j|\le1/2$.

\newpage

## 9. Center and width as two controls

At site $j$ move the $c_j$ wires by real offsets $u_{jr}$ in grid steps. Write $p_{m,j}=\sum_r u_{jr}^m$ for $m\ge1$, $d=p_1$, $s=p_2$. Sites $0,\pm1$ will be kept fixed. Use the unnormalized transform
$$
 \widehat y_k=\sum_{j=0}^{M-1} y_j e^{2\pi i kj/M}.
$$
Subtract the ideal grid rule from the moved design. With $t=k/M$ and $z=2\pi i t$, divide by $z$ for $0<|k|\le n$. Exact matching is equivalent to
$$
 \widehat d_k+i\pi t\widehat s_k=
 \frac{e^z-1}{z}\widehat a_k-
 \sum_{m\ge3}\frac{z^{m-1}}{m!}\widehat p_{m,k}. \tag{5}
$$
The series converges absolutely for bounded offsets. The zero mode needs no equation because the total is fixed.

The same Fourier coefficients on the left can occur at two different $t$ values, separated by one. We need a uniformly controlled way to solve for both and to force $d,s$ to vanish at three sites. We also need positive $s$ elsewhere, so that the algebraic solution can be realized by moving actual wires.

**Linear claim.** For real $a,p_m$ there is a real linear choice of $(d,s)$ solving (5), zero at $0,\pm1$, with
$$
 \|d\|_V+\|s\|_V
 \le C\delta^{-7}\left(\|a\|_V+
 \sum_{m\ge3}\frac{C_0^m}{m!}\|p_m\|_V\right). \tag{6}
$$
Here $C,C_0$ are absolute; assume the displayed series converges. We prove this claim in Sections 10–12 and construct a positive solution of the homogeneous system in Section 13.

\newpage

## 10. Inverting the two copies of a frequency

Consider a term $f(t)\widehat y_k$ on the right of (5). Construct periodic multipliers $D,S$ acting on $\widehat y$. On $0\le t\le1$ solve
$$
 D+i\pi t S=f(t),\qquad
 D+i\pi (t-1)S=f(t-1)
$$
in the overlap $\delta\le t\le1-\delta$. In the left margin only the first equation is needed; in the right margin only the second.

Explicitly set $S=\chi(t)(f(t)-f(t-1))/(i\pi)$ with a smooth cutoff equal to one on the overlap and zero within $\delta/2$ of either endpoint. Use a symmetric rescaling of fixed smooth transitions. Set $D=f(t)-i\pi t S$ on the left half and $D=f(t-1)-i\pi(t-1)S$ on the right. These agree in the overlap. Near the seam $D$ is just $f$ in the local coordinate about zero, and $S$ vanishes. The two periodic multipliers have $C^4$ norms at most $C\delta^{-4}\|f\|_{C^4[-1,1]}$. They preserve real sequences by conjugate symmetry.

A periodic $C^4$ multiplier sampled on this grid acts by cyclic convolution. Its ordinary Fourier coefficients at $r$ are bounded by a constant times its $C^4$ norm times $(1+|r|)^{-4}$ by integration by parts. The sampled kernel adds them by residue classes. Since
$$
 V_{j-r}\le 2V_j(1+|r|^2),
$$
the convolution has operator norm on $\|\cdot\|_V$ bounded by a constant times that same $C^4$ norm. For the divided difference in (5) use the removable value at zero. For $z^{m-1}/m!$ the $C^4$ bound is $C C_0^m/m!$, absorbing polynomial factors. This proves (6) with $\delta^{-4}$ before enforcing the fixed sites.

\newpage

## 11. Low frequencies can correct six values

If $G$ is a real trigonometric polynomial of period $M$ with integer frequencies $|r|<\delta M$, then
$$
 s_j=G(j),\qquad d_j=G'(j)/2 \tag{7}
$$
solves the homogeneous equations. Indeed with our positive transform sign the derivative multiplier is $-2\pi i t$ on the low copy. There is no other required copy there since $|k|\le (1-\delta)M$.

For real $x$ modulo $M$ let $|x|_M$ be distance to zero. Use
$$
 m=\lfloor \delta M/100\rfloor,\qquad
 K(x)=\left(\frac{\sin(\pi m x/M)}{m\sin(\pi x/M)}\right)^8 .
$$
It has degree $4(m-1)$ in period-$M$ frequencies, takes values in $[0,1]$, and $K(0)=1$. We record
$$
 |K(x)|+|K'(x)|\le C(1+\delta|x|_M)^{-8}.
$$
For distances at most $\delta^{-1}$ use the normalized geometric sum representation of the sine ratio, with centered frequencies, giving derivative $O(m/M)$. Farther away the ratio is bounded by $C/(\delta |x|_M)$ and its derivative by $C/|x|_M$ by the quotient rule. Taking the eighth power proves the estimate.

For $\xi=-1,0,1$ we have $K(\xi)\to1$ and $K'(\xi)=O(1)$. With $T(x)=M\sin(2\pi x/M)/(2\pi)$, use interpolants of the form $G(x)=K(x)P(T(x))$, where $P$ is a real polynomial of degree at most five. This stays inside the strict frequency cutoff of (7).

\newpage

## 12. Interpolation and a positivity estimate

At $\xi=-1,0,1$, prescribing $G(\xi)$ and $G'(\xi)$ with magnitudes bounded by $L$ prescribes the values and derivatives of $P$ at $T(\xi)$ with magnitudes bounded by $CL$. Indeed $T'(\xi)\to1$. The three arguments converge to distinct points. Ordinary Hermite interpolation gives unique coefficients bounded by $CL$: the limiting linear map has trivial kernel because a degree-five polynomial cannot have three double roots unless zero.

Since $|T(x)|\le |x|_M$ and $|T'(x)|\le1$, we have
$$
 \max_j\frac{|G(j)|+|G'(j)|}{V_j}
 \le CL\sup_{r\ge0}\frac{(1+r)^3}{(1+\delta r)^8}
 \le C L\delta^{-3}.
$$
Use this interpolant in (7) to subtract the values of the solution in Section 10 at the three fixed sites. The operator norm thus costs at most an additional $C\delta^{-3}$, as claimed in (6).

**Off-center bound.** At every integer $j$ other than zero modulo $M$ we have $1-K(j)\ge c\delta^2$. For $1\le |j|_M\le M/m$, write the square of the sine ratio as the squared modulus of the mean of $m$ successive phases. In one minus this square the terms are $1-\cos(2\pi (u-v)j/M)$ averaged over $0\le u,v<m$. A positive fraction have $m/4\le|u-v|\le m/2$, giving a lower bound $c(m|j|_M/M)^2$ by the cosine bound on $[-\pi,\pi]$. Taking the fourth power of the square only increases the deficit. For distances at least $M/m$ the sine ratio has modulus at most $1/2$ by $\sin(\pi |j|_M/M)\ge2|j|_M/M$.

\newpage

## 13. Keeping the widths real

With $\epsilon_0=\delta^{28}$, take the homogeneous solution $(d^0,s^0)$ of (7) from
$$
 G_0(x)=\epsilon_0 (1+M^2\sin^2(\pi x/M))
            \prod_{\xi=-1,0,1}(1-K(x-\xi)).
$$
Its degree is at most $1+12(m-1)<\delta M$. Both the value and derivative vanish at the fixed sites. The first factor after $\epsilon_0$ is comparable to $V_j$ at integers, and its derivative is $O(V_j)$. By Sections 11–12,
$$
 \|d^0\|_V+\|s^0\|_V\le C\delta^{28},\qquad
 s^0_j\ge c\delta^{34}V_j\quad (|j|\ge2).
$$
Consider the closed box of pairs differing from these by at most $\eta\delta^{34}V_j$ in each coordinate at nonfixed sites and still zero at the fixed sites. Choose $0<\eta<c/2$ fixed. On this box $s_j-d_j^2/c_j>0$ for $|j|\ge2$, since the subtracted term is $O(\delta^{56}V_j)$.

Realize the controls by choosing $c_j$ real numbers $v_{jr}$ of mean zero and mean square one bounded in modulus by two. Take opposite unit pairs and, for an odd count, one zero, then normalize. Put
$$
 u_{jr}=d_j/c_j+
 \sqrt{s_j/c_j-(d_j/c_j)^2}\ v_{jr} .
$$
The first two sums are exactly $d_j,s_j$. All offsets are $O(\delta^{14})$, using $c_j\asymp V_j$. At the fixed sites use zero offsets. Thus higher sums depend continuously on the box coordinates and obey $\|p_m\|_V\le C(C_1\delta^{14})^m$.

\newpage

## 14. Closing the nonlinear equations

Map the box to pairs by first realizing the offsets, then taking the linear solution of (5) using the resulting higher sums and the fixed rounding error, and adding $(d^0,s^0)$. This is continuous by the factorial bounds. The difference from $(d^0,s^0)$ in the weighted norm is at most
$$
 C\delta^{-7}(M^{-2/3}+\delta^{42})=O(\delta^{35}).
$$
Here $M^{-2/3}=\delta^{128/3}$. Hence the image is inside the box for all sufficiently large $M$. Brouwer's fixed point theorem provides controls satisfying (5) for their own offsets. There are exactly $N$ filaments at angles $2\pi(j+u_{jr})/M$ counted with multiplicity.

For large $M$, $n=\lfloor(1-\delta)M\rfloor\le M-2$, so the reference grid is indeed exact through $n$. This proves
$$
 d_N\ge\lfloor M-M^{63/64}\rfloor
 \quad\text{and}\quad
 E_N(a)\le\frac{a^{d_N}}{\sqrt{1-a^2}}
$$
for large $N$, using $|m_k|\le1$ on the unprescribed tail. Together with Sections 3 and 5 this gives Section 2.

**Where the loss enters.** The spare frequencies allow a smooth transition from two equations per residue to one. They also allow six local value and derivative corrections and the positive background for the squared widths. Replacing $\delta$ by a constant times $1/M$ in this argument does not work: the inverse estimates deteriorate and the positive lower margin is lost. A bounded additive loss for $d_N$ would imply (1). We do not assume that exact matching is needed for (1).

\newpage

## 15. Exact finite benchmarks

The following are exact maximum degrees $d_N$ in the model allowing coincident wires. The lower sides use the accompanying interval certificates; (2) proves the upper sides.
$$
 \begin{array}{r|rrrrrr}
 N&42&118&266&818&1872&6078\\ \hline
 d_N&7&11&15&23&31&47
 \end{array}
 \qquad
 \begin{array}{r|r}
 N&d_N\\ \hline
 14056&63\\
 46698&95\\
 109364&127\\
 365364&191\\
 862324&255
 \end{array}
$$
For each row or column take $M=d_N+2=2q+1$. Use $q$ groups and their reflections. On one side group $j$ has integer count $c_j$, center angle $\alpha_j$ and half-width $\beta_j$. If $c_j$ is odd keep one wire in the middle, and split the rest equally between the two ends. The first group has one wire and no width. Let $b_j=2\lfloor c_j/2\rfloor$ and $\beta_1=0$. With $2\sum c_j=N$, solve
$$
 \sum_{j=1}^q\cos(k\alpha_j)
 \big[c_j-b_j+b_j\cos(k\beta_j)\big]
 +\tfrac N4\,\mathbf 1_{k=1}=0,\qquad 1\le k\le M-2.
$$
These are $2q-1$ equations for $q$ centers and $q-1$ widths, in radians. Reflection cancels all sine moments. The saved decimal parameters are only approximate centers of certified boxes. The verification also checks
$$
 N<\frac{M+1}{1-\cos(2\pi/(M+1))},
$$
so no design, symmetric or otherwise, can match one further moment. The exact degrees in this table do not imply that the configurations minimize RMS error for a given radius.

\newpage

## 16. Checking the benchmarks

For each array in **angles.json**, **designs.py** takes the binary midpoints $z$ of the parsed balls, forms the real system $f$ of Section 15 and computes a fixed approximate inverse $B$ of its Jacobian. It checks invertibility of $B$ and, with $\rho=2^{-125}$, verifies
$$
 \|Bf(z)\|_\infty<\rho/4,\qquad
 \sup_{\|h\|_\infty\le\rho}\|1-BDf(z+h)\|_\infty<1/4 .
$$
The second norm is maximum absolute row sum. Ball evaluation of every entry over the entire cube gives an upper bound. Therefore $x\mapsto x-B f(x)$ is a contraction into the cube, with a true zero there. All calculations in this verification use Arb at 260 bits. How the search selected the box is immaterial. Controls changing a center, moving a wire between groups and changing the total count are rejected.

**Independent diagnostics.** The file **crosscheck.py** evaluates Chebyshev recurrences at the individual angles with multiplicities. At 90 decimal digits the largest normalized discrepancy through each stated degree is below $2\cdot10^{-65}$ at the listed decimals. It also compares direct vector-field sampling with the sum of all harmonics for three arrays, using
$$
 E(\theta;a)^2=
 \frac14+\operatorname{Re}m_1+
 \frac1{N^2}\sum_{j,l}\frac{e^{i(\theta_j-\theta_l)}}
                 {1-a^2e^{i(\theta_j-\theta_l)}} .
$$
Here $E(\theta;a)$ denotes the error of the supplied wire list. The identity follows by geometric summation. A separate numerical test checks both signs of the frequencies in (5), with nonzero higher-order sources and three fixed sites. These diagnostics carry no proof burden.

Only the finite benchmarks need machine verification. In particular neither the upper construction nor the lower bound in the asymptotic results relies on the quality of a numerical optimizer.

\newpage

## 17. Context and scope

The error criterion is an idealized field-design question. It ignores ends, finite conductor size, mechanical forces and manufacturing tolerances. The uniform return sheet is optional unless a return path is to be specified. Its direction is opposite to that of all $N$ designed filaments.

The connection with Chebyshev-type quadrature is useful because no current can be tuned separately. The degree estimates in [1] concern exactness up to constants in the node count. Our question asks for a bounded factor in the error itself. A different problem, [Physics Commons PC-90349](https://openrsi.foundation/openrsi-physics/commons/p/PC-090349/), fixes random axial placements in a solenoid and allows current corrections. Here even the critical strength of the transverse dipole comes from the common current constraint.

[1] S. Gilboa and R. Peled, [Chebyshev-type quadratures for doubling weights](https://arxiv.org/abs/1507.01505v2), especially Theorem 1.2 and Proposition 2.1. [Published article](https://doi.org/10.1007/s00365-016-9360-4).

[2] J. Li, K. Wang and K. Zhu, [Generation of circular field harmonics in quasi-polygonal magnet apertures using superconducting canted-cosine-theta coils](https://arxiv.org/abs/2411.16068v1), Section II and Figure 1 for the harmonic field setting.

[3] A. B. J. Kuijlaars, [Chebyshev-type quadrature for analytic weights on the circle and the interval](https://doi.org/10.1016/0019-3577%2896%2981757-5), related circle quadrature literature.

**Status.** We did not find (1) stated or resolved in the material we searched. This is a search report with incomplete coverage. The proposed bound is additional to the leading rate and the necessary square-count pattern proved here. See the guide for reproduction and limitations.
