# Exposure separation by a reflected polynomial storage function

Let $U$ be the positive rational `cap` in the accompanying certificate. We prove
that **no exact gate in this model has exposure $H\le U$**. In particular the
infimum is at least $U$; the strict statement for individual gates does not
assert a strict inequality for the infimum.

## 1. Dynamics and two symmetries

In the perfect-blockade subspace a computational string with $k$ coupled
atoms has a single bright excited state, the normalized equal sum of the
$k$ one-excitation states. Each is coupled with matrix element $u/2$ in
maximum-Rabi-frequency units. Projecting onto their sum gives $\sqrt{k}u/2$;
dark states are unpopulated. With a phase convention for the complex drive,
the ground and bright amplitudes obey

$$
\dot g_k=-i\sqrt{k}\,\bar u b_k/2,\qquad
\dot b_k=-i\sqrt{k}\,u g_k/2,\qquad |u|\le1.
$$

Use $s=(1,3/2,7/4)$, $r_k=i s_k b_k/\sqrt{k}$, and $a_k=k/s_k^2$.
This invertible scaling retains the sector phases, unlike replacing each
spinor by its Bloch vector. The equations become

$$
\dot g_k=-\frac{k}{2s_k}\bar u r_k,\qquad
\dot r_k=\frac{s_k}{2}u g_k,\qquad
|g_k|^2+a_k|r_k|^2=1,
\quad a=(1,8/9,48/49).
$$

The constraints follow by differentiation from $I=(g_k=1,r_k=0)$.
Counting the three, three and one strings of weights 1, 2 and 3, respectively,
and the uncoupled string, gives the clock

$$
\dot h=R=\tfrac38 |r_1|^2+\tfrac13|r_2|^2+\tfrac6{49}|r_3|^2,
\qquad h(0)=0,\quad H=h(T).
$$

The bit-flipped CCZ has signs $(-,+,+,+)$ by weight. Removing the common
phase to fix weight zero and absorbing a factor $(-1)^k$ in the arbitrary
one-body phase gives $(1,z,-z^2,z^3)$. Thus the target is $P_z S I$,
where $P_z$ multiplies both amplitudes in sector $k$ by $z^k$, $|z|=1$,
and $S$ negates both amplitudes of sector 2. Both transformations commute
with the dynamics and preserve $R$.

Write $D_u$ for differentiation along the spinor dynamics at fixed clock.
Our real storage $V$ is invariant under $P_z$ and under $Q_w:r\mapsto wr$
for $|w|=1$. For a unit drive $w$, the vector field at $Q_w x$ is the
$Q_w$ image of the drive-1 field at $x$. Thus a global verification at
drive 1 covers all unit drives. Since the field is real-linear in the
two components of $u$, convexity then covers the closed disk. Equivalently,
the maximum of $D_u V$ on that disk is
$\sqrt{(D_1V)^2+(D_iV)^2}$. No extra angular or fixed-amplitude restriction
on the controls is needed.

## 2. The exact polynomial test

On $[0,U/2]$ take $m$ cells, numbered from zero. In the graded partition
the widths are $d_j=U(m+2j+1)/(4m^2)$; these are positive and their
sum is $U/2$. (The uniform option uses $d_j=U/(2m)$.) Write
$t_j=\sum_{l<j}d_l$, $d=d_j$ and $\xi=(h-t_j)/d$. Use the Bernstein form

$$
 V(h,x)=\sum_{p=0}^n B_{p,n}(\xi) A_{jn+p}(x),\qquad
 B_{p,n}=\binom np\xi^p(1-\xi)^{n-p}.
$$

Each $A$ is a rational linear combination of real parts of monomials of
degree at most eight. Shared endpoint indices enforce equality at every knot.
For a fixed cell abbreviate $A_{jn+p}$ by $A_p$. The coefficient of
$B_{p,n}$ in $\partial_h V$ is

$$
 L_p=[p(A_p-A_{p-1})+(n-p)(A_{p+1}-A_p)]/d
$$

with zero-weight terms omitted. This follows by differentiating and elevating
the resulting degree $n-1$ Bernstein polynomial once. The checker expands
each rational polynomial

$$
 F_p=R-D_1A_p-RL_p.
$$

The variables numbered 0 to 5 are $g_1,g_2,g_3,r_1,r_2,r_3$; 6 to 11
are their conjugates. `algebra.py` sorts products, replaces every
$g_k\bar g_k$ by $1-a_k r_k\bar r_k$, and identifies a monomial with its
conjugate **only inside a real part**. The derivative uses the product rule
on every occurrence before reduction. Exposure multiplication introduces
no ground pair. Both phase weights are zero for every storage monomial.

For each block of complex monomials $b$ the certificate supplies a rational
lower triangular matrix $C$. The checker subtracts
$\|C^T b\|^2=\sum_{i,l}(CC^T)_{il}\operatorname{Re}(\bar b_i b_l)$
from $F_p$. Thus positivity is by explicit squares, not an eigenvalue
threshold. The remaining polynomial is computed exactly, not rounded away:

$$
 F_p=\sum_b\|C_b^T b\|^2+\sum_M c_M\operatorname{Re}M.
$$

## 3. Exact completion of the squares

Every nonzero residual term is checked to have degree at most eight and at
least two excited factors (conjugates count). Put $K=8(9/8)^4$. For each
such term split $M=AB$ into two products of at most four factors each,
each containing an excited factor. This is always possible by placing one
excited factor in each product first. For either product $A$,
$KR-|A|^2$ is SOS modulo the sphere equations:

* For the chosen factor $r_k$ or its conjugate, $8(9/8)R-|r_k|^2$ has
  nonnegative coefficients on the three squared moduli, by the displayed
  formula for $R$.
* For any further factor $f$, $9/8-|f|^2$ is SOS: for $g_k$ it is
  $1/8+a_k|r_k|^2$, and for $r_k$ it is
  $9/8-1/a_k+|g_k|^2/a_k$. Conjugates have the same modulus. Pad to
  four factors with ones. At each step use
  $(9/8)D-|Af|^2=(9/8)(D-|A|^2)+|A|^2(9/8-|f|^2)$.

Consequently for $s=\operatorname{sign}c_M$,

$$
 KR+s\operatorname{Re}M=\tfrac12|A+s\bar B|^2+
 \tfrac12(KR-|A|^2)+\tfrac12(KR-|B|^2).
$$

This is a fixed algebraic SOS rule for the residual blocks. The checker
charges exactly $K\sum |c_M|$ per coefficient; let $e$ be the maximum over
all cells and coefficients. Any unused allowance multiplies the SOS $R$.
All weights are nonnegative rationals (equivalently rational diagonal Gram
entries). In particular **there is no tolerance**. The Bernstein weights
are nonnegative and sum to one. They too have an interval SOS form: factor
out the even powers, and use $\xi=\xi^2+\xi(1-\xi)$ and
$1-\xi=(1-\xi)^2+\xi(1-\xi)$ if just one exponent is odd. We have proved

$$
 D_u V+R\partial_h V\le (1+e)R. \tag{1}
$$

## 4. Reflection, endpoints and arbitrary durations

The checker requires every nonzero midpoint monomial to contain an odd
number of sector-2 factors. Hence $V(U/2,Sx)=-V(U/2,x)$. Extend to the
second half by $V(h,x)=-V(U-h,Sx)$. This is continuous at the midpoint.
Since $S$ commutes with the dynamics, $(D_u V_{\mathrm{ref}})(h,x) = -(D_u V)(U-h,Sx) = (D_{-u} V)(U-h,Sx)$ and $(\partial_h V_{\mathrm{ref}})(h,x) = (\partial_h V)(U-h,Sx)$, so the left side of (1) there and on the reflected cells (using one-sided
derivatives) is the first-half expression at $(U-h,Sx)$ with drive $-u$.
Thus (1) holds on all cells. In particular the full-clock target value is
$V(U,P_z S I)=-V(0,I)$ for **every** common phase.

Let $W=V-(1+e)h$. It cannot increase along any physical trajectory by (1).
This argument uses physical time, with no division by a vanishing exposure
rate. For measurable bounded drives, the states and clock are absolutely
continuous. The chain rule applies on each cell, with continuity at crossings;
on a clock plateau one can use the trace on either adjacent cell.

Also, setting $u=0$ in (1) implies $\partial_h W\le0$ at all states with
$R>0$, and since positive-excitation states are dense in the normalized spinor
manifold, continuity in the spinors extends $\partial_h W\le0$ to all ground states as well.
This is a polynomial inequality at fixed state, not an assumption that
the physical clock can run at zero excitation. Therefore for $H\le U$,

$$
 W(H,P_z S I)\ge W(U,P_z S I)=-V(0,I)-(1+e)U>V(0,I)=W(0,I),
$$

where the last strict inequality is the exact rational separation check.
This contradicts nonincrease. In an initial-positive, terminal-nonpositive
convention one may use $U[W(U,SI)-W]/[W(U,SI)-W(0,I)]$. It starts at
$U$, is nondecreasing, and is nonpositive at all admissible terminal clocks.
This proves the claim without fixing the pulse duration or the phase.
