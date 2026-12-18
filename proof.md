# Five-party perfect tensors at dyadic replica indices

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. An extremal problem

Take a normalized complex pure state $\psi$ of five parties of common finite dimension $d\ge2$. Assume every pair has density matrix $I/d^2$, i.e., $\psi$ is absolutely maximally entangled (AME). In particular every single party is maximally mixed. The bipartition entropies are fixed. How large can a higher replica contraction still be?

Use the multi-entropy convention of [1–3]. Place one conjugate tensor and one ordinary tensor at each $r\in(\mathbb Z/n)^4$. Join leg $i$ of the conjugate at $r$ to leg $i$ of the ordinary tensor at $r+e_i$, where $e_0=0$ and $e_1,\ldots,e_4$ are coordinate steps. The scalar after summing all joined indices is $Z_n$. No factorial or average over shifts is taken. Use base-two logarithms. For $Z_n>0$ the five-party Rényi multi-entropy is
$$
 S_n^{(5)}=-\frac{\log_2 Z_n}{(n-1)n^3}.
$$
The extremal problem uses $|Z_n|$ directly and needs no positivity convention.

**Question.** For every $n=2^h$, $h\ge1$, is
$$
 |Z_n|\le d^{-E_n}, \qquad E_n=2n^4-2n^2+\mathbf1_{\{n\equiv2\bmod 3\}} \ ? \tag{1}
$$
Here and below the indicator means congruence to 2 modulo 3. The exponent is intended to be sharp across dimensions; it need not be attainable at each $d$.

## Results submitted for review

- A single AME state at $d=4$ realizes $E_n$ for **all** dyadic indices. More generally the field construction works for $d=2^k$, $k\ge2$ (Sections 2–3).
- For arbitrary AME states we prove (1) at $n=2,4$. At $n=8$ we prove exponent 8,004, versus 8,065 for the example. At every integer $n\ge2$ we prove exponent $2n^4-6n^2+16n-15$ (Sections 4–5).
- At $n=4$ an additive binary family has a correction governed by a matrix commutator. Two 15-qubit states agree up to local unitaries after **any** pair merger but have different five-party multi-entropies. This rules out the conjectured fixed-index reduction discussed in [1,2] for general qubit stabilizer states at $(q,n)=(5,4)$ (Sections 6–8).

\newpage

# 2. The field example

Let $K=\mathbb F_d$ with $d=2^k$, $k\ge2$. Choose three pairwise distinct nonzero elements $t_1,t_2,t_3$. Consider the standard minimal-support AME state from a length-five maximum-distance-separable code [4]:
$$
 |\psi\rangle=\frac{1}{d}\sum_{x,y\in K}
 |x,y,x+t_1y,x+t_2y,x+t_3y\rangle . \tag{2}
$$
At $d=4$ use the three nonzero field elements. Any two output symbols determine $(x,y)$ bijectively. Tracing out the complementary three symbols therefore kills all cross terms, and each pair of symbols occurs once. The coefficients and the AME normalization are both essential.

Let $N=n^4$. Sum over the two input fields $x(r),y(r)$ of the ordinary tensors. The first two legs determine the corresponding conjugate inputs as $x(r),y(r+e_1)$. Write $v=\tau_1+1$ and $u_i=\tau_{i+1}+1$, $i=1,2,3$, where $(\tau_j f)(r)=f(r+e_j)$. The three remaining gluings say
$$
 u_i x=t_i (u_i+v)y,\qquad 1\le i\le3. \tag{3}
$$
The signs are plus in characteristic two. If the solution space has dimension $L_n$ over $K$, then each compatible assignment contributes $d^{-2N}$ and $Z_n=d^{-2N+L_n}$.

## Turning the equations into a graded module

For the rest of this calculation $n$ is a power of two. Functions on the torus form the regular representation of its translation group. The translation algebra acting on a delta function is
$$
 R=K[v,u_1,u_2,u_3]/(v^n,u_1^n,u_2^n,u_3^n).
$$
Indeed $(\tau+1)^n=\tau^n+1=0$; the shifts generate all delta functions and the dimensions agree. To count the nullity of (3), introduce formal symbols $X,Y$ for the two scalar unknowns at the origin. Put in the three equations as relations, along with all their translates. This quotient of the space of coordinate functionals by the row span has dimension $L_n$. Equivalently its dual is the space of solutions. Here translation on a coordinate functional moves its site forward, so the polynomials are the ones in (3). We first work over the polynomial ring before imposing the four $n$th powers:
$$
 M=\langle X,Y\mid u_i X=t_i(u_i+v)Y,\ 1\le i\le3\rangle_{K[v,u_1,u_2,u_3]} .
$$
Give $X,Y$ degree zero and the four variables degree one.

\newpage

# 3. Why the residue modulo three appears

At degree $j$, we need at most $3j+2$ vectors to span $M_j$. Keep $v^j X,v^j Y$ and $v^{j-b}u_i^bY$ for $1\le b\le j$. Eliminate other $X$ terms by (3). Two reductions of $u_i u_l X$ imply
$$
 (t_i+t_l)u_i u_lY=v(t_i u_l+t_l u_i)Y \quad(i\ne l),
$$
so every mixed $Y$ term reduces by decreasing its total $u$-degree.

For independence, let $s,t$ now be indeterminates. Send $X,Y$ to $s,t$ and substitute the four cubic forms
$$
 v\mapsto\prod_{i=1}^3(s+t_i t),\qquad
 u_i\mapsto t_i t\prod_{l\ne i}(s+t_l t).
$$
This respects the relations. The cubics span the binary cubics: evaluating at $(t_i,1)$ isolates the $i$th $u$-form and $(1,0)$ isolates the $v$-form. Products of $j$ cubics times linear forms span the entire space of degree $3j+1$ binary forms (split each monomial). Its dimension is $3j+2$, so the map is an isomorphism on that piece.

The $n$th powers of the four cubics span the same space as
$s^{3n},s^{2n}t^n,s^nt^{2n},t^{3n}$ by Frobenius. At $j<n$ there is nothing to quotient out. At $j=n+b$ the removed monomials have $s$-exponents in the four integer intervals
$$
 [an,an+3b+1],\qquad a=0,1,2,3.
$$
Indeed these are the four powers times all forms of degree $3b+1$. There are three intervening gaps of size $(n-3b-2)_+$, with no gaps at the ends. Thus
$$
 L_n=\sum_{j=0}^{n-1}(3j+2)+3\sum_{b\ge0}(n-3b-2)_+
     =2n^2-\mathbf1_{\{n\equiv 2\pmod 3\}} .
$$
For $n=3a+1$ the second sum before multiplying by three is $a(3a+1)/2$; for $n=3a+2$ it is $3a(a+1)/2$. Substitution in $Z_n=d^{-2n^4+L_n}$ proves the claimed equality examples. This calculation does not apply Frobenius to a complex tensor. It counts the binary-characteristic constraints in the support of (2).

\newpage

# 4. Bounds for arbitrary complex AME states

Order the $2n^4$ vertices of the contraction graph and let $j_w$ be the number of neighbors earlier than $w$. A leg joining an earlier tensor is treated as input, any other leg as output. The corresponding flattening of the tensor has operator norm $d^{-\min(j_w,5-j_w)/2}$. Its smaller side has at most two legs, and the reduced density there is maximally mixed. For zero legs on one side the norm is one. The statement also holds after conjugating or transposing.

Contract in order. At each step the frontier vector, indexed by the open legs, changes by this flattening tensored with identities on untouched legs, up to permutations. No trace of an identity on a closed wire is introduced: all arrows go forward in this order. Starting and ending with scalars gives
$$
 |Z_n|\le d^{-C/2},\qquad C=\sum_w\min(j_w,5-j_w).
 \tag{4}
$$
In general the loss from $4n^4$ in $C$ is the sum of the two deficits $(2-j_w)_+$ and $(j_w-3)_+$ over all vertices. We count them separately.

## One order for every index

Represent the four coordinates by $0,\ldots,n-1$. Process the sites in ascending order of $r_1+r_2-r_3-r_4$. At each site process both tensors consecutively. No edge other than the same-site matching preserves this height. Before the matching is counted the two incoming degrees are
$$
 a=\#\{i\le2:r_i=n-1\}+\#\{i>2:r_i\ne0\},\qquad
 b=\#\{i\le2:r_i\ne0\}+\#\{i>2:r_i=n-1\}.
$$
Here $a$ belongs to the conjugate and $b$ to the ordinary tensor. Process the one with larger incoming degree first, breaking ties arbitrarily. The final pair of degrees, sorted as a multiset, is $\{\max(a,b),1+\min(a,b)\}$.

The lower deficit for the pair is $[a=0]+[b=0]+[a\le1,\ b\le1]$, by checking the smaller degree first. There are $(n-1)^2$ sites for each of the first two indicators. For the third there are $(2n-3)^2$ sites with no coordinate $n-1$: at most one nonzero coordinate in each half. If any coordinate is $n-1$, it contributes to both counts and all others must be zero, giving four more. Replacing $r_i$ by $n-1-r_i$ sends $(a,b)$ to $(4-b,4-a)$ and hence interchanges the total deficits. Consequently
$$
 C/2=2n^4-\big(2(n-1)^2+(2n-3)^2+4\big)=2n^4-6n^2+16n-15.
$$
At $n=2$ this is 25, exactly $E_2$.

\newpage

# 5. Two finite certificates

The search used local changes of a permutation. For a proof, only the resulting orders and their scores matter. The files **order4.txt** and **order8.txt** are part of the finite certificates.

Label sites by base-$n$ integers $i$ with four digits from 0 to $n-1$. The conjugate tensor at site $i$ gets label $i$, the ordinary tensor gets $i+n^4$. Thus the neighbors of $i<n^4$ are $i+n^4$ and
$$
 i+n^4+s\left(1-n\left[\left\lfloor i/s\right\rfloor\bmod n=n-1\right]\right)
 \quad\text{for }s=1,n,n^2,n^3 .
$$
Order the labels as listed. For every such edge increment the incoming degree of its later endpoint. The counts, with $C$ from (4), are
$$
\begin{array}{c|rrrrrr|r}
 n\backslash j&0&1&2&3&4&5&C\\\hline
 2&1&5&10&10&5&1&50\\
 4&8&16&232&229&22&5&960\\
 8&38&109&3955&3935&119&36&16008
\end{array}
$$
The first row uses Section 4. The other rows are directly verifiable by **orders.py**, independently checked by matching open half-edges in **audit.py**. The check includes the exact-permutation requirement. The method gives 480 at index four, optimal by Section 3. At index eight the difference between 8,065 and 8,004 is unresolved.

## What an improved order would show

Every valid order satisfying $C\ge2E_n$ proves (1) at that $n$ for all dimensions and all complex AME states. No order can have $C>2E_n$ at dyadic indices, by the example in Section 3. It is logically possible that the optimal score is smaller than $2E_n$ and the contraction bound still holds. Failure to attain the target by orders would not by itself disprove (1).

Conversely, one may seek a counterexample among uniform superpositions over $d^2$ strings for which every pair projection is bijective. Such a state is AME and its contraction is the number of compatible assignments divided by $d^{2n^4}$. For a violation this number must exceed $d^{2n^2-\mathbf1_{\{n\equiv2\bmod3\}}}$. This gives one concrete counting target; the question allows **arbitrary** complex amplitudes, including states without this support structure.

\newpage

# 6. A distinction invisible after every merger

We give the motivating example separately from the proof of the bounds. Use the binary alphabet space $V=\mathbb F_2^k$, $d=2^k$, and replace (2) by the state
$$
 d^{-1}\sum_{x,y\in V}|x,y,x+y,x+Ay,x+By\rangle. \tag{5}
$$
Assume $A,B,I+A,I+B,A+B$ all invertible. Again any two symbols determine $(x,y)$, so the state is AME. It is a qubit stabilizer state: its support is a linear subspace, and the uniform superposition is stabilized by the translations in that subspace and the phase characters in its orthogonal complement. Those commuting Pauli groups together have full stabilizer size.

**All states (5) at the same $k$ are locally equivalent after any specified merger of two parties.** Indeed take the first two of the three remaining singletons as coordinates $a,b$. The third has form $Pa+Qb$ with $P,Q$ invertible by the pair property. Change bases by $a\mapsto Pa,b\mapsto Qb$ and let the merged party compute the new pair from its two symbols, another invertible linear map. In these bases the state is
$$
 d^{-1}\sum_{u,v}|u,v,u+v,(u,v)\rangle.
$$
All maps are permutation unitaries, in fact local Clifford operations within the new groups. Coarsening further preserves equivalence. Every replica contraction for any proper merger therefore agrees: local basis changes cancel on matched legs. No simultaneous choice of these changes across different mergers is required.

**Full contraction.** In Section 7 we prove that with $r=\operatorname{rank}_{\mathbb F_2}(AB+BA)$,
$$
 -\log_2 Z_4=480k+5r,\qquad S_4^{(5)}=\frac52k+\frac{5r}{192}. \tag{6}
$$
A direct finite check, independent of this formula, also suffices for the next example. Encode each column by an integer with the first coordinate in the least significant bit. At $k=3$ take
$$
\begin{array}{c|cc|c|c}
 & A&B&r&-\log_2 Z_4\\\hline
 \psi_0&(2,4,3)&(4,3,6)&0&1440\\
 \psi_1&(3,5,2)&(6,4,1)&2&1450
\end{array}
$$
The five invertibility tests hold in each case. The commutator columns are respectively $(0,0,0)$ and $(5,5,7)$. Thus $S_4^{(5)}$ differs by $5/96$ bits. The numerical entries follow as well by binary row reduction of (3) with $t_i$ replaced by $I,A,B$: there are 1,536 input bits, and each independent constraint costs one bit in $-\log_2 Z_4$.

\newpage

# 7. The commutator calculation

As in Section 2 take the graded quotient of the binary coordinate functionals. Let $X(h),Y(h)$ be linear in a column $h\in V$ representing a linear functional by dot product. Write $T_1=I,T_2=A^\top,T_3=B^\top$. The equations are
$$
 u_iX(h)=(u_i+v)Y(T_i h). \tag{7}
$$
First omit the fourth powers. Pure $v^j X$ survives freely. Eliminate $X$ everywhere else. The full set of relations left on $Y$ is generated by comparing two reductions of $u_i u_l X$:
$$
 u_i u_l Y(h)=v\{u_iY(F_{il}h)+u_lY(F_{li}h)\},\qquad
 F_{il}=T_l(T_i+T_l)^{-1}.
 \tag{8}
$$
Indeed each mixed $X$ monomial has one choice for each $u_i$ dividing it; differences of choices are multiples of those comparisons, and no relation mixes different leading $X$ monomials except by cancellation. All $F_{il}$ are invertible and $F_{il}+F_{li}=I$.

Reduce mixed $Y$ terms by (8), lowering total $u$-degree. Before accounting for ambiguities this leaves $3j+2$ copies of $V$ in degree $j$, exactly as in Section 3. There are no ambiguities below degree three. In degree three only $u_1u_2u_3Y$ can be reduced in different ways.

## The degree-three discrepancies

Write $i,l,m$ for distinct indices from $\{1,2,3\}$. For the triple monomial we can use just two comparisons, of $1$ with $2$ and of $1$ with $3$. The third is already their sum **before** normalizing by the invertible leading matrices: comparing $2$ to $3$ on the same vector equals comparing both to $1$. This remains true for arbitrary multiples bearing the triple factor.

A combination of the two comparisons is equivalently a sum of (7) over indices $i$, each with coefficient $h_i$ and monomial multiplier $u_lu_m$, subject to $\sum h_i=0$. The two free coefficients are $h_2,h_3$; the top $Y$ term cancels exactly when $\sum T_i h_i=0$. Thus all residual relations from this ambiguity arise from
$$
 \sum_i h_i=\sum_i T_i h_i=0,\qquad v\sum_i u_lu_mY(T_i h_i)=0,
$$
where in the sum $\{l,m\}$ is the complement of $i$. The parameter space of such triples has dimension $k$: choose $h_2$ freely, solve for $h_3$ using $T_1+T_3$ and take $h_1=h_2+h_3$.

\newpage

# 7.1. Counting the remaining constraints

By (8) the discrepancies are $v^2\sum_i u_iY(D_i)$, where
$$
 D_i=F_{im}T_l h_l+F_{il}T_m h_m
     =(F_{im}F_{il}+F_{il}F_{im})g_i,\qquad
 g_i=(T_i+T_l)h_l=(T_i+T_m)h_m .
$$
For each $i$, $g_i$ parametrizes the triples bijectively. Every projection to $D_i$ has rank $r$. In fact $F_{il}=(I+T_iT_l^{-1})^{-1}$, and inverting either invertible factor in a commutator preserves rank by multiplication on both sides. Thus the rank here is the commutator rank of $T_iT_l^{-1}$ and $T_iT_m^{-1}$. For $i=1$ this is immediate. Otherwise one of $T_l,T_m$ is $I$, and $[P,PQ]=P[P,Q]$ gives the same result. Transposition preserves rank.

The joint rank is also $r$. Put $P=T_2,Q=T_3$. For each $w$ with $PQw=QPw$ take
$$
 h_1=(P+Q)w,\qquad h_2=(I+Q)w,\qquad h_3=(I+P)w.
$$
These satisfy both cancellations and depend injectively on $w$. For every $i$, $(T_l+T_m)^{-1}T_i h_i=T_i w$, because the required products commute on $w$. Hence $D_i=T_m T_l w+T_l T_m w=0$. This exhibits $k-r$ common kernel dimensions. Degree three therefore contributes $11k-r$.

## Degree four and above

At degree four before truncation, the only leading monomials admitting more than one pair choice have the triple factor. Each cancellation at their leading term is a variable times a degree-three cancellation. This exhausts the discrepancies: eliminate in decreasing total $u$-degree, choosing one normalized relation for each reducible monomial and each basis vector. Each extra row reduces first to a difference at the same monomial, hence to a multiple of the preceding discrepancy, with any further pair reductions performed by the chosen rows. At degree four multiplying the degree-three reductions by a variable is valid modulo the chosen rows and the $v$-multiples of the same discrepancies (the only possible lower triple ambiguity is $vu_1u_2u_3$).

Truncation removes $v^4X,v^4Y,u_i^4Y$, and $u_i^4 X$ reduces to the further removal of $vu_i^3Y$ by (7). This leaves $6k$ dimensions in $v^3u_iY$ and $v^2u_i^2Y$. The $v$-multiples of discrepancies cost $r$ in the first group. Multiplication by $u_i$ has projection $D_i$ in the corresponding square slot in the second group; other terms reduce into the first group. Each such map has rank exactly $r$ because it already factors through the joint image of rank $r$. Thus $6k-4r$ remain.

\newpage

# 8. The obstruction to collapse

At degree five only $v^3u_i^2Y$ can remain. For $l\ne i$, reduce $u_i^4u_lY(h)=0$ successively by (8). Terms with $u_i^4$, $vu_i^3$ or $v^4$ vanish, leaving
$$
 v^3 u_i^2 Y(F_{il}F_{li}^2 h)=0 .
$$
The coefficient matrix is invertible. There are no higher terms because the module is generated in degree zero. Summing the dimensions at degrees zero through four gives
$$
 2k+5k+8k+(11k-r)+(6k-4r)=32k-5r.
$$
Subtracting this binary nullity from $2k\cdot 4^4$ proves (6).

## Consequence for the five-party genuine multi-entropy

The five-party genuine multi-entropy $GM_n^{(5)}(b)$ of [2, Eq. (8)] is $S_n^{(5)}$ plus terms depending only on proper groupings, with a free coefficient $b$. In particular, for any **fixed** $b$ the two examples of Section 6 differ by the same $5/96$ bits in $GM_4^{(5)}(b)$. All lower quantities at this index are well-defined: the support equations are homogeneous and have at least the all-zero solution, with no phase cancellation. Any coarser partition can be reached by a pair merger followed by additional grouping.

It follows that no function of the full list of labeled proper-grouping multi-entropies at the same index can reproduce this genuine quantity on all pure qubit stabilizer states, even allowing all four-party groupings. In particular there is no state-independent linear reduction to two- and three-party data. This addresses the qubit question in [2, Section 9] related to the conjecture in [1]; the Gaussian result in [2] concerns a different state class.

## Scope of the calculation

The five-party states have three qubits per party in the separating pair. The computation gives neither a minimal-qubit claim nor a classification of AME tensors. Section 7 uses special properties of index four. For higher powers of two the higher-degree discrepancies and their multiples may interact with truncation. The field example evades this issue through an exact parametrization by binary forms. No general complex tensor is assumed to admit such a parametrization.

\newpage

# 9. Verification and references

## Independent checks

The numerical results can be reproduced with Python 3.10 or later, standard library only. The programs use no approximate matrix rank.

- **orders.py** checks permutations and computes incoming degrees by visiting every directed incidence from the conjugate side. **audit.py** independently visits the vertices in order, creating or consuming half-edges keyed by color and ordinary site. It includes malformed orders and overclaimed scores. The supplied lists are sufficient to check Section 5 without rerunning the optimization.
- **rank.py** implements the untranslated binary equations on the torus, with bit-packed rows. At $d=4$, the binary nullities at $n=2,4,8$ are respectively 14, 64 and 254; the exponents in base four are 25, 480 and 8,065. **graded.py** expands the polynomial relations in each degree using sparse sets. It compares 50 admissible matrix pairs at $n=4$ against both (6) and direct binary elimination.
- **audit.py** checks every two-symbol projection of the two examples and computes all 51 set partitions with at least two blocks. The second method applies a binary Fourier transform to the last three parties of (5), producing a bipartite graph state. Summing out the first two fields forces linear constraints on the other three. Equivalently this gives a transpose calculation with the shift directions reversed; these two signs are also interchanged by reflecting the torus. The two methods agree on all 102 contractions. These finite tests support but do not replace the analytical arguments.

## Sources

1. S. Akella, N. Iizuka and A. Miyata, [Genuine Multi-Entropy in the Toric Code](https://arxiv.org/abs/2607.06050v2), abstract, introduction and Section VI.
2. H. A. Camargo, N. Iizuka and M. Nishida, [Collapse of Genuine Multi-Entropy in Gaussian States](https://arxiv.org/abs/2612.15680v1), Eqs. (4), (8), (36) and Section 9. We follow their normalizations, using bits.
3. B. Czech, Y. Feng, J. Harper, X.-X. Ju and Y. Zhao, [Rényi Multi-entropy for Stabilizer States: A Finite Field Gauss Sum Problem](https://arxiv.org/abs/2610.26814v1), Sections 2, 4.4 and 5–6.
4. A. Bernal, [On the Existence of Absolutely Maximally Entangled States of Minimal Support](https://arxiv.org/abs/1603.06082v2), Theorem 1 and Section 3.
5. N. Ramadas and A. Lakshminarayan, [Local unitary equivalence of absolutely maximally entangled states constructed from orthogonal arrays](https://arxiv.org/abs/2411.04096v1), on local-unitary invariants of AME states.
