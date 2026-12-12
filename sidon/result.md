# Joint residue budgets for weighted Sidon prefix certificates

## Exact statement

Fix integers \(0\le U\le X\), \(H\ge0\), a finite Sidon set \(B\subseteq[1,U]\), and integer quotas \(q_t\ge0\) for \(U\le t\le X\). A continuation is a finite Sidon set \(A\subseteq[1,X]\) with \(A\cap[1,U]=B\) and \(|A\cap(U,t]|\ge q_t\) at every \(t\). Sidon means that the positive differences of increasing pairs are all distinct.

Write \(E=\Delta B\) for the occupied old lag labels and put \(D=[1,H]\setminus E\). Give labels in \(D\) nonnegative integer weights \(w(d)\). Take a finite collection of pools \(K_i\subseteq D\), with moduli \(m_i\ge2\), and allow the pools to overlap. Work in the product \(\Gamma=\prod_i\mathbb Z/m_i\mathbb Z\), using a trivial group when the collection is empty. Each \(d\in D\) has signature

\[
\sigma(d)=(\mathbf 1_{d\in K_i})_i\in\Gamma.
\]

A pair is charged when its greater endpoint is selected at a site \(x>U\), provided its lag is at most \(H\). Its charge is its weight and its signature. Repeated pairs at the same lag, in the relaxed scan, are charged with multiplicity.

**Positional lower table.** Set \(K=\max_{U\le t\le X} q_t\). Scan all integer sites \(x=U+1,\ldots,X\). A state at cutoff \(t\) has a recent set \(R\), a number \(k\le K\) of added marks, and a residue \(\rho\in\Gamma\). The recent set contains exactly the already selected marks \(a\le t\) with \(t<a+H\). At \(U\), initialize the state \((\{a\in B:U<a+H\},0,0)\) at cost zero if \(q_U=0\), and otherwise initialize no state.

At \(x=t+1\), a skip has zero cost and retains the count and residue. A take is allowed if \(k<K\), \(x-b\notin E\) for every \(b\in B\), and all differences \(x-a\) with \(a\in R\) belong to \(D\). It increments the count and adds the cost and residue increments

\[
\sum_{a\in R}w(x-a)
\qquad\text{and}\qquad
\sum_{a\in R}\sigma(x-a).
\]

Either transition must give a count at least \(q_x\). Update the recent set by inserting \(x\) exactly on a take and then removing all \(a\) with \(a+H\le x\). At each state store the minimum incoming cost, with an absent value for an unreachable state. For \(\rho\in\Gamma\), let \(P_\rho\) be the minimum cost over terminal states with count \(K\) and residue \(\rho\), or absent if there is no such state.

**Label upper table.** List \(D=\{d_1,\ldots,d_s\}\) in any order. At layer zero, residue zero has value zero and all other values are absent. Each next layer keeps the prior value at the same residue, and also permits a single use of \(d_j\) adding \(w(d_j)\) and \(\sigma(d_j)\). Take the maximum of the feasible incoming values. Equivalently, with an absent summand dropped,

\[
L_j(\rho)
=\max\{L_{j-1}(\rho),\ L_{j-1}(\rho-\sigma(d_j))+w(d_j)\}.
\]

Put \(L_\rho=L_s(\rho)\). A missing label value means the residue has no binary label realization.

**Conclusion.** If for every \(\rho\in\Gamma\) at least one table has an absent terminal value, or both values exist and \(P_\rho>L_\rho\), there is no continuation. The converse for the underlying relaxation is exact. The check passes a branch if and only if there is a quota-respecting scan path of count \(K\) and a subset of \(D\) having the same residue, with scan cost no larger than the subset's weight.

## Complete proof and verification interface

First, if a continuation exists, retain \(B\) and its first \(K\) new marks. The new counts change to the minima of their original values and \(K\), which are still at least their quotas. Sidon uniqueness is inherited. The trimmed continuation has exactly \(K\) additions. Its terminal residue may change under trimming, so the criterion checks every residue.

The scan path of that same trimmed set is admissible at every step. Its decision at \(x\) sees precisely the earlier marks producing lags in \([1,H]\), because \(1\le x-a\le H\) is equivalent to \(t<a+H\) for \(x=t+1\). The old-lag guards hold by uniqueness. Expiration is permanent, so updating the recent sets by insertion and expiration is exact. Each pair with greater endpoint \(>U\) and lag at most \(H\) is counted once. Induction on the scan layers identifies the positional value at a state with the cheapest path to it, since every compatible path has one last skip or take and its costs and allowed successors depend only on the state.

By induction on the label layers, \(L_j(\rho)\) is the maximum weight of a subset of \(\{d_1,\ldots,d_j\}\) with signature sum \(\rho\). Such a subset either omits \(d_j\), or contains it and has a remaining subset of residue \(\rho-\sigma(d_j)\). The proof permits the same label to contribute to several pool coordinates while allowing it only once as a label. In particular \(L_\rho\) is the exact joint budget, including for overlapping pools.

For the trimmed continuation, the charged pairs inject into \(D\). Their image has the same total weight and residue as the scan, and so

\[
P_\rho\ \le\ \text{weight of the actual scan}\ \le\ L_\rho .
\]

Both values exist in this branch. This proves the stated obstruction. For the converse in the relaxation, if \(P_\rho\le L_\rho\) with both present, take a path and a subset attaining their respective optima. Conversely any such pair of witnesses gives this inequality. The two witnesses can use different lag multiplicities while sharing the same residue and satisfying the weighted comparison. This is the precise scope of the relaxation.

One specification can use finite maps with absent entries throughout. Alternatively, the sound direction may accept any verified lower table for positional costs and upper table for label budgets, together with certificates of unreachability when used. The local verification orientations are that a next lower value is at most the previous lower value plus the scan charge on each allowed transition, and a next upper value is at least the previous upper value plus the label charge on each binary transition. Induction gives the same terminal contradiction. Exact recurrences supply a canonical checker and give the converse above. There are at most \((K+1)2^H|\Gamma|\) positional states per layer and \(|\Gamma|\) label states per layer. Only the fixed old set is queried outside the recent state. The terminal test can also use a different weight function for each prescribed residue by replaying both tables with that function and reading its designated branch. The example below needs one common weight function.

## Consumer on the real 9/12 profile

Fix \(B=\{1,2\}\) through \(U=2\), \(q_9=2\), \(q_{12}=3\), with the other quotas zero, and take \(H=5\). The old guard excludes 3. There are 65 size-three positional choices with at least two sites by 9, of which 30 survive the short guard forbidding lag 1 between new sites. Put

\[
D=\{2,3,4,5\},\qquad
K_1=\{2,3\},\quad K_2=\{3,4\},\quad m_1=m_2=2,\qquad
(w(2),w(3),w(4),w(5))=(1,2,2,1).
\]

The branch table is as follows. The example additions in column four attain the relaxed path minimum. The final column is an unused-label subset attaining the abstract budget.

| Residue \((r_1,r_2)\) | Positional choices | \(P_\rho\) | Minimum-cost additions | \(L_\rho\) | Attaining label subset |
| --- | ---: | ---: | --- | ---: | --- |
| \((0,0)\) | 7 | 7 | \(\{5,7,12\}\) | 6 | \(\{2,3,4,5\}\) |
| \((0,1)\) | 9 | 5 | \(\{7,9,11\}\) | 4 | \(\{2,3,5\}\) |
| \((1,0)\) | 7 | 6 | \(\{4,9,12\}\) | 5 | \(\{3,4,5\}\) |
| \((1,1)\) | 7 | 5 | \(\{4,9,11\}\) | 4 | \(\{2,4,5\}\) |

The positional column is obtained by scanning \(4\le a<b<c\le12\), \(b\le9\), \(b-a,c-b\ge2\), and charging the nine differences

\[
a-1,\ a-2,\ b-1,\ b-2,\ c-1,\ c-2,\ b-a,\ c-a,\ c-b .
\]

For an independent check of the budget column, pick the indicator \(z\in\{0,1\}\) of lag 3. The indicators of 2 and 4 are then \(r_1\mathbin{\mathrm{xor}}z\) and \(r_2\mathbin{\mathrm{xor}}z\). Retain 5, whose weight is positive and which affects neither residue. Maximizing over the two values of \(z\) gives the displayed budgets. All four branches contain actual integer paths and binary witnesses, and each gap \(P_\rho-L_\rho\) is one. The theorem rules out the two quotas jointly.

## Strictness, nonvacuity and boundaries

- **An ordinary scalar budget and either of these pools alone have a surviving mixture for all nonnegative weights.** For \(K_1\) average the short-use vectors of \(\{4,8,12\}\) and \(\{7,9,12\}\). For \(K_2\) average those of \(\{4,9,12\}\) and \(\{6,8,12\}\). Each half mixture on all positive lags is exactly the binary indicator of \(\{2,3,4,5,6,7,8,10,11\}\). In each case the two positional choices and the binary mask all have even usage in the indicated pool. For every weight at least one choice has weighted cost at most that mask, even if the costs depend on the one observed residue. Every label statement restricts naturally to a shorter horizon that still includes the observed pool.
- **The joint budget is strictly stronger than its XOR projection at the displayed weight.** The XOR keeps only the parity of \(N_2+N_4\). In its even branch the minimum and budget are 5 and 6. In its odd branch they are both 5. The joint budget distinguishes the incompatible full residues within each projection. The older C12 example separates this same profile by XOR with a different weight, \((3,3,2,1)\).
- **Adding separate deductions for overlapping pools is unsound.** The actual Sidon set \(\{1,2,6,8\}\) uses the short new labels \(\{2,4,5\}\). It realizes branch \((1,1)\) and spends 4. Summing independent least omissions gives the false budget \(6-\min(1,2)-\min(2,2)=3\). Both pools can omit the same label 3. This same set meets the early quota and the weaker terminal quota of two, so a true continuation remains feasible under the same weight, pools and earlier requirement. The individual original quotas have true Sidon continuations with additions \(\{4,9\}\) and \(\{5,10,12\}\), respectively.
- **A shorter horizon can pass.** At \(H=4\), with the same pools and restricted weights, \(\{5,7,12\}\) has new counts \((N_1,N_2,N_3,N_4)=(0,1,1,1)\). It gives branch \((0,0)\) with both positional minimum and budget equal to 5, although the original two quotas are infeasible.
- **Absent states and zero horizon.** The pool \(\{2\}\) modulo 3 has no binary residue 2. The relaxed additions \(\{4,6,9\}\) give two uses of lag 2, so the label table can remove a residue with a valid positional path. With \(H=0\) only residue zero is realized and every lag cost vanishes. The check then detects path unreachability alone. At \(U=X\), the root quota decides whether the initial positional state exists.

