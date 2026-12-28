# Axiomatic Classification of Step-0 Finite-Capacity Sequential Poset Growth Laws: Order-Intrinsic Support, the (q, R) Ancestor-Radius Phase Diagram, Pareto Minimality of Cov(2,2), and Universal Bell-Causality Impossibility

> **Preprint Version 1.0.** Isolated zero-float Python verification (`python -I`, Python 3.12.8): exit 0 in 0.057 s (canonical payload SHA-256 `b1226d138fc48a8e...`). Finite checks do not replace peer review of the general theorems.

**Author:** Nanjie Ma  
**Affiliation:** Independent Researcher  
**Email:** phoenix-mx@hotmail.com  
**ORCID:** 0009-0002-4415-1209  
**Date:** December 13, 2026  
**MSC2020:** Primary 06A07, 05A15; Secondary 83C27, 60C05  
**Keywords:** Combinatorics; partial orders; sequential growth; covering processes; causal sets; Bell causality; order-intrinsic support; zero-float verification

---

## Abstract

Rideout--Sorkin classical sequential growth (CSG) is characterized axiomatically among past-first poset birth processes by Bell causality and discrete general covariance, yielding a coupling sequence $\{t_k\}$. By contrast, bounded-valence covering growth $\mathrm{Cov}(2,2)$ tracks scarce local out-capacity (ports) on the current poset rather than selecting arbitrary past down-sets, and violates Rideout--Sorkin Bell causality already at three elements. This raises a clean axiomatic question: without stipulating Hasse covers or $\mathrm{Cov}(2,2)$ in advance, which step-0 finite-capacity sequential poset growth laws are order-intrinsic, non-halting, and capable of non-linear causality (both splits and joins)?

We prove four sharp classification theorems:

1. **Order-Intrinsic Support Characterization (Theorem 1):** Among monotone finite-capacity step-0 sequential poset growth rules starting at the singleton, past-intrinsic consumption $C(P_n, A) = C(D)$ (depending solely on the generated strict down-set $D = \downarrow A$) guarantees $100\%$ linear-extension invariance of legality. Conversely, raw non-antichain attachment consumption (Georgiou-type) fails order-intrinsic legality at $n = 3$, and spectator-sensitive consumption fails at $n = 4$.
2. **Exact All-$(q, R)$ Ancestor-Radius Phase Diagram & Hasse-Cover Forcing at $q = 2$ (Theorem 2):** Under uniform capacity $q \ge 1$ and radius-$R$ Hasse-ancestor consumption ($R \in \{1, 2, \dots, \infty\}$):
   - whenever $R \ge q + 1$ (including full down-set consumption $R = \infty$), **every** reachable poset halts at $|P| \le q + 1$;
   - whenever $R = q$, **every** reachable poset of size $|P| \ge q + 2$ collapses to the pure $1$D chain $C_{|P|}$ (zero splits, zero joins);
   - at minimal binary capacity $q = 2$, the non-collapse condition $1 \le R \le q - 1$ **uniquely forces $R = 1$ (Hasse-cover consumption only)**, yielding $\mathrm{Cov}(2,2)$;
   - the boundary $R = q - 1$ is sharp: at $(q, R) = (3, 2)$, the infinite stacked diamond chain $D_4^{(m)}$ ($3m + 1$ vertices) obeys radius-$2$ spend $\le 3$ everywhere with $m$ splits and $m$ joins.
3. **Unique Pareto Minimality and Capacity Monotonicity of $\mathrm{Cov}(2,2)$ (Theorem 3):** Among all non-halting, order-intrinsic, step-0, zero-running-parameter, finite-capacity split-and-join classes $\mathrm{Cov}(S, q)$ ($1 \in S$), $\mathrm{Cov}(2,2)$ is the unique Pareto minimum in $(q, \max S)$, with conservation law $L + P_{\mathrm{port}} = qN$ and monotone residual capacity ($\Delta P_{\mathrm{port}} \ge 0$ at every birth) if and only if $\max S \le q$.
4. **Universal Finite-Capacity vs. Bell-Causality Impossibility (Theorem 4):** For **any** legal-implies-positive sequential poset growth law whose unique minimum has finite out-capacity $q_0 < \infty$, Bell causality holds vacuously at $q_0 = 1$ (pure chain) and **must fail at exact sharp cardinality $n = q_0 + 1$** for every $q_0 \ge 2$ (witnessed by the star $S_{1, q_0}$).

All theorems are accompanied by a pure-Python zero-float exhaustive verification script (exit 0 in $< 0.1$ s) reproducing all small-order universes, exact sharp witnesses, and the Companion 28 forced Bell-pair sequence $0, 0, 2, 14, 170$.

---

## 1. Introduction and Axiomatic Setting

In discrete sequential poset growth, two contrasting dynamical paradigms share the language of finite rooted partial orders built one new maximal element at a time:
- **Past-first Bell-causal laws** (Rideout--Sorkin classical sequential growth [Rideout--Sorkin 2000]): each newborn samples a precursor subset $S$ of the entire already-grown poset, taking $\downarrow S$ as its strict past with no vertex out-capacity cap. Rideout and Sorkin proved that Markovianity, discrete general covariance, and Bell causality uniquely classify this family by a coupling sequence $\{t_k\}$.
- **Frontier/capacity-first laws** (covering growth $\mathrm{Cov}(2,2)$ [Companion 28; Companion 30; Covering Process Consolidation `10.5281/zenodo.24489947`]): each element is born with scarce finite out-capacity (two ports) consumed by upper covers, violating Rideout--Sorkin Bell causality already at $n = 3$.

Previous work studied $\mathrm{Cov}(2,2)$ after stipulating Hasse-cover consumption and valence $(2,2)$ from the start. Here we ask the converse axiomatic question: starting only from **step-0 well-foundedness**, **uniform finite out-capacity $q \ge 1$**, and **order-intrinsic support** (without stipulating Hasse covers or arity $(2,2)$ in advance), what sequential poset growth classes survive non-halting and non-linear causality (both splits and joins)?

### Formal Setup

A *step-0 finite-capacity sequential poset growth rule* starts from the singleton $P_1 = \{r\}$ ($n = 1$). At step $n \to n + 1$, a new maximal element $v$ attaches above a nonempty subset $A \subseteq P_n$, generating its strict causal past $D := J^-(v) = \downarrow A \subseteq P_n$. Each element starts at birth with uniform finite integer out-capacity $q \ge 1$ (zero running parameters). Each birth $(P_n, A)$ decrements by $1$ the remaining capacity of every vertex in a *consumption set* $C(P_n, A) \subseteq D$ (never replenished), and is legal if and only if every $u \in C(P_n, A)$ currently has remaining capacity $\ge 1$.

A rule has **order-intrinsic support** (discrete general covariance of legality) if a finite labelled poset $P$ is reachable along *some* legal birth sequence if and only if **every** linear extension of $P$ is a legal birth sequence.

**Epistemic Scope Boundary.** This work is a contribution in order theory and the axiomatics of sequential poset growth. It does **not** force $q = 2$ over $q \ge 3$ without a minimality or economy principle; it does **not** derive $3+1$ Lorentzian geometry, spacetime events, Einstein dynamics, or QFT from covering combinatorics (which is excluded at the fine level by Companion 30); and it does **not** occupy leftover interpolating sequential type.

---

## 2. Theorem 1: Order-Intrinsic Support Characterization

### Theorem 1 (Order-Intrinsic Support)

1. *(Sufficiency of past-intrinsic consumption):* If $C(P_n, A) = C(D)$ depends solely on the isomorphism class of the generated strict down-set $D = \downarrow A$, then every reachable poset $P$ has order-intrinsic support: for every vertex $u \in P$, the total capacity consumed along any linear extension of $P$ equals $c_P(u) = |\{v \in P \setminus \{u\} : u \in C(J^-_P(v))\}|$, independent of the linear extension.
2. *(Failure of raw non-antichain attachment consumption at $n = 3$):* Under Georgiou-type raw attachment consumption $C(P_n, A) = A$ allowing comparable pairs at $q = 2$, the $3$-chain $C_3 = (0 \lessdot 1 \lessdot 2)$ is reached both via $A_2 = \{1\}$ (leaving root $0$ with capacity $1$) and via $A_2 = \{0, 1\}$ (leaving root $0$ with capacity $0$). Hence attaching $3 \gtrdot \{0\}$ to build $P_4 = \{0 < 1 < 2,\; 0 < 3\}$ is legal along one birth history and illegal along another on the same intermediate poset $C_3$.
3. *(Failure of spectator-sensitive consumption at $n = 4$):* If $C(P_n, D)$ adds the root $r$ whenever an incomparable spectator $w \in P_n \setminus D$ exists, then on $P_4 = \{0 < 1 < 2,\; 0 < 3\}$ at $q = 2$, linear extension $(0, 1, 2, 3)$ is legal while linear extension $(0, 1, 3, 2)$ fails legality at vertex $2$ because spectator $3$ triggers an extra spend on root $0$.

*Proof.* (1) Along any linear extension $(v_1, \dots, v_n)$ of $P$, every strict predecessor $u \prec_P v_k$ must appear before $v_k$, so the strict down-set of $v_k$ inside the prefix $P_{k-1}$ equals $J^-_P(v_k)$ identically. Hence $C(J^-_P(v_k))$ and the cumulative spend $c_P(u)$ are invariant across all linear extensions of $P$. Parts (2) and (3) follow by direct trace on $C_3$ and $P_4$ (verified exhaustively in Part A of the script, together with $0$ violations across all $52$ unlabeled $\mathrm{Cov}(2,2)$ classes and all $270$ linear extensions for $n = 1..6$). $\square$

---

## 3. Theorem 2: Exact All-$(q, R)$ Ancestor-Radius Phase Diagram

For integers $q \ge 1$ and $R \in \{1, 2, \dots, \infty\}$, define *radius-$R$ Hasse-ancestor consumption* by
$$C_R(D) := \bigl\{u \in D : \mathrm{dist}_{\mathrm{Hasse}}(u, v) \le R\bigr\},$$
where $\mathrm{dist}_{\mathrm{Hasse}}(u, v)$ is the shortest directed path length from $u$ to $v$ in the Hasse diagram of $D \cup \{v\}$ (so $R = 1$ is pure Hasse-cover consumption $C_1(D) = \max(D)$, and $R = \infty$ is full down-set consumption $C_\infty(D) = D$). Let $\mathcal{U}(q, R)$ be the set of all finite rooted posets reachable from the singleton under capacity $q$, consumption $C_R$, and nonempty Hasse antichains of size $\le q$.

### Theorem 2 (All-$(q, R)$ Phase Diagram and Unique Hasse-Cover Forcing at $q = 2$)

1. **Universal Finite Halting ($R \ge q + 1$, including $R = \infty$):** Every poset $P \in \mathcal{U}(q, R)$ satisfies $|P| \le q + 1$.
2. **Universal $1$D-Chain Collapse ($R = q$):** Every poset $P \in \mathcal{U}(q, q)$ with $|P| \ge q + 2$ is the pure $1$D chain $C_{|P|}$ (zero splits, zero joins); any poset containing a split halts at $|P| \le q + 1$.
3. **Unique Radius-$1$ Hasse-Cover Forcing at Minimal Binary Capacity ($q = 2$):** At $q = 2$, $R = 1$ (Hasse covers only) is the **unique** ancestor-consumption radius avoiding finite halting and $1$D-chain collapse, and yields precisely $\mathcal{U}(2, 1) = \mathrm{Cov}(2,2)$.
4. **Exact Sharpness of $R \le q - 1$ at $(q, R) = (3, 2)$:** For every $m \ge 1$, the stacked diamond chain $D_4^{(m)}$ on $3m + 1$ vertices (root $c_0$; for $i = 1, \dots, m$, vertices $a_i, b_i \gtrdot c_{i-1}$ and join $c_i \gtrdot \{a_i, b_i\}$) satisfies $c_{D_4^{(m)}, R=2}(u) \le 3$ for every vertex $u$, hence $D_4^{(m)} \in \mathcal{U}(3, 2)$ with $m$ splits and $m$ joins.

*Proof.*
1. Suppose $P$ is a rooted poset of size $q + 2$ with unique minimum $r$. Any shortest Hasse path from $r$ to $v \in P \setminus \{r\}$ traverses at most $q + 1$ edges, so $\mathrm{dist}_{\mathrm{Hasse}}(r, v) \le q + 1 \le R$ for all $q + 1$ non-root vertices $v$. Hence $c_P(r) = q + 1 > q$, impossible.
2. Let $P \in \mathcal{U}(q, q)$ have $N := |P| \ge q + 2$, and write $d(v) := \mathrm{dist}_{\mathrm{Hasse}}(r, v)$. Since $c_P(r) \le q$, at most $q$ vertices $v \in P \setminus \{r\}$ satisfy $d(v) \le q$. Because $N - 1 \ge q + 1$, some vertex $w \in P$ has $d(w) \ge q + 1$. Let $r = u_0 \lessdot u_1 \lessdot \dots \lessdot u_q \lessdot u_{q+1}$ be a shortest Hasse path of length $q + 1$ from $r$. The $q$ vertices $u_1, \dots, u_q$ lie at distances $1, \dots, q$ from $r$ and therefore exhaust all $q$ units of $r$'s capacity. No other vertex can have $d(v) \le q$, so $u_1, \dots, u_q$ are the unique vertices at distances $1, \dots, q$, forming an initial chain $u_0 \lessdot \dots \lessdot u_q$.
   By induction on $k = q, \dots, N - 1$, suppose $\{u_0, \dots, u_k\}$ is a pure chain below all remaining elements of $P$. Vertex $u_{k - q + 1}$ has already been consumed $q - 1$ times by $\{u_{k - q + 2}, \dots, u_k\}$ (at distances $1, \dots, q - 1$), leaving only $1$ unit of capacity. Every Hasse child $z$ of $u_k$ satisfies $\mathrm{dist}_{\mathrm{Hasse}}(u_{k - q + 1}, z) \le q = R$ (along $u_{k-q+1} \lessdot \dots \lessdot u_k \lessdot z$) and thus consumes $u_{k - q + 1}$. Consequently $u_k$ has at most one Hasse child $u_{k+1}$, forcing $P = C_N$.
3. At $q = 2$: $R \ge 3$ halts at $N \le 3$, and $R = 2$ collapses every $N \ge 4$ to $C_N$ (leaving only the dead-end V-shape $V_3$ at $N = 3$). Thus $R = 1$ is uniquely forced and yields $\mathcal{U}(2, 1) = \mathrm{Cov}(2,2)$.
4. In $D_4^{(m)}$ under $R = 2$, each $c_i$ ($0 \le i < m$) has children $a_{i+1}, b_{i+1}$ and grandchild $c_{i+1}$ (total spend $3$); each $a_i, b_i$ has child $c_i$ and grandchildren $a_{i+1}, b_{i+1}$ when $i < m$ (total spend $\le 3$); and $c_m$ spends $0$. Hence $D_4^{(m)} \in \mathcal{U}(3, 2)$ for all $m \ge 1$. $\square$

---

## 4. Theorems 3 and 4: Pareto Minimality and Universal Bell Impossibility

### Theorem 3 (Pareto Minimality and Capacity Monotonicity of $\mathrm{Cov}(2,2)$)

For any Hasse-cover ($R = 1$) finite-capacity class $\mathrm{Cov}(S, q)$ with $q \ge 1$ and parent-arity set $S \subseteq \mathbb{Z}_{\ge 1}$ containing $1$ (required for step-0 start at $n = 1$), let $L(P)$ be the Hasse edge count and $P_{\mathrm{port}}(P) := q|P| - L(P)$ the total residual port count:

1. Every $P \in \mathrm{Cov}(S, q)$ satisfies $L(P) + P_{\mathrm{port}}(P) = q|P|$ and $P_{\mathrm{port}}(P) \ge q$ (every maximal element has $q$ free ports), so $\mathrm{Cov}(S, q)$ never halts.
2. Each birth of arity $k \in S$ changes residual capacity by $\Delta P_{\mathrm{port}} = q - k$. Thus $P_{\mathrm{port}}$ is monotonically non-decreasing along **every** birth sequence if and only if $\max S \le q$. In $\mathrm{Cov}(2,2)$, $P_{\mathrm{port}}(P) = 2 + n_{T_1}(P) \ge 3$ for all $|P| \ge 2$; whereas in $\mathrm{Cov}(\{1,2,3\}, 2)$, a legal $T_3$ birth on a $3$-leaf binary tree ($n = 5 \to 6$) strictly decreases $P_{\mathrm{port}}$ from $6$ to $5$ ($\Delta P = -1$).
3. Splitting requires $q \ge 2$ ($q = 1$ yields chains only) and joining requires $\max S \ge 2$ ($\max S = 1$ yields trees only). Therefore $\mathrm{Cov}(2,2)$ ($q = 2, S = \{1, 2\}$) is the **unique Pareto-minimal class** in $(q, \max S)$ among all non-halting, order-intrinsic, step-0, zero-running-parameter, finite-capacity split-and-join sequential poset growth classes (and the unique minimal class under capacity-bounded arity $S = \{1, \dots, q\}$). $\square$

### Theorem 4 (Universal Finite-Capacity vs. Rideout--Sorkin Bell-Causality Impossibility)

*Let $\mathcal{P}$ be any sequential poset growth law (Markov or non-Markov, uniform or state-dependent, any consumption radius $R \ge 1$) in which the unique minimum $r$ has finite Hasse out-capacity $q_0 \ge 1$ (forbidding $d^+(r) > q_0$) and every legal arity-$1$ birth on an unsaturated vertex has strictly positive probability.*
1. *If $q_0 = 1$, every reachable poset is a $1$D chain $C_n$; no incomparable spectator exists, so Rideout--Sorkin Bell causality holds vacuously.*
2. *For every finite $q_0 \ge 2$, Rideout--Sorkin Bell causality **must fail at exact sharp cardinality $n = q_0 + 1$**, witnessed on the $(q_0 + 1)$-element star $C = S_{1, q_0}$.*

*Proof.* On $C = S_{1, q_0}$ (root $r$ covered by leaves $a_1, \dots, a_{q_0}$), let $X$ be a new child of $\{r\}$ (precursor $P_X = \{r\}$, illegal in $C$ because $d^+_C(r) = q_0$, so $\mathbb{P}(C \to C_X) = 0$) and let $Y$ be a new child of $\{a_1\}$ (precursor $P_Y = \{r, a_1\}$, legal in $C$, so $\mathbb{P}(C \to C_Y) > 0$). Deleting the $q_0 - 1 \ge 1$ spectator leaves $\{a_2, \dots, a_{q_0}\}$ produces $B := C[P_X \cup P_Y] = \{r, a_1\} \cong C_2$, where $d^+_B(r) = 1 < q_0$, making $X$ legal in $B$ ($\mathbb{P}(B \to B_X) > 0$). The ratio $\mathbb{P}(X)/\mathbb{P}(Y)$ vanishes in $C$ and is strictly positive in $B$, violating Bell causality. Sharpness holds because for any $n \le q_0$, every vertex of an $n$-element rooted poset has out-degree $\le n - 1 < q_0$, so capacity saturation cannot trigger below $q_0 + 1$. $\square$

---

## 5. Zero-Float Verification Ledger

All finite audits execute from scratch in `verify_origin_finite_capacity_axioms_20261213.py` under isolated `python -I` (pure Python 3 standard library, zero floating-point arithmetic, exit 0, 0 killgates):

| Part | Audited Universe / Witness | Result |
|---|---|---|
| Part A | Georgiou $n = 3$ raw-pair failure; spectator $n = 4$ failure; all $52$ $\mathrm{Cov}(2,2)$ classes & $270$ linear extensions ($n = 1..6$) | $0$ invariance violations |
| Part B | $R = \infty$ and $R = q + 1$ halting ($q = 1..4$); $R = q$ $1$D-chain collapse ($q = 1..3$); $q = 2, R = 1$ $|W_n| = 1,1,2,4,11,33,118$; $q = 3, R = 2$ stacked diamonds $D_4^{(m)}$ ($m = 1..20$, $n = 61$) | $100\%$ exact match |
| Part C | $(q, p)$ grid $\{1,2,3\}^2$ ($n = 1..5$); explicit $q = 2, p = 3$ $\Delta P = -1$ witness at $n = 5 \to 6$ | $\mathrm{Cov}(2,2)$ unique Pareto minimum |
| Part D | Sharp star witnesses $S_{1, q_0}$ ($q_0 = 2..8$); vacuous Bell at $q_0 = 1$; birth-labelled $\mathrm{Cov}(2,2)$ forced Bell pairs $n = 1..5$ | `0, 0, 2, 14, 170` exact match with Companion 28 Prop. 6 |

## References

- L. Bombelli, J. Lee, D. Meyer, and R. D. Sorkin, *Space-time as a causal set*, Phys. Rev. Lett. **59** (1987), 521--524. DOI: `10.1103/PhysRevLett.59.521`.
- G. Brightwell and N. Georgiou, *Continuum limits for classical sequential growth models*, Random Structures & Algorithms **36** (2010), 218--250. DOI: `10.1002/rsa.20296`.
- N. Georgiou, *The random binary growth model*, Random Structures & Algorithms **27** (2005), 520--552. DOI: `10.1002/rsa.20073`.
- N. Ma, *The covering process: recognition, enumeration, path-entropy, and singularity to Poisson sprinkling*, Zenodo Preprint (2026). DOI: `10.5281/zenodo.24489947`.
- N. Ma, *Covering-seed manifold-likeness exclusion*, Zenodo Preprint (2026). DOI: `10.5281/zenodo.23385450`.
- N. Ma, *Canonical seed measure, all-$N$ envelope, and size-$10$ reconstruction*, Zenodo Preprint (2026). DOI: `10.5281/zenodo.23699787`.
- D. P. Rideout and R. D. Sorkin, *Classical sequential growth dynamics for causal sets*, Phys. Rev. D **61** (2000), 024002. DOI: `10.1103/PhysRevD.61.024002`.
