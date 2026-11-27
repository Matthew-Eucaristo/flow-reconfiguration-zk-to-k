# Group-to-Integer Flow Reconfiguration Connectivity for $k \le 5$ and Sharpness of Single-Step Edge Lifting at $k \ge 6$

> **Summary.**
> In *Nowhere-zero flow reconfiguration* ([arXiv:2512.17342](https://arxiv.org/abs/2512.17342), 2025–2026), Louis Esperet, Kevin Hendrey, Aurélie Lagoutte, Margaux Marseloo, Sergey Norin, and Raphael Steiner posed **Problem 2.6**: whether connectivity of the modular flow reconfiguration graph $`\mathcal{F}(G, \mathbb{Z}_k)`$ implies connectivity of the integer flow reconfiguration graph $`\mathcal{F}(G, k)`$, noting that this was open even for $k = 4$.
>
> This note resolves Problem 2.6 affirmatively for all $`k \in \{2, 3, 4, 5\}`$ (with an explicit linear diameter bound) via Hoffman's circulation theorem, and proves that the single-step edge-lifting mechanism is sharp at $k \ge 6$: for every $k \ge 6$, there exists an explicit $(4k+6)$-vertex, $(8k+3)$-edge $2$-edge-connected simple graph $`H_k`$ with adjacent nowhere-zero $`\mathbb{Z}_k`$-flows $`f_1, f_2`$ whose integer $k$-flow fibers have no direct edge between them in $`\mathcal{F}(H_k, k)`$.
> Whether connectivity equivalence holds for $k \ge 6$ via multi-step paths remains open.

---

## Definitions

Let $G = (V, E)$ be a finite loopless multigraph equipped with a fixed reference orientation $D$.

- A **nowhere-zero $`\mathbb{Z}_k`$-flow** is a function $`f : E \to \mathbb{Z}_k \setminus \{0\}`$ such that at every vertex $v \in V$,

$$\sum_{e \in \delta^+(v)} f(e) = \sum_{e \in \delta^-(v)} f(e) \quad \text{in } \mathbb{Z}_k.$$

- A **nowhere-zero $k$-flow** is a $\mathbb{Z}$-flow $`g : E \to \{-(k-1), \dots, -1, 1, \dots, k-1\}`$ satisfying the same conservation law in $\mathbb{Z}$.
- The **reconfiguration graph** $`\mathcal{F}(G, \mathbb{Z}_k)`$ (resp. $`\mathcal{F}(G, k)`$) has all nowhere-zero $`\mathbb{Z}_k`$-flows (resp. $k$-flows) as vertices; two flows are adjacent if and only if the support of their difference is a **cycle** (a connected $2$-regular subgraph of $G$, including $2$-cycles formed by parallel edges). By convention, the empty graph is connected.

Let $`\pi : V(\mathcal{F}(G, k)) \to V(\mathcal{F}(G, \mathbb{Z}_k))`$ denote reduction modulo $k$, which is surjective by Tutte's theorem.

---

## Main Results

### Theorem 1 (Affirmative Resolution of Problem 2.6 for $k \le 5$)

For every loopless multigraph $G$ and every $`k \in \{2, 3, 4, 5\}`$, the reconfiguration graph $`\mathcal{F}(G, \mathbb{Z}_k)`$ is connected if and only if $`\mathcal{F}(G, k)`$ is connected. Moreover, when both are non-empty and connected,

$$\mathrm{diam}\,\mathcal{F}(G, \mathbb{Z}_k) \;\le\; \mathrm{diam}\,\mathcal{F}(G, k) \;\le\; \mathrm{diam}\,\mathcal{F}(G, \mathbb{Z}_k)\left(\left\lfloor \frac{|E(G)|}{2}\right\rfloor + 1\right) + \left\lfloor \frac{|E(G)|}{2}\right\rfloor.$$

#### Proof Overview (see `proof.tex` for full proofs)

1. **Fiber connectivity (Lemma 1):** For any $k \ge 2$ and any nowhere-zero $`\mathbb{Z}_k`$-flow $f$, two lifts $`g, g' \in \pi^{-1}(f)`$ satisfy $`(g' - g)(e) \in \{-k, 0, k\}`$ on every edge. Reversing edges with difference $-k$ turns $(g' - g)/k$ into a $`\{0, 1\}`$-flow, whose support decomposes into at most $`\lfloor |E(G)|/2 \rfloor`$ edge-disjoint directed cycles. Adding $\pm k$ along each cycle one by one keeps every intermediate flow inside $`\pi^{-1}(f)`$.

2. **Single-step edge lifting for shifts by $\pm 1, \pm 2 \pmod k$ (Lemma 2):** Let $k \ge 2$ and let $`f_1, f_2`$ be adjacent in $`\mathcal{F}(G, \mathbb{Z}_k)`$ with difference $`f_2 - f_1 = \bar{a} \cdot \mathbf{1}_C`$ along an oriented cycle $C$, where $`a \in \{1, 2\}`$. For each edge $e$, let $`r(e) \in \{1, \dots, k-1\}`$ represent $`f_1(e) \pmod k`$; since $`f_2`$ is nowhere-zero, $r(e) \neq k - a$ on $C$. Partition $C$ into $`C_> = \{e \in C : r(e) > k - a\}`$ and $`C_< = \{e \in C : r(e) < k - a\}`$. To ensure $`g_2 := g_1 + a \cdot \mathbf{1}_C`$ remains in $`[-(k-1), k-1] \setminus \{0\}`$, it suffices to find an integer flow $`g_1 \in \pi^{-1}(f_1)`$ with $`g_1(e) = r(e) - k`$ on $`C_>`$. By Hoffman's circulation theorem, such a lift exists if and only if every cut $X \subseteq V(G)$ satisfies

$$\Delta(X) := \sum_{e \in \delta^+(X)} u(e) - \sum_{e \in \delta^-(X)} l(e) \;\ge\; 0,$$

   where $l(e) = r(e) - k$ for all $e$, $u(e) = r(e) - k$ on $`C_>`$, and $u(e) = r(e)$ elsewhere. Edges outside $C$ contribute positively. On $C$, for $a = 1$ we have $`C_> = \emptyset`$; for $a = 2$ we have $r(e) = k - 1$ on $`C_>`$ (so $u(e) = -1$ and $-l(e) = 1$) and $r(e) \le k - 3$ on $`C_<`$ (so $u(e) \ge 1$ and $-l(e) \ge 3$). Writing $`p_\pm = |C_> \cap \delta^\pm(X)|`$ and $`q_\pm = |C_< \cap \delta^\pm(X)|`$, cycle balance $`p_+ + q_+ = p_- + q_-`$ yields

$$\Delta_C(X) \;\ge\; -p_+ + q_+ + p_- + 3q_- \;=\; 2q_+ + 2q_- \;\ge\; 0.$$

   Hence a direct adjacent pair $`(g_1, g_2)`$ between the fibers $`\pi^{-1}(f_1)`$ and $`\pi^{-1}(f_2)`$ always exists.

3. **Conclusion for $k \le 5$:** Every nonzero element of $`\mathbb{Z}_k`$ for $`k \in \{2, 3, 4, 5\}`$ lies in $`\{\pm 1, \pm 2\} \pmod k`$, so every edge of $`\mathcal{F}(G, \mathbb{Z}_k)`$ lifts directly to an edge in $`\mathcal{F}(G, k)`$. Bridging inside each fiber via Lemma 1 yields the connectivity equivalence and diameter bound.

---

### Theorem 2 (Exact Sharpness of Single-Step Edge Lifting at $k \ge 6$)

For every integer $k \ge 6$, there exists a $2$-edge-connected simple graph $`H_k`$ on $4k + 6$ vertices and $8k + 3$ edges, together with adjacent nowhere-zero $`\mathbb{Z}_k`$-flows $`f_1, f_2`$ (with $`\mathrm{supp}(f_2 - f_1)`$ a $(4k+2)$-cycle $C$ and $`f_2 - f_1 = 3 \cdot \mathbf{1}_C \pmod k`$), such that **no** lift $`g_1 \in \pi^{-1}(f_1)`$ is adjacent in $`\mathcal{F}(H_k, k)`$ to **any** lift $`g_2 \in \pi^{-1}(f_2)`$.

In particular, for $k = 6$, $`H_6`$ has $30$ vertices, $51$ edges, and a $26$-cycle $C$ on which:

- any adjacent lift must satisfy $`g_2 - g_1 = c \cdot \mathbf{1}_C`$ with $`c \in \{-9, -3, 3, 9\}`$;
- $c = 9$ and $c = -9$ violate the edge range $[-5, 5]$ on individual edges of $C$;
- $c = +3$ is blocked by a cut $`X_1`$ (forcing $`0 \le 6(-2) - 6(-1) = -6 < 0`$);
- $c = -3$ is blocked by a symmetric cut $`U_1`$ (forcing $`0 \ge 6(2) - 6(1) = +6 > 0`$).

This demonstrates that extending Problem 2.6 to $k \ge 6$ requires multi-step reconfiguration paths using cycles outside $C$, rather than edge-by-edge lifting.

---

## Verification

Run the standalone, zero-dependency Python verifier (using an exact pure-Python Dinic circulation solver, with optional SciPy MILP cross-check whose status is always printed explicitly) and unit test suite:

```bash
python3 -W error verify.py
python3 -W error -m unittest test_verify.py -v
```

| Instance | Vertices | Edges | Cycle length | Simple & $2$-edge-conn. | All $c \equiv 3 \pmod k$ ($`\lvert c \rvert \le 2k-2`$) | Dinic exact | MILP cross-check |
|---|---:|---:|---:|---|---|---|---|
| $`H_6`$ | 30 | 51 | 26 | Yes | $`\{-9, -3, 3, 9\}`$ infeasible | PASSED | PASSED |
| $`H_7`$ | 34 | 59 | 30 | Yes | $`\{-11, -4, 3, 10\}`$ infeasible | PASSED | PASSED |
| $`H_8`$ | 38 | 67 | 34 | Yes | $`\{-13, -5, 3, 11\}`$ infeasible | PASSED | PASSED |
| $`H_9`$ | 42 | 75 | 38 | Yes | $`\{-15, -6, 3, 12\}`$ infeasible | PASSED | PASSED |
| $`H_{10}`$ | 46 | 83 | 42 | Yes | $`\{-17, -7, 3, 13\}`$ infeasible | PASSED | PASSED |

---

## Files

- `README.md` — Problem statement, main theorems, proof overview, and verification summary.
- `proof.tex` — Self-contained LaTeX short note with complete proofs of Lemmas 1–2 and Theorems 1–2.
- `verify.py` — Standalone zero-dependency Python verifier (pure-Python Dinic circulation solver + exact small-graph reconfiguration enumerator + optional SciPy MILP cross-check).
- `test_verify.py` — Automated unit tests covering named graphs, random multigraph equivalence ($k = 3, 4$), constructive lifting ($`a \in \{1, 2\}`$, $`k \in \{3, \dots, 7\}`$), and the sharpness family $`H_k`$ ($`k = 6, \dots, 10`$).
