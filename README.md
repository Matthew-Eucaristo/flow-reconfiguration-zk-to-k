# Group-to-Integer Flow Reconfiguration Connectivity for $k \le 5$ and Sharpness of Single-Step Edge Lifting at $k \ge 6$

> **Summary.**
> In *Nowhere-zero flow reconfiguration* ([arXiv:2512.17342](https://arxiv.org/abs/2512.17342), 2025–2026), Esperet, Hendrey, Lagoutte, Marseloo, Norin, and Steiner posed **Problem 2.6**: whether connectivity of the modular flow reconfiguration graph $\mathcal{F}(G, \mathbb{Z}_k)$ implies connectivity of the integer flow reconfiguration graph $\mathcal{F}(G, k)$, noting that this was open even for $k = 4$.
> This short note resolves Problem 2.6 affirmatively for all **$k \in \{2, 3, 4, 5\}$** (with an explicit linear diameter bound) via Hoffman's circulation theorem, and shows that the single-step edge-lifting mechanism is sharp at **$k \ge 6$**: for every $k \ge 6$, there is an explicit $(4k+6)$-vertex, $(8k+3)$-edge $2$-edge-connected simple graph $H_k$ with adjacent $\mathbb{Z}_k$-flows $f_1, f_2$ whose integer $k$-flow fibers have no direct edge between them in $\mathcal{F}(H_k, k)$.
> Whether connectivity equivalence holds for $k \ge 6$ via multi-step paths remains open.

---

## Definitions

Let $G = (V, E)$ be a finite loopless multigraph with a fixed reference orientation $D$.

- A **nowhere-zero $\mathbb{Z}_k$-flow** is a function $f : E \to \mathbb{Z}_k \setminus \{0\}$ such that $\sum_{e \in \delta^+(v)} f(e) = \sum_{e \in \delta^-(v)} f(e)$ in $\mathbb{Z}_k$ for every $v \in V$.
- A **nowhere-zero $k$-flow** is a $\mathbb{Z}$-flow $g : E \to \{-(k-1), \dots, -1, 1, \dots, k-1\}$.
- The **reconfiguration graph** $\mathcal{F}(G, \mathbb{Z}_k)$ (resp. $\mathcal{F}(G, k)$) has all nowhere-zero $\mathbb{Z}_k$-flows (resp. $k$-flows) as vertices; two flows are adjacent if and only if the support of their difference is a cycle (a connected $2$-regular subgraph of $G$). The empty graph is connected.

Let $\pi : V(\mathcal{F}(G, k)) \to V(\mathcal{F}(G, \mathbb{Z}_k))$ denote reduction modulo $k$ (surjective by Tutte's theorem).

---

## Main Results

### Theorem 1 (Affirmative Resolution of Problem 2.6 for $k \in \{2, 3, 4, 5\}$)

For every loopless multigraph $G$ and every $k \in \{2, 3, 4, 5\}$, $\mathcal{F}(G, \mathbb{Z}_k)$ is connected if and only if $\mathcal{F}(G, k)$ is connected. Moreover, when both are non-empty and connected,

$$\operatorname{diam}\mathcal{F}(G, \mathbb{Z}_k) \;\le\; \operatorname{diam}\mathcal{F}(G, k) \;\le\; \operatorname{diam}\mathcal{F}(G, \mathbb{Z}_k)\left(\left\lfloor \frac{|E(G)|}{2}\right\rfloor + 1\right) + \left\lfloor \frac{|E(G)|}{2}\right\rfloor.$$

**Key ingredients of the proof (see `proof.tex` for full details):**

1. **Fiber connectivity (Lemma 1):** For every $k \ge 2$ and $f \in \mathcal{F}(G, \mathbb{Z}_k)$, any two lifts $g, g' \in \pi^{-1}(f)$ satisfy $(g' - g)(e) \in \{-k, 0, k\}$, so $\operatorname{supp}(g' - g)$ decomposes into at most $\lfloor |E(G)|/2 \rfloor$ edge-disjoint directed cycles; flipping each cycle by $\pm k$ stays inside $\pi^{-1}(f)$.
2. **Single-step edge lifting for shifts by $\pm 1, \pm 2 \pmod k$ (Lemma 2):** For every $k \ge 2$ and every edge $f_1 f_2 \in E(\mathcal{F}(G, \mathbb{Z}_k))$ whose difference along its support cycle $C$ is $\bar{a} \in \{\pm 1, \pm 2\} \pmod k$, Hoffman's circulation theorem guarantees a lift $g_1 \in \pi^{-1}(f_1)$ such that $g_2 := g_1 + a \cdot \mathbf{1}_C$ (with $a \in \{1, 2\}$) is a valid nowhere-zero $k$-flow in $\pi^{-1}(f_2)$. Specifically, for every cut $X \subseteq V(G)$, the cycle-balance identity $|C \cap \delta^+(X)| = |C \cap \delta^-(X)|$ yields
   $$\Delta_C(X) \;\ge\; -p_+ + q_+ + p_- + 3q_- \;=\; 2q_+ + 2q_- \;\ge\; 0 \qquad (a = 2).$$
3. For $k \in \{2, 3, 4, 5\}$, every nonzero element of $\mathbb{Z}_k$ lies in $\{\pm 1, \pm 2\}$, so every edge of $\mathcal{F}(G, \mathbb{Z}_k)$ lifts directly to an edge in $\mathcal{F}(G, k)$.

### Theorem 2 (Exact Sharpness of Single-Step Edge Lifting at $k \ge 6$)

For every integer $k \ge 6$, there exists a $2$-edge-connected simple graph $H_k$ on $4k + 6$ vertices and $8k + 3$ edges, and adjacent nowhere-zero $\mathbb{Z}_k$-flows $f_1, f_2$ (differing by $3$ on a $(4k+2)$-cycle $C$), such that **no** lift $g_1 \in \pi^{-1}(f_1)$ is adjacent in $\mathcal{F}(H_k, k)$ to **any** lift $g_2 \in \pi^{-1}(f_2)$.

In particular, for $k = 6$, $H_6$ has $30$ vertices, $51$ edges, and a $26$-cycle $C$ on which cut $X_1$ blocks $c = +3$ ($\sum_{\delta^+(X_1)} g_1 - \sum_{\delta^-(X_1)} g_1 \le -6 < 0$), cut $U_1$ blocks $c = -3$ ($\ge +6 > 0$), and edge range bounds rule out $c \in \{-9, +9\}$.

---

## Verification

Run the standalone, zero-dependency Python verifier (using an exact pure-Python Dinic circulation solver, with optional SciPy MILP cross-check) and unit test suite:

```bash
python3 -W error verify.py
python3 -W error -m unittest test_verify.py -v
```

| Instance | $\|V\|$ | $\|E\|$ | $\|C\|$ | Simple & $2$-edge-conn. | All $c \equiv 3 \pmod k$ ($\|c\| \le 2k-2$) | Dinic exact | MILP cross-check |
|---|---:|---:|---:|---|---|---|---|
| $H_6$ | 30 | 51 | 26 | Yes | $\{-9, -3, 3, 9\}$ infeasible | PASSED | PASSED |
| $H_7$ | 34 | 59 | 30 | Yes | $\{-11, -4, 3, 10\}$ infeasible | PASSED | PASSED |
| $H_8$ | 38 | 67 | 34 | Yes | $\{-13, -5, 3, 11\}$ infeasible | PASSED | PASSED |
| $H_9$ | 42 | 75 | 38 | Yes | $\{-15, -6, 3, 12\}$ infeasible | PASSED | PASSED |
| $H_{10}$ | 46 | 83 | 42 | Yes | $\{-17, -7, 3, 13\}$ infeasible | PASSED | PASSED |

---

## Files

- `README.md` — Problem statement, main theorems, proof overview, and verification summary.
- `proof.tex` — Self-contained LaTeX short note with complete proofs of Lemmas 1–2 and Theorems 1–2.
- `verify.py` — Standalone zero-dependency Python verifier (pure-Python Dinic circulation solver + exact small-graph reconfiguration enumerator + optional SciPy MILP cross-check).
- `test_verify.py` — Automated unit tests covering named graphs, random multigraph equivalence ($k = 3, 4$), constructive lifting ($a \in \{1, 2\}$, $k \in \{3, \dots, 7\}$), and the sharpness family $H_k$ ($k = 6, \dots, 10$).
