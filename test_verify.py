import random
import unittest
from verify import (
    build_H_k,
    exact_reconfig_stats,
    is_2edge_connected,
    is_simple,
    lift_single_step_on_cycle,
    milp_check_step_infeasible,
    verify_H_k,
    verify_int_k_flow,
    verify_zk_flow,
)


class TestFlowReconfigurationLifting(unittest.TestCase):
    def test_named_graphs_k3_k4(self):
        graphs = [
            (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),  # K_4
            (5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),  # K_{2,3}
            (2, [(0, 1), (0, 1), (0, 1)]),                          # Theta_3
            (3, [(0, 1), (1, 2), (2, 0), (0, 1)]),                  # C_3 + parallel
        ]
        for n, edges in graphs:
            m = len(edges)
            for k in (3, 4):
                zk_c, zk_d, int_c, int_d = exact_reconfig_stats(n, edges, k)
                self.assertEqual(zk_c, int_c)
                if zk_c:
                    bound = zk_d * (m // 2 + 1) + (m // 2)
                    self.assertLessEqual(zk_d, int_d)
                    self.assertLessEqual(int_d, bound)

    def test_random_multigraphs_equivalence_k3_k4(self):
        rng = random.Random(2026)
        tested = 0
        for _ in range(80):
            n = rng.choice([3, 4, 5])
            dim = rng.choice([2, 3])
            edges = [(rng.randrange(v), v) for v in range(1, n)]
            for _ in range(dim):
                u = rng.randrange(n)
                v = rng.randrange(n)
                while v == u:
                    v = rng.randrange(n)
                edges.append((min(u, v), max(u, v)))
            if not is_2edge_connected(n, edges):
                continue
            m = len(edges)
            for k in (3, 4):
                zk_c, zk_d, int_c, int_d = exact_reconfig_stats(n, edges, k)
                self.assertEqual(zk_c, int_c)
                if zk_c:
                    bound = zk_d * (m // 2 + 1) + (m // 2)
                    self.assertLessEqual(zk_d, int_d)
                    self.assertLessEqual(int_d, bound)
            tested += 1
        self.assertGreaterEqual(tested, 15)

    def test_constructive_lift_a1_a2_all_k(self):
        """Verify Lemma 2 constructively on random Z_k-flows and cycles for a in {1, 2}, k in {3..7}."""
        rng = random.Random(1337)
        for k in (3, 4, 5, 6, 7):
            for a in (1, 2):
                if a >= k:
                    continue
                ok_count = 0
                attempts = 0
                while ok_count < 30 and attempts < 400:
                    attempts += 1
                    n = rng.randint(4, 10)
                    L = rng.randint(3, min(6, n))
                    edges = [(i, (i + 1) % L) for i in range(L)]
                    C_oriented = [(i, 1) for i in range(L)]
                    # Build a random Z_k-flow by summing cycles
                    r = [rng.randint(1, k - 1)] * L
                    for _ in range(rng.randint(2, 8)):
                        klen = rng.randint(2, min(5, n))
                        vs = rng.sample(range(n), klen)
                        val = rng.randint(1, k - 1)
                        for j in range(klen):
                            edges.append((vs[j], vs[(j + 1) % klen]))
                            r.append(val)
                    if not verify_zk_flow(n, edges, k, r):
                        continue
                    if any((r[ei] + a) % k == 0 for ei, _ in C_oriented):
                        continue
                    res = lift_single_step_on_cycle(n, edges, k, r, C_oriented, a)
                    self.assertIsNotNone(res, f"Lift failed for k={k}, a={a}")
                    g1, g2 = res
                    self.assertTrue(verify_int_k_flow(n, edges, k, g1))
                    self.assertTrue(verify_int_k_flow(n, edges, k, g2))
                    for ei in range(len(edges)):
                        self.assertEqual(g1[ei] % k, r[ei] % k)
                        expected_diff = a if ei < L else 0
                        self.assertEqual(g2[ei] - g1[ei], expected_diff)
                    ok_count += 1
                self.assertEqual(ok_count, 30)

    def test_sharpness_family_H_k(self):
        for k in (6, 7, 8, 9, 10):
            n, edges, r1, C_oriented = build_H_k(k)
            self.assertEqual(n, 4 * k + 6)
            self.assertEqual(len(edges), 8 * k + 3)
            self.assertEqual(len(C_oriented), 4 * k + 2)
            self.assertTrue(is_simple(edges))
            self.assertTrue(is_2edge_connected(n, edges))
            self.assertTrue(verify_zk_flow(n, edges, k, r1))
            out = verify_H_k(k)
            self.assertIn("[Dinic: PASSED]", out)


if __name__ == "__main__":
    unittest.main()
