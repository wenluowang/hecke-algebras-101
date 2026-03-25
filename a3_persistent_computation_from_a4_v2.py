#!/usr/bin/env sage
# -*- coding: utf-8 -*-
"""
A3 persistence implementation converted from A4 v2 strategy.
This file is created by copying A4 v2 and adapting parameters/logic to A3.
"""

import time
from sage.all import Matrix, ZZ, CoxeterGroup, LaurentPolynomialRing, QQ

from a4_persistent_computation_v2 import A4PersistentComputation


class A3PersistentComputationFromA4V2(A4PersistentComputation):
    def __init__(self, output_dir='a3_results_from_a4_v2_test', verbose=True):
        super().__init__(output_dir=output_dir, verbose=verbose)
        # A3 correctness comparison should use full mu recursion by default.
        self.mu_level1_only = False

    class ExtendedElement:
        def __init__(self, parent, k, w):
            self.parent = parent
            self.k = k % parent.n
            self.w = w

        def __repr__(self):
            word_str = self.parent._elem_str(self.w)
            if self.k == 0:
                return word_str
            elif self.k == 1:
                return f"ω·{word_str}"
            else:
                return f"ω^{self.k}·{word_str}"

        def __mul__(self, other):
            new_k = (self.k + other.k) % self.parent.n
            shifted_u = self.parent.omega_inv_action(self.w, other.k)
            new_w = shifted_u * other.w
            return self.parent.ExtendedElement(self.parent, new_k, new_w)

        def __eq__(self, other):
            return self.k == other.k and self.w == other.w

        def __hash__(self):
            return hash((self.k, tuple(self.w.reduced_word())))

        def inverse(self):
            w_inv = self.w.inverse()
            w_inv_rotated = self.parent.omega_action(w_inv, self.k)
            return self.parent.ExtendedElement(self.parent, -self.k, w_inv_rotated)

    def omega_action(self, w, k):
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i - k) % self.n for i in word]
        return self.W.from_reduced_word(new_word)

    def omega_inv_action(self, w, k):
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i + k) % self.n for i in word]
        return self.W.from_reduced_word(new_word)

    def _init_coxeter_group(self):
        n = 4
        self.n = n
        M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
        for (i, j) in [(0, 1), (1, 2), (2, 3), (3, 0)]:
            M[i][j] = 3
            M[j][i] = 3
        matrix_M = Matrix(ZZ, M)
        self.W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
        self.W_kl = CoxeterGroup(matrix_M, index_set=list(range(n)))

        P_kl = LaurentPolynomialRing(QQ, 'q')
        self.q_kl = P_kl.gen()
        self.KL_poly = None

        self.s = {i: self.W.simple_reflection(i) for i in range(n)}
        self.e = self.W.one()
        self.w0 = self.s[1] * self.s[2] * self.s[3] * self.s[1] * self.s[2] * self.s[1]

        elements = {self.e}
        queue = [self.e]
        while queue:
            w = queue.pop(0)
            for i in [1, 2, 3]:
                ws = w * self.s[i]
                if ws not in elements:
                    elements.add(ws)
                    queue.append(ws)
        self.W0_elements = list(elements)

        self._print(f"  ✓ Coxeter 群: w₀ 长度 {self.w0.length()}, |W₀|={len(self.W0_elements)}")

    def _init_fund_weights(self):
        s = self.s
        self.x1 = self.ext(1, s[2] * s[3] * s[0])
        self.x2 = self.ext(2, s[0] * s[1] * s[3] * s[0])
        self.x3 = self.ext(3, s[2] * s[1] * s[0])
        self.fund_weights = {1: self.x1, 2: self.x2, 3: self.x3}
        self._print(f"  ✓ 基本支配权: x₁={self.x1}, x₂={self.x2}, x₃={self.x3}")

    def _construct_d_elements(self):
        self.d_elements = {}
        for w in self.W0_elements:
            right_descents = [i for i in [1, 2, 3] if (w * self.s[i]).length() < w.length()]
            d_w = self.ext(0, w)
            for i in sorted(right_descents):
                d_w = d_w * self.fund_weights[i]
            self.d_elements[self._elem_str(w)] = d_w
        self._print(f"  ✓ 构造 {len(self.d_elements)} 个 d_w 元素")

    def Cs_times_Cw(self, s_idx, w, w_word=None):
        """A3 comparison mode: use full left multiplication rule without s0 shortcut."""
        s = self.s[s_idx]
        sw = s * w
        if sw.length() < w.length():
            return {w: self.TWO}
        out = {sw: self.R.one()}
        if w_word is None:
            w_word = list(w.reduced_word())
        cand = self._candidates_from_subwords(s_idx, w, w_word)
        for y in cand:
            mu = self._get_mu_fast(y, w)
            if mu != 0:
                out[y] = out.get(y, self.R(0)) + self.R(mu)
        return {k: c for k, c in out.items() if c != 0}

    def C_product(self, u, v):
        """A3 comparison mode: use dual-side decomposition matching baseline A3."""
        key = (tuple(u.reduced_word()), tuple(v.reduced_word()))
        if key in self._kl_cache:
            return self._kl_cache[key]

        if u == self.e:
            out = {v: self.R.one()}
        elif v == self.e:
            out = {u: self.R.one()}
        elif u.length() == 1:
            for i in range(self.n):
                if u == self.s[i]:
                    out = self.Cs_times_Cw(i, v, list(v.reduced_word()))
                    break
        elif v.length() == 1:
            for i in range(self.n):
                if v == self.s[i]:
                    out = self.Cw_times_Cs(u, i, list(u.reduced_word()))
                    break
        elif u.length() <= v.length():
            info = self._decompose_left(u)
            main = self.C_product(info["r"], v)
            out = self._left_multiply_on_dict(info["s"], main)
            for y, cc in info["lower"].items():
                term = self.C_product(y, v)
                self._merge_scaled(out, term, -cc)
        else:
            info = self._decompose_right(v)
            main = self.C_product(u, info["r"])
            out = self._right_multiply_on_dict(main, info["t"])
            for z, cc in info["lower"].items():
                term = self.C_product(u, z)
                self._merge_scaled(out, term, -cc)

        self._kl_cache[key] = out
        return out

    def _write_report(self, status='computing', total_elapsed=0):
        from computation_report import write_report
        config = {
            'group_type': 'A3',
            'n': self.n,
            'w0_str': self._elem_str(self.w0),
            'w0_length': int(self.w0.length()),
            'W0_size': len(self.W0_elements),
            'fund_weights': [
                (1, str(self.x1)), (2, str(self.x2)), (3, str(self.x3))],
            'd_elements': self._d_element_info,
            'total_pairs': self.total_pairs,
            'target_degree': 5,
            'completed': self._report_completed,
            'total_elapsed': total_elapsed,
            'U1_items': self._U1_collected,
            'z1_set': set(item['z1_formatted'] for item in self._U1_collected),
            'status': status,
            'kl_formulas': self._kl_formulas,
        }
        write_report(self.report_path, config)

    def _format_z1(self, z1, omega_deg):
        z1_ext = self.ext(omega_deg, z1)
        if z1 == self.e and omega_deg == 0:
            return "0"
        if z1_ext == self.x1:
            return "x₁"
        if z1_ext == self.x2:
            return "x₂"
        if z1_ext == self.x3:
            return "x₃"

        # Match products of fundamental weights up to length 5.
        xis = [(1, self.x1), (2, self.x2), (3, self.x3)]
        max_weight_len = 5
        seq = []

        def dfs(cur, depth):
            if depth > 0 and cur == z1_ext:
                return "x_" + "x_".join(str(i) for i in seq)
            if depth >= max_weight_len:
                return None
            for i, xi in xis:
                seq.append(i)
                found = dfs(cur * xi, depth + 1)
                if found is not None:
                    return found
                seq.pop()
            return None

        found = dfs(self.ext(0, self.e), 0)
        if found is not None:
            return found

        if omega_deg == 0:
            return self._elem_str(z1)
        elif omega_deg == 1:
            return f"ω·{self._elem_str(z1)}"
        else:
            return f"ω^{omega_deg}·{self._elem_str(z1)}"

    def compute_extended_product(self, elem1, elem2):
        k1, w1 = elem1.k, elem1.w
        k2, w2 = elem2.k, elem2.w
        w1_shifted = self.omega_inv_action(w1, k2)

        w1s_str = self._elem_str(w1_shifted)
        w2_str = self._elem_str(w2)
        self._print(f"    → 计算 C_{{{w1s_str}}}·C_{{{w2_str}}} "
                   f"[l={w1_shifted.length()},{w2.length()}] "
                   f"(ω平移后: k1={k1},k2={k2})")

        self._recursion_depth = 0
        self._max_recursion_depth = 0

        prod_start = time.time()
        result_dict = self.C_product(w1_shifted, w2)
        prod_elapsed = time.time() - prod_start

        total_k = (k1 + k2) % self.n
        self._print(f"    ✓ 完成: {len(result_dict)}项, {prod_elapsed:.2f}s, "
                   f"最大递归深度={self._max_recursion_depth}, "
                   f"缓存={len(self._kl_cache)}项, 缓存命中率={self.cache_store.hit_ratio():.2%}")
        return total_k, result_dict

    def _result_filename(self, idx, d_u_key, d_u_prime_key):
        safe_u = d_u_key.replace('/', '_')
        safe_up = d_u_prime_key.replace('/', '_')
        return f"{idx:03d}_{safe_u}__{safe_up}.json"


if __name__ == '__main__':
    calc = A3PersistentComputationFromA4V2(output_dir='a3_results_from_a4_v2_test', verbose=True)
    calc.run(release_cache_interval=24, target_degree=5)
