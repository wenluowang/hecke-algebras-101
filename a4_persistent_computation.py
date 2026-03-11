#!/usr/bin/env sage
# -*- coding: utf-8 -*-
"""
A4型仿射Weyl群 KL系数 — 持久化计算

核心设计:
1. 将 14400 个 (d_u, d_u') 乘积逐个计算，每完成一个立即写盘
2. 记录当前计算进度索引，支持断电续算
3. 每完成一个乘积后释放KL缓存，控制内存占用
4. 计算结果和进度均保存为可读的JSON文件

文件结构 (output_dir/):
├── progress.json           # 进度文件: {"completed": 42, "total": 14400}
├── d_elements.json         # d_w 元素列表 (初始化后保存)
├── results/
│   ├── 00000_e__e.json     # 第 0 个: (d_u=e, d_u'=e) 的乘积结果
│   ├── 00001_e__1.json     # 第 1 个: (d_u=e, d_u'=1) 的乘积结果
│   └── ...
└── U1_set.json             # 全部完成后的 U₁ 集合汇总

A4特点:
- |W₀| = 120 (≅ S₅), |Ω| = 5 (ω⁵ = e)
- w₀ 长度 10, 目标 δ 系数: v⁹ 项
- 总乘积数: 120² = 14400
- 基本支配权: x₁, x₂, x₃, x₄
"""

from sage.all import *
import json
import os
import time
import gc
import sys


class SageEncoder(json.JSONEncoder):
    """JSON encoder that handles SageMath types"""
    def default(self, obj):
        try:
            return int(obj)
        except (TypeError, ValueError):
            pass
        try:
            return float(obj)
        except (TypeError, ValueError):
            pass
        return str(obj)


class A4PersistentComputation:
    """
    A4型持久化计算器

    计算流程:
    1. 初始化 Coxeter 群 / Hecke 代数 / d_w 元素
    2. 按 (i, j) 索引依次计算每个 C_{w0·d_u^{-1}} · C_{d_u'·w0}
    3. 每个乘积计算完成后:
       - 将结果写入 results/NNNNN_du__du'.json
       - 更新 progress.json
       - 释放 _kl_cache 节省内存
    4. 全部完成后汇总 U₁ 集合
    """

    def __init__(self, output_dir="a4_results", verbose=True, debug=False):
        self.output_dir = output_dir
        self.verbose = verbose
        self.debug = debug
        self._recursion_depth = 0
        self._max_recursion_depth = 0

        # 初始化缓存
        self._kl_cache = {}
        self._mu_cache = {}
        self._interval_cache = {}
        self._P_cache = {}
        self._decomp_cache = {}
        self._decomp_best = {}
        self._decomp_right_cache = {}
        self._decomp_right_best = {}

        # 创建输出目录
        os.makedirs(os.path.join(output_dir, "results"), exist_ok=True)

        self._print("=" * 70)
        self._print("A4型仿射Weyl群 KL系数 — 持久化计算")
        self._print("=" * 70)

        # 初始化
        self._init_coxeter_group()
        self._init_hecke_algebra()
        self._init_fund_weights()
        self._construct_d_elements()

        # 构建索引到 d_key 的映射 (按元素长度排序，短元素优先)
        self.d_keys = sorted(self.d_elements.keys(),
                             key=lambda k: self.d_elements[k].w.length())
        self.total_pairs = len(self.d_keys) ** 2

        # 保存 d_elements 信息
        self._save_d_elements_info()

        # 报告相关
        self.report_path = os.path.join(output_dir, "computation_report.txt")
        self._d_element_info = self._build_d_element_info()
        self._U1_collected = []
        self._report_completed = 0
        self._kl_formulas = []
        self._write_report('initializing')

        self._print(f"\n初始化完成: |W₀|={len(self.W0_elements)}, "
                    f"|d_w|={len(self.d_keys)}, 总乘积数={self.total_pairs}")

    # =========================================================
    #  初始化方法
    # =========================================================

    def _print(self, msg):
        if self.verbose:
            print(msg, flush=True)

    def _debug(self, msg):
        if self.debug:
            print(f"  [DEBUG] {msg}", flush=True)

    def _init_coxeter_group(self):
        """初始化 A4~ Coxeter 群 (5-环 Dynkin 图)"""
        n = 5
        self.n = n
        M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
        # 5-环: 0-1-2-3-4-0
        for (i, j) in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]:
            M[i][j] = 3
            M[j][i] = 3
        matrix_M = Matrix(ZZ, M)
        self.W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
        self.W_kl = CoxeterGroup(matrix_M, index_set=list(range(n)))

        from sage.combinat.kazhdan_lusztig import KazhdanLusztigPolynomial
        P_kl = LaurentPolynomialRing(QQ, 'q')
        self.q_kl = P_kl.gen()
        self.KL_poly = KazhdanLusztigPolynomial(self.W_kl, self.q_kl)

        self.s = {i: self.W.simple_reflection(i) for i in range(n)}
        self.e = self.W.one()

        # w₀ = s₁s₂s₁s₃s₂s₁s₄s₃s₂s₁ (长度 10)
        self.w0 = (self.s[1] * self.s[2] * self.s[1] * self.s[3] * self.s[2] *
                   self.s[1] * self.s[4] * self.s[3] * self.s[2] * self.s[1])

        # 生成 W₀ = <s₁, s₂, s₃, s₄>
        elements = {self.e}
        queue = [self.e]
        while queue:
            w = queue.pop(0)
            for i in [1, 2, 3, 4]:
                ws = w * self.s[i]
                if ws not in elements:
                    elements.add(ws)
                    queue.append(ws)
        self.W0_elements = list(elements)

        self._print(f"  ✓ Coxeter 群: w₀ 长度 {self.w0.length()}, |W₀|={len(self.W0_elements)}")

    def _init_hecke_algebra(self):
        """初始化 Hecke 代数"""
        self.R = LaurentPolynomialRing(QQ, 'v')
        self.v = self.R.gen()
        self.TWO = self.v + self.v**(-1)
        # Hecke 代数 Cp 基不再使用（仿射群上乘法会挂起）
        # 所有乘积通过 C_product + 引理 2.1.3 递归完成
        self._print(f"  ✓ Hecke 代数初始化完成")

    def _elem_str(self, w):
        word = list(w.reduced_word())
        return ''.join(map(str, word)) if word else 'e'

    def omega_action(self, w, k):
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i - k) % 5 for i in word]
        return self.W.from_reduced_word(new_word)

    def omega_inv_action(self, w, k):
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i + k) % 5 for i in word]
        return self.W.from_reduced_word(new_word)

    class ExtendedElement:
        def __init__(self, parent, k, w):
            self.parent = parent
            self.k = k % 5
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
            new_k = (self.k + other.k) % 5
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

    def ext(self, k, w=None):
        if w is None:
            w = self.e
        return self.ExtendedElement(self, k, w)

    def _init_fund_weights(self):
        """基本支配权 x₁, x₂, x₃, x₄"""
        s = self.s
        self.x1 = self.ext(1, s[2] * s[3] * s[4] * s[0])
        self.x2 = self.ext(2, s[4] * s[0] * s[1] * s[3] * s[4] * s[0])
        self.x3 = self.ext(3, s[1] * s[2] * s[0] * s[1] * s[4] * s[0])
        self.x4 = self.ext(4, s[3] * s[2] * s[1] * s[0])
        self.fund_weights = {1: self.x1, 2: self.x2, 3: self.x3, 4: self.x4}
        self._print(f"  ✓ 基本支配权: x₁={self.x1}, x₂={self.x2}, x₃={self.x3}, x₄={self.x4}")

    def _construct_d_elements(self):
        """
        构造所有 d_w 元素

        d_w = w · ∏_{α∈Δ, w(α)∈R⁻} x_α
        其中 w(α_i) ∈ R⁻ 等价于 l(w·s_i) < l(w)，即 i 在 w 的右下降集中
        """
        self.d_elements = {}

        for w in self.W0_elements:
            right_descents = [i for i in [1, 2, 3, 4] if (w * self.s[i]).length() < w.length()]
            d_w = self.ext(0, w)
            for i in sorted(right_descents):
                d_w = d_w * self.fund_weights[i]
            self.d_elements[self._elem_str(w)] = d_w

        self._print(f"  ✓ 构造 {len(self.d_elements)} 个 d_w 元素")

    # =========================================================
    #  报告生成
    # =========================================================

    def _build_d_element_info(self):
        """构建 d_w 元素信息列表，用于报告"""
        info = []
        for key in self.d_keys:
            d_elem = self.d_elements[key]
            d_inv = d_elem.inverse()
            if key == 'e':
                w = self.e
            else:
                w = self.W.from_reduced_word([int(c) for c in key])
            right_descents = [i for i in range(1, self.n)
                              if (w * self.s[i]).length() < w.length()]
            desc_str = ','.join(map(str, right_descents)) if right_descents else '∅'
            info.append((key, str(d_elem), str(d_inv), desc_str))
        return info

    def _v_poly_to_bracket2(self, coeff):
        """将 v 的 Laurent 多项式转换为 [2] 表示法字符串"""
        if coeff == 0:
            return "0"
        try:
            d = coeff.dict()
        except:
            return str(coeff)
        from computation_report import v_poly_to_bracket2
        result = v_poly_to_bracket2(d)
        return result if result is not None else str(coeff)

    def _format_bracket2_result_formula(self, omega_deg, result_dict):
        """生成 [2] 表示法的结果展开式"""
        omega_prefix = self._format_omega_prefix(omega_deg)
        terms = []
        for w, coeff in sorted(result_dict.items(), key=lambda x: -x[0].length()):
            if coeff == 0:
                continue
            w_str = self._elem_str(w)
            w_repr = f"{omega_prefix}{w_str}" if omega_prefix else w_str
            b2 = self._v_poly_to_bracket2(coeff)
            if b2 == '1':
                terms.append(f"C_{{{w_repr}}}")
            elif b2 == '0':
                continue
            elif ' + ' in b2 or ' - ' in b2:
                terms.append(f"({b2}) C_{{{w_repr}}}")
            else:
                terms.append(f"{b2} C_{{{w_repr}}}")
        return " + ".join(terms) if terms else "0"

    def _write_report(self, status='computing', total_elapsed=0):
        """写入计算报告文件"""
        from computation_report import write_report
        config = {
            'group_type': 'A4',
            'n': self.n,
            'w0_str': self._elem_str(self.w0),
            'w0_length': int(self.w0.length()),
            'W0_size': len(self.W0_elements),
            'fund_weights': [
                (1, str(self.x1)), (2, str(self.x2)),
                (3, str(self.x3)), (4, str(self.x4))],
            'd_elements': self._d_element_info,
            'total_pairs': self.total_pairs,
            'target_degree': 9,
            'completed': self._report_completed,
            'total_elapsed': total_elapsed,
            'U1_items': self._U1_collected,
            'z1_set': set(item['z1_formatted'] for item in self._U1_collected),
            'status': status,
            'kl_formulas': self._kl_formulas,
        }
        write_report(self.report_path, config)

    # =========================================================
    #  KL 乘积计算 (含缓存, 双边分解)
    # =========================================================

    def _reset_computation_caches(self):
        """释放计算缓存，节省内存"""
        cache_sizes = (f"kl={len(self._kl_cache)}, "
                      f"decomp_L={len(self._decomp_best)}, decomp_R={len(self._decomp_right_best)}")
        self._debug(f"释放缓存: {cache_sizes}")
        self._kl_cache = {}
        self._mu_cache = {}
        self._interval_cache = {}
        self._P_cache = {}
        self._decomp_cache = {}
        self._decomp_best = {}
        self._decomp_right_cache = {}
        self._decomp_right_best = {}
        gc.collect()

    def _get_bruhat_lower_covers(self, w):
        return list(w.bruhat_lower_covers())

    def _bruhat_interval_leq(self, w):
        key = tuple(w.reduced_word())
        if key in self._interval_cache:
            return self._interval_cache[key]
        seen = {w}
        stack = [w]
        while stack:
            cur = stack.pop()
            for lo in self._get_bruhat_lower_covers(cur):
                if lo not in seen:
                    seen.add(lo)
                    stack.append(lo)
        result = list(seen)
        self._interval_cache[key] = result
        return result

    def _get_mu_fast(self, y, w):
        if not y.bruhat_le(w):
            return 0
        dy = w.length() - y.length()
        if dy <= 0 or dy % 2 == 0:
            return 0
        if dy == 1:
            return 1

        w_left = set(w.descents(side='left'))
        y_left = set(y.descents(side='left'))
        if not w_left.issubset(y_left):
            return 0
        w_right = set(w.descents(side='right'))
        y_right = set(y.descents(side='right'))
        if not w_right.issubset(y_right):
            return 0

        key = (tuple(y.reduced_word()), tuple(w.reduced_word()))
        if key in self._mu_cache:
            return self._mu_cache[key]

        y_inv = y.inverse()
        w_inv = w.inverse()
        inv_key = (tuple(y_inv.reduced_word()), tuple(w_inv.reduced_word()))
        if inv_key in self._mu_cache:
            mu = self._mu_cache[inv_key]
            self._mu_cache[key] = mu
            return mu
        try:
            y_kl = self.W_kl.from_reduced_word(list(y.reduced_word()))
            w_kl = self.W_kl.from_reduced_word(list(w.reduced_word()))
            P = self.KL_poly.P(y_kl, w_kl)
            target_deg = (dy - 1) // 2
            P_coeffs = P.dict() if hasattr(P, 'dict') else {}
            if P_coeffs:
                max_deg = max(P_coeffs.keys())
                mu = int(P_coeffs[max_deg]) if max_deg == target_deg else 0
            elif P == 1 and target_deg == 0:
                mu = 1
            elif P == 0:
                mu = 0
            else:
                try:
                    P_poly = P.polynomial_construction()[0]
                    mu = int(P_poly.leading_coefficient()) if P_poly.degree() == target_deg else 0
                except:
                    mu = 0
        except Exception:
            mu = 0
        self._mu_cache[key] = mu
        return mu

    def _candidates_from_subwords(self, s_idx, w, w_word):
        """左乘版候选集"""
        Lw = w.length()
        left_desc_set = set(w.descents(side='left'))
        right_desc_set = set(w.descents(side='right'))
        cand = []
        interval = self._bruhat_interval_leq(w)
        for y in interval:
            if y == w:
                continue
            dy = Lw - y.length()
            if dy % 2 == 0:
                continue
            if not y.has_descent(s_idx, side='left'):
                continue
            if dy > 1:
                y_left = set(y.descents(side='left'))
                if not left_desc_set.issubset(y_left):
                    continue
                y_right = set(y.descents(side='right'))
                if not right_desc_set.issubset(y_right):
                    continue
            cand.append(y)
        return cand

    def Cs_times_Cw(self, s_idx, w, w_word=None):
        """引理 2.1.3: C_s · C_w"""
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

    def _candidates_from_subwords_right(self, s_idx, w, w_word):
        """右乘版候选集"""
        Lw = w.length()
        left_desc_set = set(w.descents(side='left'))
        right_desc_set = set(w.descents(side='right'))
        cand = []
        interval = self._bruhat_interval_leq(w)
        for y in interval:
            if y == w:
                continue
            dy = Lw - y.length()
            if dy % 2 == 0:
                continue
            if not y.has_descent(s_idx, side='right'):
                continue
            if dy > 1:
                y_left = set(y.descents(side='left'))
                if not left_desc_set.issubset(y_left):
                    continue
                y_right = set(y.descents(side='right'))
                if not right_desc_set.issubset(y_right):
                    continue
            cand.append(y)
        return cand

    def Cw_times_Cs(self, w, s_idx, w_word=None):
        """右乘引理 2.1.3: C_w · C_s"""
        s = self.s[s_idx]
        ws = w * s
        if ws.length() < w.length():
            return {w: self.TWO}
        out = {ws: self.R.one()}
        if w_word is None:
            w_word = list(w.reduced_word())
        cand = self._candidates_from_subwords_right(s_idx, w, w_word)
        for y in cand:
            mu = self._get_mu_fast(y, w)
            if mu != 0:
                out[y] = out.get(y, self.R(0)) + self.R(mu)
        return {k: c for k, c in out.items() if c != 0}

    def _merge_scaled(self, dst, src, scale):
        for w, c in src.items():
            if w in dst:
                dst[w] = dst[w] + scale * c
            else:
                dst[w] = scale * c
            if dst[w] == 0:
                del dst[w]

    def _left_multiply_on_dict(self, s_idx, expr_dict):
        """C_s · (Σ a_w C_w) = Σ a_w · Cs_times_Cw(s, w)"""
        out = {}
        for w, a in expr_dict.items():
            prod = self.Cs_times_Cw(s_idx, w, list(w.reduced_word()))
            self._merge_scaled(out, prod, a)
        return out

    def _right_multiply_on_dict(self, expr_dict, s_idx):
        """(Σ a_w C_w) · C_s = Σ a_w · Cw_times_Cs(w, s)"""
        out = {}
        for w, a in expr_dict.items():
            prod = self.Cw_times_Cs(w, s_idx, list(w.reduced_word()))
            self._merge_scaled(out, prod, a)
        return out

    def _decompose_left(self, u, preferred_word=None):
        if u in self._decomp_best:
            return self._decomp_best[u]
        u_word = list(preferred_word) if preferred_word else list(u.reduced_word())
        if not u_word:
            return None
        s_idx = u_word[0]
        r_word = u_word[1:]
        r = self.W.from_reduced_word(r_word) if r_word else self.e
        prod = self.Cs_times_Cw(s_idx, r, w_word=r_word)
        lower = {y: c for y, c in prod.items() if y != u}
        info = {"s": s_idx, "r": r, "r_word": r_word, "lower": lower}
        self._decomp_best[u] = info
        return info

    def _decompose_right(self, v, preferred_word=None):
        if v in self._decomp_right_best:
            return self._decomp_right_best[v]
        v_word = list(preferred_word) if preferred_word else list(v.reduced_word())
        if not v_word:
            return None
        t_idx = v_word[-1]
        r_word = v_word[:-1]
        r = self.W.from_reduced_word(r_word) if r_word else self.e
        prod = self.Cw_times_Cs(r, t_idx, w_word=r_word)
        lower = {z: c for z, c in prod.items() if z != v}
        info = {"t": t_idx, "r": r, "r_word": r_word, "lower": lower}
        self._decomp_right_best[v] = info
        return info

    def C_product(self, u, v):
        """使用双边分解树计算 C_u · C_v（引理 2.1.3 + μ 值）"""
        key = (tuple(u.reduced_word()), tuple(v.reduced_word()))
        if key in self._kl_cache:
            return self._kl_cache[key]

        self._recursion_depth += 1
        depth = self._recursion_depth
        if depth > self._max_recursion_depth:
            self._max_recursion_depth = depth

        u_str = self._elem_str(u)
        v_str = self._elem_str(v)
        lu, lv = u.length(), v.length()

        if depth <= 3 or (depth <= 10 and lu + lv >= 8):
            self._debug(f"{'  '*depth}C_product(C_{{{u_str}}}, C_{{{v_str}}}) "
                       f"[l={lu},{lv}] depth={depth}")

        step_start = time.time()

        if u == self.e:
            out = {v: self.R.one()}
        elif v == self.e:
            out = {u: self.R.one()}
        elif lu == 1:
            for i in range(self.n):
                if u == self.s[i]:
                    out = self.Cs_times_Cw(i, v, list(v.reduced_word()))
                    break
        elif lv == 1:
            for i in range(self.n):
                if v == self.s[i]:
                    out = self.Cw_times_Cs(u, i, list(u.reduced_word()))
                    break
        elif lu <= lv:
            # 混合策略：max < 10 或差距 ≤ 2 时分解短因子，否则分解长因子缩小差距
            if max(lu, lv) < 10 or (lv - lu) <= 2:
                # 分解短因子 u
                info = self._decompose_left(u)
                self._debug(f"{'  '*depth}← 左分解 C_{{{u_str}}} = C_s{info['s']}·C_{{{self._elem_str(info['r'])}}} "
                           f"- {len(info['lower'])}个lower项") if depth <= 5 else None
                main = self.C_product(info["r"], v)
                out = self._left_multiply_on_dict(info["s"], main)
                for y, cc in info["lower"].items():
                    term = self.C_product(y, v)
                    self._merge_scaled(out, term, -cc)
            else:
                # 长因子 v 差距大，右分解 v 缩小差距
                info = self._decompose_right(v)
                self._debug(f"{'  '*depth}→ 右分解 C_{{{v_str}}} = C_{{{self._elem_str(info['r'])}}}·C_s{info['t']} "
                           f"- {len(info['lower'])}个lower项 (缩差距)") if depth <= 5 else None
                main = self.C_product(u, info["r"])
                out = self._right_multiply_on_dict(main, info["t"])
                for z, cc in info["lower"].items():
                    term = self.C_product(u, z)
                    self._merge_scaled(out, term, -cc)
        else:
            # lu > lv
            if max(lu, lv) < 10 or (lu - lv) <= 2:
                # 分解短因子 v
                info = self._decompose_right(v)
                self._debug(f"{'  '*depth}→ 右分解 C_{{{v_str}}} = C_{{{self._elem_str(info['r'])}}}·C_s{info['t']} "
                           f"- {len(info['lower'])}个lower项") if depth <= 5 else None
                main = self.C_product(u, info["r"])
                out = self._right_multiply_on_dict(main, info["t"])
                for z, cc in info["lower"].items():
                    term = self.C_product(u, z)
                    self._merge_scaled(out, term, -cc)
            else:
                # 长因子 u 差距大，左分解 u 缩小差距
                info = self._decompose_left(u)
                self._debug(f"{'  '*depth}← 左分解 C_{{{u_str}}} = C_s{info['s']}·C_{{{self._elem_str(info['r'])}}} "
                           f"- {len(info['lower'])}个lower项 (缩差距)") if depth <= 5 else None
                main = self.C_product(info["r"], v)
                out = self._left_multiply_on_dict(info["s"], main)
                for y, cc in info["lower"].items():
                    term = self.C_product(y, v)
                    self._merge_scaled(out, term, -cc)

        step_elapsed = time.time() - step_start
        if step_elapsed > 2.0 and depth <= 3:
            self._print(f"    ⏱ C_{{{u_str}}}·C_{{{v_str}}} depth={depth} "
                       f"耗时 {step_elapsed:.2f}s, 结果{len(out)}项")

        self._recursion_depth -= 1
        self._kl_cache[key] = out
        return out

    def compute_extended_product(self, elem1, elem2):
        """计算扩张群中 C_{elem1} · C_{elem2}"""
        k1, w1 = elem1.k, elem1.w
        k2, w2 = elem2.k, elem2.w
        w1_shifted = self.omega_inv_action(w1, k2)

        w1s_str = self._elem_str(w1_shifted)
        w2_str = self._elem_str(w2)
        self._print(f"    → 计算 C_{{{w1s_str}}}·C_{{{w2_str}}} "
                   f"[l={w1_shifted.length()},{w2.length()}] "
                   f"(ω平移后: k1={k1},k2={k2})")

        # 重置统计
        self._recursion_depth = 0
        self._max_recursion_depth = 0


        prod_start = time.time()
        result_dict = self.C_product(w1_shifted, w2)
        prod_elapsed = time.time() - prod_start

        total_k = (k1 + k2) % 5
        self._print(f"    ✓ 完成: {len(result_dict)}项, {prod_elapsed:.2f}s, "
                   f"最大递归深度={self._max_recursion_depth}, "
                   f"缓存={len(self._kl_cache)}项")
        return total_k, result_dict

    # =========================================================
    #  δ 系数提取
    # =========================================================

    def _extract_coefficient(self, poly, degree):
        if poly == 0:
            return 0
        try:
            d = poly.dict()
            return d.get(degree, 0)
        except:
            return 0

    def _format_z1(self, z1, omega_deg):
        """将 z1 格式化为基本支配权形式"""
        z1_ext = self.ext(omega_deg, z1)
        if z1 == self.e and omega_deg == 0:
            return "0"
        if z1_ext == self.x1:
            return "x₁"
        if z1_ext == self.x2:
            return "x₂"
        if z1_ext == self.x3:
            return "x₃"
        if z1_ext == self.x4:
            return "x₄"
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
            for j, xj in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
                if z1_ext == xi * xj:
                    return f"x_{i}x_{j}"
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
            for j, xj in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
                for k, xk in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
                    if z1_ext == xi * xj * xk:
                        return f"x_{i}x_{j}x_{k}"
        if omega_deg == 0:
            return self._elem_str(z1)
        elif omega_deg == 1:
            return f"ω·{self._elem_str(z1)}"
        else:
            return f"ω^{omega_deg}·{self._elem_str(z1)}"

    def _extract_delta_from_result(self, omega_deg, result_dict, target_degree=9):
        """从乘积结果中提取 δ 系数 (v^target_degree 项)"""
        extracted = []
        for w, coeff in result_dict.items():
            delta_coeff = self._extract_coefficient(coeff, target_degree)
            if delta_coeff != 0:
                z1 = w * self.w0
                z1_str = self._elem_str(z1)
                z1_formatted = self._format_z1(z1, omega_deg)
                extracted.append({
                    "z1_str": z1_str,
                    "z1_formatted": z1_formatted,
                    "omega_deg": int(omega_deg),
                    "delta_coeff": int(delta_coeff),
                    "w_word": list(int(x) for x in w.reduced_word()),
                })
        return extracted

    # =========================================================
    #  持久化: 保存/加载
    # =========================================================

    def _save_d_elements_info(self):
        """保存 d_elements 基本信息"""
        filepath = os.path.join(self.output_dir, "d_elements.json")
        info = {}
        for key, d_elem in self.d_elements.items():
            info[key] = {
                "omega_deg": int(d_elem.k),
                "w_word": list(int(x) for x in d_elem.w.reduced_word()),
                "repr": str(d_elem),
            }
        with open(filepath, 'w', encoding='utf-8') as f:
            json.dump(info, f, ensure_ascii=False, indent=2, cls=SageEncoder)
        self._print(f"  ✓ d_elements 信息已保存到 {filepath}")

    def _coeff_to_str(self, coeff):
        if coeff == 0:
            return "0"
        return str(coeff)

    def _pair_index(self, i, j):
        return i * len(self.d_keys) + j

    def _pair_from_index(self, idx):
        n = len(self.d_keys)
        return idx // n, idx % n

    def _result_filename(self, idx, d_u_key, d_u_prime_key):
        safe_u = d_u_key.replace('/', '_')
        safe_up = d_u_prime_key.replace('/', '_')
        return f"{idx:05d}_{safe_u}__{safe_up}.json"

    def _load_progress(self):
        filepath = os.path.join(self.output_dir, "progress.json")
        if os.path.exists(filepath):
            with open(filepath, 'r') as f:
                return json.load(f)
        return {"completed": 0, "total": self.total_pairs}

    def _save_progress(self, completed):
        filepath = os.path.join(self.output_dir, "progress.json")
        data = {
            "completed": completed,
            "total": self.total_pairs,
            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        }
        with open(filepath, 'w') as f:
            json.dump(data, f, indent=2, cls=SageEncoder)

    def _format_omega_prefix(self, k):
        if k == 0:
            return ""
        elif k == 1:
            return "ω·"
        else:
            return f"ω^{k}·"

    def _format_abstract_product(self, d_u_key, d_u_prime_key):
        """生成抽象形式 C_{w₀·d_u⁻¹} · C_{d_u'·w₀}，使用 d_w 的具体数值"""
        # 构建 key -> (d_w_str, d_w_inv_str) 的查找表
        d_info = {info[0]: (info[1], info[2]) for info in self._d_element_info}
        # 左因子: w₀·d_u⁻¹
        if d_u_key == 'e':
            left = 'w₀'
        else:
            d_u_inv_str = d_info.get(d_u_key, ('', d_u_key))[1]
            left = f'w₀·{d_u_inv_str}'
        # 右因子: d_u'·w₀
        if d_u_prime_key == 'e':
            right = 'w₀'
        else:
            d_u_prime_str = d_info.get(d_u_prime_key, (d_u_prime_key, ''))[0]
            right = f'{d_u_prime_str}·w₀'
        return f"C_{{{left}}} · C_{{{right}}}"

    def _format_product_formula(self, d_u_key, d_u_prime_key, w0_du_inv, du_prime_w0):
        """生成乘积公式的可读字符串"""
        left_omega = self._format_omega_prefix(w0_du_inv.k)
        left_w_str = self._elem_str(w0_du_inv.w)
        left_repr = f"{left_omega}{left_w_str}" if left_omega else left_w_str

        right_omega = self._format_omega_prefix(du_prime_w0.k)
        right_w_str = self._elem_str(du_prime_w0.w)
        right_repr = f"{right_omega}{right_w_str}" if right_omega else right_w_str

        formula = f"C_{{{left_repr}}} · C_{{{right_repr}}}"
        return {
            "formula": formula,
            "left_factor": f"C_{{{left_repr}}}",
            "right_factor": f"C_{{{right_repr}}}",
            "left_ext": left_repr,
            "left_omega_deg": int(w0_du_inv.k),
            "left_w_word": list(int(x) for x in w0_du_inv.w.reduced_word()),
            "right_ext": right_repr,
            "right_omega_deg": int(du_prime_w0.k),
            "right_w_word": list(int(x) for x in du_prime_w0.w.reduced_word()),
        }

    def _format_result_formula(self, omega_deg, result_dict):
        """生成结果展开式的可读字符串"""
        omega_prefix = self._format_omega_prefix(omega_deg)
        terms = []
        for w, coeff in sorted(result_dict.items(), key=lambda x: -x[0].length()):
            coeff_str = str(coeff)
            w_str = self._elem_str(w)
            w_repr = f"{omega_prefix}{w_str}" if omega_prefix else w_str
            if coeff_str == '1':
                terms.append(f"C_{{{w_repr}}}")
            else:
                terms.append(f"({coeff_str})·C_{{{w_repr}}}")
        return " + ".join(terms) if terms else "0"

    def _save_single_result(self, idx, d_u_key, d_u_prime_key, omega_deg,
                            result_dict, delta_info, elapsed,
                            w0_du_inv=None, du_prime_w0=None):
        """保存单个乘积的完整结果"""
        filename = self._result_filename(idx, d_u_key, d_u_prime_key)
        filepath = os.path.join(self.output_dir, "results", filename)

        omega_prefix = self._format_omega_prefix(omega_deg)

        result_serialized = []
        for w, coeff in sorted(result_dict.items(), key=lambda x: -x[0].length()):
            coeff_dict = {}
            if coeff != 0:
                try:
                    coeff_dict = {int(k): str(v) for k, v in coeff.dict().items()}
                except:
                    pass
            w_str = self._elem_str(w)
            w_repr = f"{omega_prefix}{w_str}" if omega_prefix else w_str
            coeff_str = str(coeff)
            if coeff_str == '1':
                term_formula = f"C_{{{w_repr}}}"
            else:
                term_formula = f"({coeff_str})·C_{{{w_repr}}}"
            result_serialized.append({
                "w_word": list(int(x) for x in w.reduced_word()),
                "w_str": w_str,
                "w_ext": w_repr,
                "coeff": coeff_str,
                "coeff_dict": coeff_dict,
                "term_formula": term_formula,
            })

        product_info = {}
        if w0_du_inv is not None and du_prime_w0 is not None:
            product_info = self._format_product_formula(
                d_u_key, d_u_prime_key, w0_du_inv, du_prime_w0)

        result_formula = self._format_result_formula(omega_deg, result_dict)
        bracket2_formula = self._format_bracket2_result_formula(omega_deg, result_dict)

        data = {
            "index": idx,
            "d_u": d_u_key,
            "d_u_prime": d_u_prime_key,
            "omega_deg": int(omega_deg),
            "product": product_info,
            "result_formula": result_formula,
            "bracket2_formula": bracket2_formula,
            "elapsed_seconds": round(float(elapsed), 4),
            "num_terms": len(result_dict),
            "delta_info": delta_info,
            "result": result_serialized,
        }

        with open(filepath, 'w', encoding='utf-8') as f:
            json.dump(data, f, ensure_ascii=False, indent=2, cls=SageEncoder)

    def _result_exists(self, idx, d_u_key, d_u_prime_key):
        filename = self._result_filename(idx, d_u_key, d_u_prime_key)
        filepath = os.path.join(self.output_dir, "results", filename)
        return os.path.exists(filepath)

    # =========================================================
    #  主计算循环
    # =========================================================

    def run(self, release_cache_interval=1, target_degree=9):
        """
        运行持久化计算

        参数:
            release_cache_interval: 每隔多少个乘积释放一次缓存 (默认每个都释放)
            target_degree: δ 系数的目标次数 (A4: v^9)
        """
        progress = self._load_progress()
        start_from = progress["completed"]

        if start_from >= self.total_pairs:
            self._print(f"\n所有 {self.total_pairs} 个乘积已计算完毕，无需继续。")
            self._print(f"运行汇总: python a4_persistent_computation.py --summarize")
            return

        self._print(f"\n{'='*70}")
        self._print(f"开始计算 (从第 {start_from} 个续算, 共 {self.total_pairs} 个)")
        self._print(f"目标: 提取 v^{target_degree} 次δ系数")
        self._print(f"缓存释放间隔: 每 {release_cache_interval} 个乘积")
        self._print(f"{'='*70}")

        # 续算时从已有结果重建 _kl_formulas 和 _U1_collected
        if start_from > 0:
            self._rebuild_state_from_results()

        self._reset_computation_caches()
        total_start = time.time()
        computed_this_session = 0

        for flat_idx in range(start_from, self.total_pairs):
            i, j = self._pair_from_index(flat_idx)
            d_u_key = self.d_keys[i]
            d_u_prime_key = self.d_keys[j]

            # 如果结果文件已存在（异常恢复场景），跳过
            if self._result_exists(flat_idx, d_u_key, d_u_prime_key):
                self._save_progress(flat_idx + 1)
                continue

            # 构造扩张群元素
            d_u = self.d_elements[d_u_key]
            d_u_prime = self.d_elements[d_u_prime_key]
            d_u_inv = d_u.inverse()
            w0_du_inv = self.ext(0, self.w0) * d_u_inv
            du_prime_w0 = d_u_prime * self.ext(0, self.w0)

            self._print(f"\n  --- [{flat_idx+1}/{self.total_pairs}] "
                       f"d_u={d_u_key}, d_u'={d_u_prime_key} ---")
            self._print(f"    左因子: {w0_du_inv} (ω^{w0_du_inv.k}·{self._elem_str(w0_du_inv.w)}, "
                       f"l={w0_du_inv.w.length()})")
            self._print(f"    右因子: {du_prime_w0} (ω^{du_prime_w0.k}·{self._elem_str(du_prime_w0.w)}, "
                       f"l={du_prime_w0.w.length()})")

            # 计算乘积
            start = time.time()
            omega_deg, result = self.compute_extended_product(w0_du_inv, du_prime_w0)
            elapsed = time.time() - start

            # 提取 δ 系数
            delta_info = self._extract_delta_from_result(omega_deg, result, target_degree)

            # 收集 U1 项用于报告
            bracket2_rhs = self._format_bracket2_result_formula(omega_deg, result)
            product_lhs = self._format_product_formula(
                d_u_key, d_u_prime_key, w0_du_inv, du_prime_w0).get('formula', '')
            for item in delta_info:
                self._U1_collected.append({
                    'd_u': d_u_key,
                    'd_u_prime': d_u_prime_key,
                    'z1_formatted': item['z1_formatted'],
                    'delta_coeff': item['delta_coeff'],
                    'product_formula':
                        f"{product_lhs} = {bracket2_rhs}",
                })

            # 动态构建 KL 基乘积公式 (记录全部)
            abstract_lhs = self._format_abstract_product(d_u_key, d_u_prime_key)
            self._kl_formulas.append(f"{abstract_lhs} = {product_lhs} = {bracket2_rhs}")

            # 保存结果
            self._save_single_result(flat_idx, d_u_key, d_u_prime_key,
                                     omega_deg, result, delta_info, elapsed,
                                     w0_du_inv=w0_du_inv, du_prime_w0=du_prime_w0)

            # 更新进度
            self._save_progress(flat_idx + 1)
            computed_this_session += 1

            # 进度显示
            progress_pct = (flat_idx + 1) / self.total_pairs * 100
            delta_count = len(delta_info)
            session_elapsed = time.time() - total_start
            avg_time = session_elapsed / computed_this_session if computed_this_session else 0
            remaining = (self.total_pairs - flat_idx - 1) * avg_time

            self._print(
                f"  [{flat_idx+1:5d}/{self.total_pairs}] ({progress_pct:5.1f}%) "
                f"d_u={d_u_key:>12s}, d_u'={d_u_prime_key:>12s} | "
                f"{elapsed:.2f}s | δ项={delta_count} | "
                f"预计剩余 {remaining:.0f}s"
            )

            # 定期释放缓存
            if computed_this_session % release_cache_interval == 0:
                self._reset_computation_caches()

            # 定期更新报告（或发现新的δ项时立即更新）
            if delta_count > 0 or computed_this_session % 100 == 0:
                self._report_completed = flat_idx + 1
                self._write_report('computing', time.time() - total_start)

        total_elapsed = time.time() - total_start
        self._print(f"\n{'='*70}")
        self._print(f"本次计算完成: {computed_this_session} 个乘积, 耗时 {total_elapsed:.2f}s")
        self._print(f"{'='*70}")

        # 自动汇总
        self.summarize(total_elapsed=total_elapsed)

    # =========================================================
    #  构建 KL 基乘积公式 (从计算结果)
    # =========================================================

    def _rebuild_state_from_results(self):
        """续算时从已有结果文件重建 _kl_formulas 和 _U1_collected"""
        from computation_report import build_bracket2_formula
        results_dir = os.path.join(self.output_dir, "results")
        if not os.path.isdir(results_dir):
            return
        result_files = sorted(f for f in os.listdir(results_dir) if f.endswith('.json'))
        self._print(f"  从 {len(result_files)} 个已有结果文件重建报告数据...")
        self._kl_formulas = []
        self._U1_collected = []
        for filename in result_files:
            filepath = os.path.join(results_dir, filename)
            with open(filepath, 'r', encoding='utf-8') as f:
                data = json.load(f)
            d_u = data.get('d_u', '')
            d_u_prime = data.get('d_u_prime', '')
            prod_f = data.get('product', {}).get('formula', '')
            b2 = data.get('bracket2_formula')
            if not b2:
                b2 = build_bracket2_formula(data.get('result', []))
            if prod_f:
                abstract = self._format_abstract_product(d_u, d_u_prime)
                self._kl_formulas.append(f"{abstract} = {prod_f} = {b2}")
            for item in data.get('delta_info', []):
                self._U1_collected.append({
                    'd_u': d_u,
                    'd_u_prime': d_u_prime,
                    'z1_formatted': item['z1_formatted'],
                    'delta_coeff': item['delta_coeff'],
                    'product_formula': f"{prod_f} = {b2}" if prod_f else '',
                })
        self._report_completed = len(result_files)
        self._print(f"  已恢复 {len(self._kl_formulas)} 个公式, {len(self._U1_collected)} 个 U₁ 项")

    def _build_kl_formulas_from_results(self, results_dir):
        """从全部结果文件构建所有 C_{w₀·d_u⁻¹}·C_{d_u'·w₀} 公式"""
        from computation_report import build_bracket2_formula

        result_files = sorted(f for f in os.listdir(results_dir) if f.endswith('.json'))
        formulas = []
        for filename in result_files:
            filepath = os.path.join(results_dir, filename)
            with open(filepath, 'r', encoding='utf-8') as f:
                data = json.load(f)

            d_u = data.get('d_u', '')
            d_u_prime = data.get('d_u_prime', '')
            prod_f = data.get('product', {}).get('formula', '')
            b2 = data.get('bracket2_formula')
            if not b2:
                b2 = build_bracket2_formula(data.get('result', []))
            if prod_f:
                abstract = self._format_abstract_product(d_u, d_u_prime)
                formulas.append(f"{abstract} = {prod_f} = {b2}")

        return formulas

    # =========================================================
    #  汇总
    # =========================================================

    def summarize(self, total_elapsed=0):
        """汇总所有结果，生成 U₁ 集合"""
        self._print(f"\n{'='*70}")
        self._print("汇总 U₁ 集合")
        self._print(f"{'='*70}")

        results_dir = os.path.join(self.output_dir, "results")
        U1_set = []

        result_files = sorted(f for f in os.listdir(results_dir) if f.endswith('.json'))
        self._print(f"  读取 {len(result_files)} 个结果文件...")

        for filename in result_files:
            filepath = os.path.join(results_dir, filename)
            with open(filepath, 'r', encoding='utf-8') as f:
                data = json.load(f)

            for item in data.get("delta_info", []):
                U1_set.append({
                    "d_u": data["d_u"],
                    "d_u_prime": data["d_u_prime"],
                    "z1_str": item["z1_str"],
                    "z1_formatted": item["z1_formatted"],
                    "omega_deg": item["omega_deg"],
                    "delta_coeff": item["delta_coeff"],
                })

        # 保存 U₁ 集合
        u1_path = os.path.join(self.output_dir, "U1_set.json")
        with open(u1_path, 'w', encoding='utf-8') as f:
            json.dump(U1_set, f, ensure_ascii=False, indent=2, cls=SageEncoder)

        self._print(f"\n  |U₁| = {len(U1_set)}")

        # 打印 z₁ 集合
        z1_set = set()
        for item in U1_set:
            z1_set.add(item["z1_formatted"])
        self._print(f"  z₁ ∈ {{ {', '.join(sorted(z1_set))} }}")

        # 按 d_u 分组统计
        from collections import Counter
        du_counts = Counter(item["d_u"] for item in U1_set)
        self._print(f"\n  按 d_u 分组统计:")
        for du, cnt in sorted(du_counts.items(), key=lambda x: -x[1])[:10]:
            self._print(f"    d_{{{du}}}: {cnt} 项")

        self._print(f"\n  U₁ 集合已保存到 {u1_path}")

        # 打印详细 U₁ 条目
        self._print(f"\n  U₁ 详细列表:")
        for item in U1_set:
            self._print(
                f"    (d_{{{item['d_u']}}}, d_{{{item['d_u_prime']}}}, "
                f"z₁={item['z1_formatted']}) → δ = {item['delta_coeff']}"
            )

        # 构建 kl_formulas (第3步)
        self._kl_formulas = self._build_kl_formulas_from_results(results_dir)

        # 生成最终报告
        self._U1_collected = []
        # 构建 (d_u, d_u') -> bracket2_formula 映射
        formula_cache = {}
        for filename in result_files:
            filepath = os.path.join(results_dir, filename)
            with open(filepath, 'r', encoding='utf-8') as f:
                fdata = json.load(f)
            if fdata.get('delta_info'):
                key = (fdata['d_u'], fdata['d_u_prime'])
                if key not in formula_cache:
                    b2 = fdata.get('bracket2_formula')
                    if not b2:
                        from computation_report import build_bracket2_formula
                        b2 = build_bracket2_formula(fdata.get('result', []))
                    prod_f = fdata.get('product', {}).get('formula', '')
                    formula_cache[key] = f"{prod_f} = {b2}"

        for item in U1_set:
            fkey = (item['d_u'], item['d_u_prime'])
            self._U1_collected.append({
                'd_u': item['d_u'],
                'd_u_prime': item['d_u_prime'],
                'z1_formatted': item['z1_formatted'],
                'delta_coeff': item['delta_coeff'],
                'product_formula': formula_cache.get(fkey, ''),
            })
        self._report_completed = len(result_files)
        self._write_report('completed', total_elapsed)
        self._print(f"  计算报告已保存到 {self.report_path}")

        return U1_set


# ==========================================
# 命令行入口
# ==========================================

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="A4型仿射Weyl群 KL系数持久化计算")
    parser.add_argument("--output-dir", "-o", default="a4_results",
                        help="输出目录 (默认: a4_results)")
    parser.add_argument("--release-interval", "-r", type=int, default=1,
                        help="每隔多少个乘积释放缓存 (默认: 1)")
    parser.add_argument("--summarize", "-s", action="store_true",
                        help="只汇总已有结果，不计算")
    parser.add_argument("--debug", "-d", action="store_true",
                        help="调试模式，输出详细计算日志")
    parser.add_argument("--quiet", "-q", action="store_true",
                        help="静默模式")

    args = parser.parse_args()

    calc = A4PersistentComputation(
        output_dir=args.output_dir,
        verbose=not args.quiet,
        debug=args.debug,
    )

    if args.summarize:
        calc.summarize()
    else:
        calc.run(release_cache_interval=args.release_interval)
