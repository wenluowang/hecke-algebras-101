#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A3型仿射Weyl群 KL系数完整计算基础链

实现论文《A3型仿射Weyl群最低双边胞腔上的Kazhdan-Lusztig系数》(魏玉丽) 中的完整计算流程：

计算基础链：
    正确的 x_i 表达式 → 正确的 d_w 表达式 → 引理3.1.1中的 C_w 乘积公式 
                     → δ 系数信息 → 最终 KL 系数 μ

主要模块：
1. 基本支配权 x_1, x_2, x_3 的群元素表达式 (论文第291页)
2. d_w 的构造：d_w = w * ∏_{α∈Δ, w(α)∈R⁻} x_α (论文第292页)  
3. KL 基乘积计算：C_{w₀} · C_{d_u'·w₀} (引理3.1.1)
4. δ 系数提取
5. μ 系数计算 (定理3.2.1)

记号约定:
- 生成元: s_0, s_1, s_2, s_3 (仿射 Dynkin 图为 4-环)
- 有限 Weyl 群: W_0 = <s_1, s_2, s_3> ≅ S_4
- 最长元素: w_0 (长度 6)
- 扩展仿射 Weyl 群: W̃ = Ω ⋊ W，其中 Ω = {e, ω, ω², ω³}
- 旋转自同构: ω(s_i) = s_{i-1 mod 4} (逆时针旋转)
"""

from sage.all import *
import time
import itertools


class A3KLComputationChain:
    """
    A3型仿射Weyl群 KL系数完整计算链
    
    实现从基本支配权到最终 KL 系数的完整计算流程
    """
    
    def __init__(self, verbose=True, fast_mode=False):
        self.verbose = verbose
        self.fast_mode = fast_mode
        self._kl_cache = {}       # 缓存 KL 乘积结果
        self._cp_cache = {}       # 缓存 Cp 元素
        self._mu_cache = {}       # 缓存 μ 系数
        self._interval_cache = {} # 缓存 Bruhat 区间
        self._P_cache = {}        # 缓存 KL 多项式
        self._decomp_cache = {}   # 缓存分解结果
        self._decomp_best = {}    # 最佳分解
        self._decomp_right_cache = {}   # 缓存右分解结果
        self._decomp_right_best = {}    # 最佳右分解
        self._print_header("A3型仿射Weyl群 KL系数计算链初始化")
        
        # =========================================================
        # 第0步：初始化 Coxeter 群
        # =========================================================
        self._setup_coxeter_group()
        
        # =========================================================
        # 第1步：定义基本支配权 x_1, x_2, x_3
        # =========================================================
        self._setup_fundamental_weights()
        
        # =========================================================
        # 初始化 Hecke 代数
        # =========================================================
        self._setup_hecke_algebra()
        
        # =========================================================
        # 第2步：构造所有 d_w
        # =========================================================
        self._construct_all_d_w()
        
        self._print("初始化完成！")
        
    def _print(self, msg):
        if self.verbose:
            print(msg)
    
    def _print_header(self, title):
        if self.verbose:
            print(f"\n{'='*70}")
            print(title)
            print(f"{'='*70}\n")
    
    # =========================================================
    # 第0步：Coxeter 群初始化
    # =========================================================
    
    def _setup_coxeter_group(self):
        """初始化 A3~ Coxeter 群"""
        n = 4
        self.n = n  # 记录阶数
        M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
        edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
        for (i, j) in edges:
            M[i][j] = 3
            M[j][i] = 3
        matrix_M = Matrix(ZZ, M)
        self.W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
        
        # 创建一个用于 KL 多项式计算的 Coxeter 群（使用默认实现，支持 kazhdan_lusztig_polynomial）
        self.W_kl = CoxeterGroup(matrix_M, index_set=list(range(n)))
        
        # 创建 KazhdanLusztigPolynomial 类用于计算 KL 多项式
        from sage.rings.polynomial.laurent_polynomial_ring import LaurentPolynomialRing
        P_kl = LaurentPolynomialRing(QQ, 'q')
        q_kl = P_kl.gen()
        from sage.combinat.kazhdan_lusztig import KazhdanLusztigPolynomial
        self.KL_poly = KazhdanLusztigPolynomial(self.W_kl, q_kl)
        self.q_kl = q_kl
        
        self.s = {i: self.W.simple_reflection(i) for i in range(n)}
        self.e = self.W.one()
        
        # 有限 Weyl 群 W_0 = <s_1, s_2, s_3> 的最长元
        self.w0 = self.s[1] * self.s[2] * self.s[3] * self.s[1] * self.s[2] * self.s[1]
        
        # 有限 Weyl 群 W_0 的所有元素
        self.W0_elements = self._generate_W0_elements()
        
        self._print(f"✓ Coxeter 群初始化完成")
        self._print(f"  w₀ = {self._elem_str(self.w0)} (长度 {self.w0.length()})")
        self._print(f"  |W₀| = {len(self.W0_elements)}")
    
    def _generate_W0_elements(self):
        """生成有限 Weyl 群 W_0 = <s_1, s_2, s_3> 的所有元素"""
        elements = {self.e}
        queue = [self.e]
        
        while queue:
            w = queue.pop(0)
            for i in [1, 2, 3]:  # 只用 s_1, s_2, s_3
                ws = w * self.s[i]
                if ws not in elements:
                    elements.add(ws)
                    queue.append(ws)
        
        return list(elements)
    
    def _elem_str(self, w):
        """返回群元素的 reduced word 字符串"""
        word = list(w.reduced_word())
        return ''.join(map(str, word)) if word else 'e'
    
    # =========================================================
    # 扩张群元素相关方法
    # =========================================================
    
    def omega_action(self, w, k):
        """
        计算 ω^k(w) = ω^k · w · ω^{-k}
        论文定义: ω(s_i) = s_{i-1 mod 4}
        所以 ω^k(s_i) = s_{i-k mod 4}
        """
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i - k) % 4 for i in word]
        return self.W.from_reduced_word(new_word)
    
    def omega_inv_action(self, w, k):
        """
        计算 ω^{-k}(w)
        ω^{-1}(s_i) = s_{i+1 mod 4}
        所以 ω^{-k}(s_i) = s_{i+k mod 4}
        """
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i + k) % 4 for i in word]
        return self.W.from_reduced_word(new_word)
    
    class ExtendedElement:
        """
        扩张仿射 Weyl 群 W̃ 中的元素
        表示为 ω^k · w，其中 k ∈ {0,1,2,3}，w ∈ W
        """
        def __init__(self, parent, k, w):
            self.parent = parent
            self.k = k % 4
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
            """
            群乘法: (ω^k · u) · (ω^m · v) = ω^{k+m} · (ω^{-m}(u) · v)
            """
            new_k = (self.k + other.k) % 4
            shifted_u = self.parent.omega_inv_action(self.w, other.k)
            new_w = shifted_u * other.w
            return self.parent.ExtendedElement(self.parent, new_k, new_w)
        
        def __eq__(self, other):
            return self.k == other.k and self.w == other.w
        
        def __hash__(self):
            return hash((self.k, tuple(self.w.reduced_word())))
        
        def inverse(self):
            """
            计算逆元: (ω^k · w)^{-1} = ω^{-k} · ω^k(w^{-1}) = ω^{-k} · ω^k(w)^{-1}
            
            实际上: (ω^k · w)^{-1} = w^{-1} · ω^{-k}
            而 w^{-1} · ω^{-k} = ω^{-k} · ω^k(w^{-1})
            """
            # w 的逆（在 Coxeter 群中 w^{-1} = w）
            w_inv = self.w.inverse()
            # ω^k(w^{-1})
            w_inv_rotated = self.parent.omega_action(w_inv, self.k)
            return self.parent.ExtendedElement(self.parent, -self.k, w_inv_rotated)
    
    def ext(self, k, w=None):
        """创建扩张群元素的便捷方法"""
        if w is None:
            w = self.e
        return self.ExtendedElement(self, k, w)
    
    # =========================================================
    # 第1步：基本支配权
    # =========================================================
    
    def _setup_fundamental_weights(self):
        """
        定义基本支配权 x_1, x_2, x_3
        
        论文第291页:
        - x_1 = ω · s_2 s_3 s_0
        - x_2 = ω² · s_0 s_1 s_3 s_0  
        - x_3 = ω³ · s_2 s_1 s_0
        """
        s = self.s
        
        self.x1 = self.ext(1, s[2] * s[3] * s[0])
        self.x2 = self.ext(2, s[0] * s[1] * s[3] * s[0])
        self.x3 = self.ext(3, s[2] * s[1] * s[0])
        
        # 存储为字典便于查询
        self.fund_weights = {
            1: self.x1,  # α_1 对应 x_1
            2: self.x2,  # α_2 对应 x_2
            3: self.x3   # α_3 对应 x_3
        }
        
        self._print(f"✓ 基本支配权定义完成")
        self._print(f"  x₁ = {self.x1}")
        self._print(f"  x₂ = {self.x2}")
        self._print(f"  x₃ = {self.x3}")
    
    # =========================================================
    # 第2步：d_w 的构造
    # =========================================================
    
    def _construct_all_d_w(self):
        """
        构造所有 d_w
        
        论文第292页公式:
        d_w = w · ∏_{α ∈ Δ, w(α) ∈ R⁻} x_α
        
        其中:
        - Δ = {α_1, α_2, α_3} 是简单根系统
        - R⁻ 是负根集
        - w(α_i) ∈ R⁻ 等价于 l(w·s_i) < l(w)，即 i 在 w 的**右下降集**中
        
        注意：原代码错误地使用了左下降集 l(s_i·w) < l(w)
        正确的应该是右下降集 l(w·s_i) < l(w)
        """
        self.d_elements = {}
        
        self._print(f"\n✓ 构造 d_w 元素")
        
        for w in self.W0_elements:
            # 计算 w 的右下降集 (哪些 i 使得 w(α_i) ∈ R⁻)
            # w(α_i) ∈ R⁻ 等价于 l(w·s_i) < l(w)
            right_descents = []
            for i in [1, 2, 3]:
                w_si = w * self.s[i]
                if w_si.length() < w.length():
                    right_descents.append(i)
            
            # d_w = w · ∏_{i ∈ right_descents} x_i
            # 乘积顺序按索引排序保证一致性
            d_w = self.ext(0, w)
            for i in sorted(right_descents):
                d_w = d_w * self.fund_weights[i]
            
            self.d_elements[self._elem_str(w)] = d_w
            
            desc_str = ','.join(map(str, right_descents)) if right_descents else '∅'
            d_w_inv = d_w.inverse()
            self._print(f"  d_{{{self._elem_str(w)}}} = {d_w}, d_{{{self._elem_str(w)}}}⁻¹ = {d_w_inv}  (右下降集: {{{desc_str}}})")
        
        self._print(f"  共构造 {len(self.d_elements)} 个 d_w 元素")
    
    def get_d(self, w):
        """获取 d_w，w 可以是群元素或字符串"""
        if isinstance(w, str):
            return self.d_elements.get(w)
        else:
            return self.d_elements.get(self._elem_str(w))
    
    # =========================================================
    # Hecke 代数和 KL 基
    # =========================================================
    
    def _setup_hecke_algebra(self):
        """初始化 Hecke 代数"""
        self.R = LaurentPolynomialRing(QQ, 'v')
        self.v = self.R.gen()
        self.TWO = self.v + self.v**(-1)  # [2] = v + v^{-1}
        
        self.H = IwahoriHeckeAlgebra(self.W, self.v, -self.v**(-1))
        self.Cp = self.H.Cp()  # KL 基 C'_w
        self.T = self.H.T()    # 标准基 T_w
        
        self._print(f"✓ Hecke 代数初始化完成")
    
    def format_coeff(self, coeff):
        """
        将 Laurent 多项式系数转换为 [2] 的多项式表示
        
        例如: v^-3 + 2v^-1 + 2v + v^3 = [2]^3 - [2]
        """
        if coeff == 0:
            return "0"
        
        # 尝试用 [2] 的幂次展开来匹配
        # [2]^n 的展开式
        TWO = self.TWO
        
        # 预计算 [2]^k 的值，用于匹配
        two_powers = {0: self.R(1)}
        for k in range(1, 10):
            two_powers[k] = TWO ** k
        
        # 尝试将 coeff 表示为 [2] 的多项式
        # 从高次往低次尝试
        result_terms = []
        remaining = coeff
        
        for power in range(9, -1, -1):
            if remaining == 0:
                break
            
            two_p = two_powers[power]
            # 检查 remaining 是否能被 two_p 的首项系数整除
            # 简单方法：尝试不同的整数系数
            for c in range(-10, 11):
                if c == 0:
                    continue
                test = remaining - c * two_p
                # 检查 test 是否是更低阶 [2] 多项式
                if test == 0 or self._is_lower_degree_two_poly(test, power):
                    if c == 1:
                        if power == 0:
                            result_terms.append("1")
                        elif power == 1:
                            result_terms.append("[2]")
                        else:
                            result_terms.append(f"[2]^{power}")
                    elif c == -1:
                        if power == 0:
                            result_terms.append("-1")
                        elif power == 1:
                            result_terms.append("-[2]")
                        else:
                            result_terms.append(f"-[2]^{power}")
                    else:
                        if power == 0:
                            result_terms.append(f"{c}")
                        elif power == 1:
                            result_terms.append(f"{c}[2]")
                        else:
                            result_terms.append(f"{c}[2]^{power}")
                    remaining = test
                    break
        
        if remaining != 0:
            # 无法完全用 [2] 表示，返回原始形式
            return str(coeff)
        
        if not result_terms:
            return "0"
        
        # 组合结果
        result = result_terms[0]
        for term in result_terms[1:]:
            if term.startswith('-'):
                result += " " + term
            else:
                result += " + " + term
        
        return result
    
    def _is_lower_degree_two_poly(self, poly, max_power):
        """检查多项式是否可以用 [2]^k (k < max_power) 的线性组合表示"""
        if poly == 0:
            return True
        # 简单检查：多项式的最高次幂
        try:
            d = poly.dict()
            max_deg = max(abs(k) for k in d.keys()) if d else 0
            return max_deg < max_power
        except:
            return False
    
    def format_element_as_zw0(self, w, omega_deg=0):
        """
        将元素格式化为 z·w0 形式（如果可能）
        
        检查 w 是否可以写成 z·w0 的形式，其中 z 是某个已知元素
        """
        # 检查是否是 w0 本身
        if w == self.w0:
            if omega_deg == 0:
                return "w₀"
            elif omega_deg == 1:
                return "ω·w₀"
            else:
                return f"ω^{omega_deg}·w₀"
        
        # 检查是否是 x_i·w0 形式
        # x_i·w0 = (ω^k · z) · w0，其 W 部分是 z·w0
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3)]:
            xi_w0 = xi * self.ext(0, self.w0)
            if w == xi_w0.w and omega_deg == xi_w0.k:
                return f"x{i}·w₀"
        
        # 检查是否是 translation·w0 形式
        # w = z·w0 等价于 w·w0^{-1} = z (因为 w0^{-1} = w0)
        z = w * self.w0  # z = w · w0
        z_len = z.length()
        
        if z_len <= 4:  # 只对短元素尝试
            z_str = self._elem_str(z)
            if omega_deg == 0:
                if z_str == 'e':
                    return "w₀"
                return f"{z_str}·w₀"
            elif omega_deg == 1:
                if z_str == 'e':
                    return "ω·w₀"
                return f"ω·{z_str}·w₀"
            else:
                if z_str == 'e':
                    return f"ω^{omega_deg}·w₀"
                return f"ω^{omega_deg}·{z_str}·w₀"
        
        # 无法简化，返回原始形式
        elem_str = self._elem_str(w)
        if omega_deg == 0:
            return elem_str
        elif omega_deg == 1:
            return f"ω·{elem_str}"
        else:
            return f"ω^{omega_deg}·{elem_str}"
    
    # =========================================================
    # 第3步：KL 基乘积计算 (Phase A/B 优化版)
    # =========================================================
    
    def _get_bruhat_lower_covers(self, w):
        """获取 Bruhat 序中 w 的下覆盖元素"""
        return list(w.bruhat_lower_covers())
    
    def _bruhat_interval_leq(self, w):
        """获取 Bruhat 区间 [e, w] 中的所有元素（带缓存）"""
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
    
    def _left_descents(self, w):
        """获取 w 的左下降集"""
        return list(w.descents(side='left'))

    def _right_descents(self, w):
        """获取 w 的右下降集"""
        return list(w.descents(side='right'))

    def _get_mu_fast(self, y, w):
        """
        快速计算 μ(y, w)，带缓存
        使用引理 2.1.2 全部5个条件
        """
        if not y.bruhat_le(w):
            return 0
        dy = w.length() - y.length()
        if dy <= 0 or dy % 2 == 0:
            return 0
        if dy == 1:
            return 1
        
        # 引理 2.1.2(5): D_L(w) ⊆ D_L(y) 且 D_R(w) ⊆ D_R(y)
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

        # 引理 2.1.2(4): μ(y,w) = μ(y⁻¹, w⁻¹)，检查逆元对缓存
        y_inv = y.inverse()
        w_inv = w.inverse()
        inv_key = (tuple(y_inv.reduced_word()), tuple(w_inv.reduced_word()))
        if inv_key in self._mu_cache:
            mu = self._mu_cache[inv_key]
            self._mu_cache[key] = mu
            return mu
        
        # 从 KL 多项式计算 μ（使用 KazhdanLusztigPolynomial 类）
        try:
            # 将元素转换到 W_kl 群中
            y_kl = self.W_kl.from_reduced_word(list(y.reduced_word()))
            w_kl = self.W_kl.from_reduced_word(list(w.reduced_word()))
            P = self.KL_poly.P(y_kl, w_kl)
            target_deg = (dy - 1) // 2
            
            # P 是 Laurent 多项式，获取其多项式表示
            # 对于 KL 多项式，它实际上是普通多项式（非负次幂）
            P_coeffs = P.dict() if hasattr(P, 'dict') else {}
            
            if P_coeffs:
                max_deg = max(P_coeffs.keys())
                if max_deg == target_deg:
                    mu = int(P_coeffs[max_deg])
                else:
                    mu = 0
            elif P == 1 and target_deg == 0:
                mu = 1
            elif P == 0:
                mu = 0
            else:
                # 尝试将 P 转换为多项式并获取系数
                try:
                    P_poly = P.polynomial_construction()[0]
                    if P_poly.degree() == target_deg:
                        mu = int(P_poly.leading_coefficient())
                    else:
                        mu = 0
                except:
                    mu = 0
        except Exception as e:
            # 如果出错，回退到使用 Hecke 代数计算
            mu = self._compute_mu_via_hecke(y, w)
        
        self._mu_cache[key] = mu
        return mu
    
    def _compute_mu_via_hecke(self, y, w):
        """
        通过 Hecke 代数计算 μ(y, w)
        使用公式: C_w = Σ_{y≤w} P_{y,w}(v) T_y
        μ(y, w) 是 P_{y,w}(v) 的最高次项系数
        """
        try:
            dy = w.length() - y.length()
            if dy <= 0 or dy % 2 == 0:
                return 0
            
            # 获取 C_w 在 T 基下的展开
            Cw = self.Cp[w]
            Cw_T = self.T(Cw)
            
            # 提取 T_y 的系数
            for elem, coeff in Cw_T:
                if elem == y:
                    # P_{y,w}(v) = coeff / v^{-l(y)}
                    # μ(y, w) 是 P_{y,w} 的最高次项系数
                    target_deg = (dy - 1) // 2
                    # coeff 是 v^{-l(y)} * P_{y,w}(v^{-1})
                    # 需要提取正确的系数
                    P_coeffs = coeff * self.v**(y.length())
                    if hasattr(P_coeffs, 'degree') and P_coeffs.degree() == target_deg:
                        return int(P_coeffs.leading_coefficient())
                    return 0
            return 0
        except:
            return 0
    
    def _candidates_from_subwords(self, s_idx, w, w_word):
        """
        引理 2.1.3 的候选集: y < w, sy < y, dy 为奇数
        Bruhat区间 + SageMath内置下降集 + 引理 2.1.2 全部5条件
        """
        Lw = w.length()
        left_desc_set = set(w.descents(side='left'))
        right_desc_set = set(w.descents(side='right'))
        
        cand = []
        local = {}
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
            local[y] = list(y.reduced_word())
        
        return cand, local
    
    def Cs_times_Cw_lemma213(self, s_idx, w, w_word=None):
        """
        使用引理 2.1.3 计算 C_s · C_w
        
        公式:
        - 若 sw < w: C_s · C_w = [2] C_w
        - 若 sw > w: C_s · C_w = C_{sw} + Σ_{y: sy<y<w, dy odd} μ(y,w) C_y
        """
        s = self.s[s_idx]
        sw = s * w
        
        # 下降情况
        if sw.length() < w.length():
            return {w: self.TWO}
        
        # 上升情况
        out = {sw: self.R.one()}
        
        if w_word is None:
            w_word = list(w.reduced_word())
        
        cand, local = self._candidates_from_subwords(s_idx, w, w_word)
        
        for y in cand:
            mu = self._get_mu_fast(y, w)
            if mu != 0:
                if y in out:
                    out[y] = out[y] + self.R(mu)
                else:
                    out[y] = self.R(mu)
        
        return {k: c for k, c in out.items() if c != 0}
    
    def _decompose_once(self, u, preferred_word=None):
        """
        Phase A: 分解 C_u = C_s · C_r - Σ μ(y,r) C_y
        """
        if u in self._decomp_best:
            return self._decomp_best[u]
        
        key = (u, tuple(preferred_word) if preferred_word else None)
        if key in self._decomp_cache:
            return self._decomp_cache[key]
        
        u_word = list(preferred_word) if preferred_word else list(u.reduced_word())
        if not u_word:
            return None
        
        s_idx = u_word[0]
        r_word = u_word[1:]
        r = self.W.from_reduced_word(r_word) if r_word else self.e
        
        prod = self.Cs_times_Cw_lemma213(s_idx, r, w_word=r_word)
        lower = {y: c for y, c in prod.items() if y != u}
        
        info = {
            "u": u,
            "u_word": u_word,
            "s": s_idx,
            "r": r,
            "r_word": r_word,
            "lower": lower,
        }
        
        self._decomp_cache[key] = info
        if u not in self._decomp_best:
            self._decomp_best[u] = info
        
        return info
    
    def _ensure_decomposed(self, u):
        """确保 u 已被分解"""
        if u.length() <= 1 or u == self.e:
            return None
        if u in self._decomp_best:
            return self._decomp_best[u]
        return self._decompose_once(u)
    
    def _merge_scaled(self, dst, src, scale):
        """合并 src 到 dst，乘以 scale"""
        for w, c in src.items():
            if w in dst:
                dst[w] = dst[w] + scale * c
            else:
                dst[w] = scale * c
            if dst[w] == 0:
                del dst[w]
    
    def _left_multiply_simple_on_dict(self, s_idx, expr_dict):
        """对字典中的每个 C_w 左乘 C_s"""
        out = {}
        for w, a in expr_dict.items():
            w_word = list(w.reduced_word())
            prod = self.Cs_times_Cw_lemma213(s_idx, w, w_word=w_word)
            self._merge_scaled(out, prod, a)
        return out
    
    def C_product_using_tree(self, u, v):
        """
        Phase B: 使用分解树计算 C_u · C_v
        """
        key = (tuple(u.reduced_word()), tuple(v.reduced_word()))
        if key in self._kl_cache:
            return self._kl_cache[key]
        
        # 基本情况: u = e
        if u == self.e:
            out = {v: self.R.one()}
            self._kl_cache[key] = out
            return out
        
        # 基本情况: u = s (单个生成元)
        if u.length() == 1:
            for i in range(self.n):
                if u == self.s[i]:
                    v_word = list(v.reduced_word())
                    out = self.Cs_times_Cw_lemma213(i, v, w_word=v_word)
                    self._kl_cache[key] = out
                    return out
            raise RuntimeError("Length-1 element is not a simple reflection?")
        
        # 递归情况: 使用分解
        info = self._ensure_decomposed(u)
        s_idx = info["s"]
        r = info["r"]
        r_word = info["r_word"]
        lower = info["lower"]
        
        # 递归计算 C_r · C_v
        main = self.C_product_using_tree(r, v)
        
        # 左乘 C_s
        out = self._left_multiply_simple_on_dict(s_idx, main)
        
        # 减去 lower 项
        for y, ccoef in lower.items():
            term = self.C_product_using_tree(y, v)
            self._merge_scaled(out, term, -ccoef)
        
        self._kl_cache[key] = out
        return out
    
    # =========================================================
    # 右乘公式和右分解 (Phase A/B 右版本)
    # =========================================================
    
    def _candidates_from_subwords_right(self, s_idx, w, w_word):
        """
        右乘版候选集: y < w, ys < y, l(w)-l(y) 为奇数
        Bruhat区间 + SageMath内置下降集 + 引理 2.1.2 全部5条件
        """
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
    
    def Cw_times_Cs_right(self, w, s_idx, w_word=None):
        """
        右乘版引理 2.1.3: 计算 C_w · C_s
        
        公式:
        - 若 ws < w: C_w · C_s = [2] C_w
        - 若 ws > w: C_w · C_s = C_{ws} + Σ_{y: ys<y<w, dy odd} μ(y,w) C_y
        """
        s = self.s[s_idx]
        ws = w * s
        
        # 下降情况
        if ws.length() < w.length():
            return {w: self.TWO}
        
        # 上升情况
        out = {ws: self.R.one()}
        
        if w_word is None:
            w_word = list(w.reduced_word())
        
        cand = self._candidates_from_subwords_right(s_idx, w, w_word)
        
        for y in cand:
            mu = self._get_mu_fast(y, w)
            if mu != 0:
                if y in out:
                    out[y] = out[y] + self.R(mu)
                else:
                    out[y] = self.R(mu)
        
        return {k: c for k, c in out.items() if c != 0}
    
    def _right_multiply_simple_on_dict(self, expr_dict, s_idx):
        """对字典中的每个 C_w 右乘 C_s"""
        out = {}
        for w, a in expr_dict.items():
            w_word = list(w.reduced_word())
            prod = self.Cw_times_Cs_right(w, s_idx, w_word=w_word)
            self._merge_scaled(out, prod, a)
        return out
    
    def _decompose_right_once(self, v, preferred_word=None):
        """
        右分解: C_v = C_{r'} · C_t - Σ c_z C_z
        
        取 v 的 reduced word 的最后一个字母作为 t
        """
        if v in self._decomp_right_best:
            return self._decomp_right_best[v]
        
        key = ('right', v, tuple(preferred_word) if preferred_word else None)
        if key in self._decomp_right_cache:
            return self._decomp_right_cache[key]
        
        v_word = list(preferred_word) if preferred_word else list(v.reduced_word())
        if not v_word:
            return None
        
        t_idx = v_word[-1]
        r_word = v_word[:-1]
        r = self.W.from_reduced_word(r_word) if r_word else self.e
        
        # C_{r'} · C_t
        prod = self.Cw_times_Cs_right(r, t_idx, w_word=r_word)
        lower = {z: c for z, c in prod.items() if z != v}
        
        info = {
            "v": v,
            "v_word": v_word,
            "t": t_idx,
            "r": r,
            "r_word": r_word,
            "lower": lower,
        }
        
        self._decomp_right_cache[key] = info
        if v not in self._decomp_right_best:
            self._decomp_right_best[v] = info
        
        return info
    
    def _ensure_right_decomposed(self, v):
        """确保 v 已被右分解"""
        if v.length() <= 1 or v == self.e:
            return None
        if v in self._decomp_right_best:
            return self._decomp_right_best[v]
        return self._decompose_right_once(v)
    
    def C_product_both_sides(self, u, v):
        """
        使用双边分解树计算 C_u · C_v
        
        核心思想:
        - 如果 l(u) <= l(v): 从左侧分解 u
          C_u · C_v = C_s · (C_r · C_v) - Σ lower_l · C_v
        - 如果 l(u) > l(v): 从右侧分解 v
          C_u · C_v = (C_u · C_{r'}) · C_t - Σ (C_u · lower_r)
        
        优势: 递归深度约为 min(l(u), l(v))，而非 l(u)
        """
        key = (tuple(u.reduced_word()), tuple(v.reduced_word()))
        if key in self._kl_cache:
            return self._kl_cache[key]
        
        # 基本情况: u = e
        if u == self.e:
            out = {v: self.R.one()}
            self._kl_cache[key] = out
            return out
        
        # 基本情况: v = e
        if v == self.e:
            out = {u: self.R.one()}
            self._kl_cache[key] = out
            return out
        
        # 基本情况: u 是单个生成元
        if u.length() == 1:
            for i in range(self.n):
                if u == self.s[i]:
                    v_word = list(v.reduced_word())
                    out = self.Cs_times_Cw_lemma213(i, v, w_word=v_word)
                    self._kl_cache[key] = out
                    return out
        
        # 基本情况: v 是单个生成元
        if v.length() == 1:
            for i in range(self.n):
                if v == self.s[i]:
                    u_word = list(u.reduced_word())
                    out = self.Cw_times_Cs_right(u, i, w_word=u_word)
                    self._kl_cache[key] = out
                    return out
        
        # 选择分解方向: 分解较长的那个因子（避免产生超长中间元素的μ计算）
        if u.length() <= v.length():
            # 从左侧分解 u（较长因子）: C_u = C_s · C_r - lower
            info = self._ensure_decomposed(u)
            s_idx = info["s"]
            r = info["r"]
            lower = info["lower"]
            
            main = self.C_product_both_sides(r, v)
            out = self._left_multiply_simple_on_dict(s_idx, main)
            
            for y, ccoef in lower.items():
                term = self.C_product_both_sides(y, v)
                self._merge_scaled(out, term, -ccoef)
        else:
            # 从右侧分解 v（较长因子）: C_v = C_{r'} · C_t - lower
            info = self._ensure_right_decomposed(v)
            t_idx = info["t"]
            r = info["r"]
            lower = info["lower"]
            
            main = self.C_product_both_sides(u, r)
            out = self._right_multiply_simple_on_dict(main, t_idx)
            
            for z, ccoef in lower.items():
                term = self.C_product_both_sides(u, z)
                self._merge_scaled(out, term, -ccoef)
        
        self._kl_cache[key] = out
        return out
    
    def compute_Cw_product(self, w1, w2, method='both'):
        """
        计算 C_{w1} · C_{w2} 在 W 中（不涉及 ω 度数）
        返回字典 {w: coefficient}
        
        参数:
            method: 'left' 使用左分解, 'both' 使用双边分解
        """
        if method == 'left':
            return self.C_product_using_tree(w1, w2)
        else:
            return self.C_product_both_sides(w1, w2)
    
    def compute_extended_product(self, elem1, elem2):
        """
        计算扩张群中 C_{elem1} · C_{elem2}
        
        输入: elem1, elem2 是 ExtendedElement
        输出: (omega_degree, {w: coefficient})
        
        关键公式:
        C_{ω^k·w} := T_ω^k · C_w
        
        所以:
        C_{ω^{k1}·w1} · C_{ω^{k2}·w2} = T_ω^{k1} · C_{w1} · T_ω^{k2} · C_{w2}
        
        用对易关系 C_w · T_ω^k = T_ω^k · C_{ω^{-k}(w)}:
        = T_ω^{k1} · T_ω^{k2} · C_{ω^{-k2}(w1)} · C_{w2}
        = T_ω^{k1+k2} · (C_{ω^{-k2}(w1)} · C_{w2})
        """
        k1, w1 = elem1.k, elem1.w
        k2, w2 = elem2.k, elem2.w
        
        # 对 w1 应用 ω^{-k2}
        w1_shifted = self.omega_inv_action(w1, k2)
        
        # 计算 W 中的 KL 乘积
        result_dict = self.compute_Cw_product(w1_shifted, w2)
        
        # 结果在 ω^{k1+k2} 度数 (A3: mod 4)
        total_k = (k1 + k2) % 4
        
        return total_k, result_dict
    
    # =========================================================
    # 第4步：δ 系数提取
    # =========================================================
    
    def _extract_coefficient(self, poly, degree):
        """
        从 Laurent 多项式中提取指定次数的系数
        """
        if poly == 0:
            return 0
        try:
            d = poly.dict()
            return d.get(degree, 0)
        except:
            return 0
    
    def _extract_U1_from_product(self, left_desc, right_desc, omega_deg, result_dict, target_degree=5):
        """
        从单个 KL 乘积结果中提取 U₁ 信息
        
        参数:
            target_degree: 目标次数（A3 默认 v^5）
        """
        extracted = []
        for w, coeff in result_dict.items():
            delta_coeff = self._extract_coefficient(coeff, target_degree)
            if delta_coeff != 0:
                # z1 = w · w0 (因为结果是 z1·w0 形式)
                z1 = w * self.w0
                z1_str = self._elem_str(z1)
                z1_formatted = self._format_z1_as_fund_weight(z1, omega_deg)
                extracted.append((left_desc, right_desc, z1_str, omega_deg, delta_coeff, z1_formatted))
        return extracted
    
    def _format_z1_as_fund_weight(self, z1, omega_deg):
        """
        将 z1 格式化为基本支配权的形式
        
        z1 ∈ {0, x₁, x₂, x₃} 其中 x₁, x₂, x₃ 是三个基本权
        
        返回格式化字符串，如 "0", "x₁", "x₂", "x₃" 或原始形式
        """
        # z1 是 W 中的元素，需要结合 omega_deg 来判断
        # 完整的扩张群元素是 ω^{omega_deg} · z1
        
        z1_ext = self.ext(omega_deg, z1)
        
        # 检查是否是单位元 (0)
        if z1 == self.e and omega_deg == 0:
            return "0"
        
        # 检查是否是 x₁, x₂, x₃
        if z1_ext == self.x1:
            return "x₁"
        if z1_ext == self.x2:
            return "x₂"
        if z1_ext == self.x3:
            return "x₃"
        
        # 尝试检查是否是基本权的乘积组合
        # x_i · x_j 等
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3)]:
            for j, xj in [(1, self.x1), (2, self.x2), (3, self.x3)]:
                if z1_ext == xi * xj:
                    return f"x_{i}x_{j}"
        
        # 尝试三个基本权的乘积
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3)]:
            for j, xj in [(1, self.x1), (2, self.x2), (3, self.x3)]:
                for k, xk in [(1, self.x1), (2, self.x2), (3, self.x3)]:
                    if z1_ext == xi * xj * xk:
                        return f"x_{i}x_{j}x_{k}"
        
        # 无法识别，返回原始形式
        if omega_deg == 0:
            return self._elem_str(z1)
        elif omega_deg == 1:
            return f"ω·{self._elem_str(z1)}"
        else:
            return f"ω^{omega_deg}·{self._elem_str(z1)}"
    
    def _process_product_and_extract_delta(self, idx, left_desc, right_desc, omega_deg, result, elapsed, target_degree):
        """
        统一处理乘积结果：打印并提取 δ 系数
        """
        omega_info = f" (ω^{omega_deg} 度数)" if omega_deg > 0 else ""
        self._print(f"  乘积结果{omega_info} (耗时 {elapsed:.2f}s):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
        
        # 提取 δ 系数
        extracted = self._extract_U1_from_product(left_desc, right_desc, omega_deg, result, target_degree)
        
        if extracted:
            self._print(f"  δ 提取: {len(extracted)} 个非零项")
            for item in extracted:
                # item = (left_desc, right_desc, z1_str, omega_deg, delta_coeff, z1_formatted)
                z1_formatted = item[5] if len(item) > 5 else item[2]
                self._print(f"    δ({left_desc}, {right_desc}, z₁={z1_formatted}) = {item[4]}")
        
        return extracted
    
    def verify_kl_products(self, max_omega=None):
        """
        验证 KL 基乘积，同时提取 δ 系数（v^5 项）
        
        计算所有 C_{w₀·d_u⁻¹} · C_{d_u'·w₀} 的乘积并提取 U₁ 集合
        """
        self._print_header("验证 KL 基乘积 & 提取 δ 系数 (完整 d_u 版本)")
        
        if max_omega is None:
            max_omega = 3 if not self.fast_mode else 1
        
        # A3 型: a = l(w0) = 6，目标提取 v^{a-1} = v^5 次项
        target_degree = 5
        self._print(f"目标提取 v^{target_degree} 次项系数 (δ 系数)")
        self._print(f"|W₀| = {len(self.W0_elements)}，共 {len(self.d_elements)} 个 d_w 元素")
        
        self._U1_set = []
        total_products = 0
        
        # 遍历所有 (d_u, d_u') 对
        d_keys = list(self.d_elements.keys())
        total_pairs = len(d_keys) ** 2
        self._print(f"需要计算 {total_pairs} 个 C_{{w₀·d_u⁻¹}} · C_{{d_u'·w₀}} 乘积")
        
        start_total = time.time()
        
        for i, d_u_key in enumerate(d_keys):
            d_u = self.d_elements[d_u_key]
            d_u_inv = d_u.inverse()
            
            # 构造 w₀·d_u⁻¹
            w0_du_inv = self.ext(0, self.w0) * d_u_inv
            
            for j, d_u_prime_key in enumerate(d_keys):
                d_u_prime = self.d_elements[d_u_prime_key]
                
                # 构造 d_u'·w₀
                du_prime_w0 = d_u_prime * self.ext(0, self.w0)
                
                # 计算乘积
                start = time.time()
                omega_deg, result = self.compute_extended_product(w0_du_inv, du_prime_w0)
                elapsed = time.time() - start
                total_products += 1
                
                # 构造左右描述
                left_desc = f"w₀·d_{{{d_u_key}}}⁻¹"
                right_desc = f"d_{{{d_u_prime_key}}}·w₀"
                
                # 提取 δ 系数（不打印详细乘积结果，只收集 U₁）
                extracted = self._extract_U1_from_product(left_desc, right_desc, omega_deg, result, target_degree)
                
                if extracted:
                    for item in extracted:
                        # item = (left_desc, right_desc, z1_str, omega_deg, delta_coeff, z1_formatted)
                        # 存储为 (d_u_key, d_u_prime_key, z1_str, omega_deg, delta_coeff, d_u_inv_str, d_u_prime_str, z1_formatted)
                        d_u_inv_str = str(d_u_inv)
                        d_u_prime_str = str(d_u_prime)
                        z1_formatted = item[5] if len(item) > 5 else item[2]
                        self._U1_set.append((d_u_key, d_u_prime_key, item[2], item[3], item[4], d_u_inv_str, d_u_prime_str, z1_formatted))
                
                # 进度显示
                if total_products % 100 == 0:
                    self._print(f"  已计算 {total_products}/{total_pairs} 个乘积...")
        
        elapsed_total = time.time() - start_total
        
        # 打印 U₁ 集合
        self._print_header(f"U₁ 集合计算完成")
        self._print(f"共计算 {total_products} 个乘积，耗时 {elapsed_total:.2f} 秒")
        self._print(f"|U₁| = {len(self._U1_set)}")
        
        # 按 d_u, d_u' 分组显示
        self._print(f"\nU₁ 集合元素：")
        for item in self._U1_set:
            # item = (d_u_key, d_u_prime_key, z1_str, omega_deg, delta_coeff, d_u_inv_str, d_u_prime_str, z1_formatted)
            d_u_key, d_u_prime_key, z1_str, omega_deg, delta_coeff, d_u_inv_str, d_u_prime_str = item[:7]
            z1_formatted = item[7] if len(item) > 7 else z1_str
            self._print(f"  (d_{{{d_u_key}}}, d_{{{d_u_prime_key}}}, z₁={z1_formatted}) → δ = {delta_coeff}")
            # 打印展开形式：C_{w₀·d_u⁻¹} = C_{w₀·(d_u⁻¹的值)}
            self._print(f"      C_{{w₀·{d_u_inv_str}}} · C_{{{d_u_prime_str}·w₀}}")
        
        # 打印 z₁ 集合
        z1_set = set()
        for item in self._U1_set:
            z1_formatted = item[7] if len(item) > 7 else item[2]
            z1_set.add(z1_formatted)
        
        self._print(f"\n【z₁ 集合】|z₁| = {len(z1_set)}")
        self._print(f"  z₁ ∈ {{ {', '.join(sorted(z1_set))} }}")
    
    def compute_Cw0_Cd_product(self, d_elem):
        """
        计算 C_{w0} · C_{d·w0}
        
        这是引理3.1.1的核心计算
        
        输入: d_elem 是 d_u' 的扩张群元素
        输出: (omega_degree, {w: coefficient})
        """
        # 构造 d·w0
        d_w0 = d_elem * self.ext(0, self.w0)
        
        # 构造 C_{w0} (在 ω^0 度数)
        w0_elem = self.ext(0, self.w0)
        
        # 计算乘积
        return self.compute_extended_product(w0_elem, d_w0)
    
    # =========================================================
    # 第4步：δ 系数提取
    # =========================================================
    
    def extract_delta_info(self, d_u_inv, d_u_prime, verbose=True):
        """
        提取 δ_{w0·d_u^{-1}, d_u'·w0, z1·w0} 的信息
        
        根据引理3.1.1，计算 C_{w0·d_u^{-1}} · C_{d_u'·w0}
        并分析其展开式中 C_{z1·w0} 项的系数
        
        输入:
        - d_u_inv: d_u^{-1} 的扩张群元素
        - d_u_prime: d_u' 的扩张群元素
        
        返回: {z1: (omega_degree, coefficient)} 其中 z1 ∈ {e, x1, x2, x3}
        """
        # 构造 w0·d_u^{-1}
        w0_du_inv = self.ext(0, self.w0) * d_u_inv
        
        # 构造 d_u'·w0
        du_prime_w0 = d_u_prime * self.ext(0, self.w0)
        
        # 计算乘积
        omega_deg, result = self.compute_extended_product(w0_du_inv, du_prime_w0)
        
        if verbose:
            self._print(f"\n计算 C_{{w0·{d_u_inv.inverse()}^{{-1}}}} · C_{{{d_u_prime}·w0}}")
            self._print(f"  = C_{{{w0_du_inv}}} · C_{{{du_prime_w0}}}")
            self._print(f"  结果在 ω^{omega_deg} 度数:")
            for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
                self._print(f"    ({self.format_coeff(coeff)}) · C_{{{self._elem_str(w)}}}")
        
        # 分析哪些项是 z1·w0 的形式
        delta_info = {}
        
        # 检查 e·w0 = w0
        if self.w0 in result:
            delta_info['e'] = (omega_deg, result[self.w0])
        
        # 检查 x_i·w0
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3)]:
            xi_w0 = xi * self.ext(0, self.w0)
            # xi_w0 的 W 部分
            if xi_w0.w in result:
                # 还要检查 ω 度数是否匹配
                if xi_w0.k == omega_deg:
                    delta_info[f'x{i}'] = (omega_deg, result[xi_w0.w])
        
        return delta_info
    
    # =========================================================
    # 第5步：完整验证引理3.1.1
    # =========================================================
    
    def verify_lemma_3_1_1(self):
        """
        验证引理3.1.1中的所有 C_{w0} · C_{d_u'·w0} 计算
        """
        self._print_header("验证引理 3.1.1")
        
        # 首先验证几个关键的乘积
        
        # 1. C_{w0} · C_{w0} = ([2]^6 - 3[2]^4 + 2[2]^2) C_{w0}
        self._print("【1】验证 C_{w₀} · C_{w₀}")
        result = self.compute_Cw_product(self.w0, self.w0)
        
        # 期望系数: [2]^6 - 3[2]^4 + 2[2]^2
        expected_coeff = self.TWO**6 - 3*self.TWO**4 + 2*self.TWO**2
        
        self._print(f"  结果:")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, 0)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
            if w == self.w0:
                if coeff == expected_coeff:
                    self._print(f"  ✓ 系数正确！= [2]^6 - 3[2]^4 + 2[2]^2")
                else:
                    self._print(f"  ✗ 系数不匹配")
        
        # 2. C_{w0} · C_{0·w0}
        self._print("\n【2】验证 C_{w₀} · C_{0·w₀}")
        s0_w0 = self.s[0] * self.w0
        result = self.compute_Cw_product(self.w0, s0_w0)
        
        self._print(f"  结果:")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, 0)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
        
        # 3. C_{w0} · C_{ω·w0} = ([2]^3 - [2]) C_{x1·w0}
        self._print("\n【3】验证 C_{w₀} · C_{ω·w₀}")
        self._compute_w0_omega_w0_product()
        
        # 4. 验证更多论文中的公式
        self._verify_more_formulas()
    
    def _compute_w0_omega2_product(self):
        """
        计算 C_{w0·ω²} · C_{ω²·0·w0}
        
        这是论文引理3.1.1中的一个具体例子
        
        C_{w0·ω²} = C_{w0} · T_{ω²} (因为 w0·ω² 在扩张群中)
        C_{ω²·0·w0} = T_{ω²} · C_{s0·w0}
        """
        # w0·ω² 表示 (ω², w0) 在扩张群中
        # 注意：论文中的 w0·ω² 实际是 ω²·w0 还是 w0·ω²?
        # 根据群乘法 w·ω² = ω²·ω^{-2}(w)，所以 w0·ω² = ω²·ω^{-2}(w0)
        
        # 方法1: 直接计算 C_{ω²·w0} · C_{ω²·s0·w0}
        w0_omega2 = self.ext(2, self.w0)  # ω²·w0
        
        # ω²·0·w0 = ω²·(s0·w0)
        s0_w0 = self.s[0] * self.w0
        omega2_s0_w0 = self.ext(2, s0_w0)  # ω²·s0·w0
        
        self._print(f"  左因子: C_{{ω²·w₀}}")
        self._print(f"  右因子: C_{{ω²·0·w₀}}")
        
        # 计算乘积
        omega_deg, result = self.compute_extended_product(w0_omega2, omega2_s0_w0)
        
        self._print(f"  结果 (ω^{omega_deg} 度数):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
        
        # 分析结果：检查是否有 x_i·w0 形式的项
        self._print(f"\n  分析结果中的 z·w₀ 项:")
        found_any = False
        
        # 检查 x_i·w0 形式 (需要考虑 omega 度数匹配)
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3)]:
            xi_w0 = xi * self.ext(0, self.w0)
            # xi·w0 的 omega 度数是 xi.k，W 部分是 xi_w0.w
            if xi_w0.k == omega_deg and xi_w0.w in result:
                self._print(f"    C_{{x{i}·w₀}} 项系数: {self.format_coeff(result[xi_w0.w])}")
                found_any = True
        
        # 检查 w0 项
        if omega_deg == 0 and self.w0 in result:
            self._print(f"    C_{{w₀}} 项系数: {self.format_coeff(result[self.w0])}")
            found_any = True
        
        # 检查所有项，尝试识别 z·w0 形式
        if not found_any:
            self._print("    (没有找到 x_i·w₀ 形式的项)")
            self._print("    所有项的 z·w₀ 分解:")
            for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
                z = w * self.w0  # w = z·w0 等价于 z = w·w0 (因为 w0² = e)
                z_str = self._elem_str(z) if z != self.e else "e"
                self._print(f"      {self._elem_str(w)} = {z_str}·w₀ (z 长度 {z.length()})")
    
    def _compute_w0_omega_w0_product(self):
        """
        计算 C_{w0} · C_{ω·w0} = ([2]³ - [2]) C_{x₁·w0}
        """
        omega_w0 = self.ext(1, self.w0)
        omega_deg, result = self.compute_extended_product(self.ext(0, self.w0), omega_w0)
        
        expected_coeff = self.TWO**3 - self.TWO
        x1_w0 = self.x1 * self.ext(0, self.w0)
        
        self._print(f"  结果 (ω^{omega_deg} 度数):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
            if w == x1_w0.w and omega_deg == x1_w0.k:
                if coeff == expected_coeff:
                    self._print(f"  ✓ 系数正确！= [2]^3 - [2]")
                else:
                    self._print(f"  ✗ 系数不匹配，期望: {self.format_coeff(expected_coeff)}")
    
    def _verify_more_formulas(self):
        """验证更多引理3.1.1中的公式"""
        
        # C_{w0} · C_{ω²·w0}
        self._print("\n【4】验证 C_{w₀} · C_{ω²·w₀}")
        omega2_w0 = self.ext(2, self.w0)
        omega_deg, result = self.compute_extended_product(self.ext(0, self.w0), omega2_w0)
        
        # 期望: ([2]^2) C_{x2·w0}
        expected_coeff = self.TWO**2
        x2_w0 = self.x2 * self.ext(0, self.w0)
        
        self._print(f"  结果 (ω^{omega_deg} 度数):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
            if w == x2_w0.w and omega_deg == x2_w0.k:
                if coeff == expected_coeff:
                    self._print(f"  ✓ 系数正确！= [2]^2")
        
        # C_{w0} · C_{ω³·w0}
        self._print("\n【5】验证 C_{w₀} · C_{ω³·w₀}")
        omega3_w0 = self.ext(3, self.w0)
        omega_deg, result = self.compute_extended_product(self.ext(0, self.w0), omega3_w0)
        
        # 期望: ([2]^3 - [2]) C_{x3·w0}
        expected_coeff = self.TWO**3 - self.TWO
        x3_w0 = self.x3 * self.ext(0, self.w0)
        
        self._print(f"  结果 (ω^{omega_deg} 度数):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
            if w == x3_w0.w and omega_deg == x3_w0.k:
                if coeff == expected_coeff:
                    self._print(f"  ✓ 系数正确！= [2]^3 - [2]")
        
        # 验证论文中更多的具体公式
        self._verify_paper_formulas()
    
    def _verify_paper_formulas(self):
        """验证论文中列出的具体公式"""
        
        # 论文中的公式 (3.1) 等
        self._print("\n【6】验证 C_{w₀} · C_{30·w₀}")
        
        # C_{w0} · C_{30·w0} 
        # 论文期望: [2]^2 C_{x3x1·w0} - 2[2]^2 C_{w0}
        s30 = self.s[3] * self.s[0]
        s30_w0 = self.ext(0, s30 * self.w0)
        
        omega_deg, result = self.compute_extended_product(self.ext(0, self.w0), s30_w0)
        
        self._print(f"  C_{{w₀}} · C_{{30·w₀}} (结果 ω^{omega_deg} 度数):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
    
    # =========================================================
    # 第5步：U_1 集合和 δ 系数
    # =========================================================
    
    def compute_U1_set(self):
        """
        计算 U_1 集合
        
        根据引理3.1.1，U_1 包含所有 (d_u, d_u', z_1) 使得
        C_{w0·d_u^{-1}} · C_{d_u'·w0} 的展开式中 C_{z_1·w0} 的系数结构满足条件
        """
        self._print_header("计算 U_1 集合")
        
        U1 = []
        
        # 遍历一些关键的 (d_u, d_u') 对
        key_d_elements = ['e', '1', '2', '3', '12', '21', '23', '32']
        
        for d_u_key in key_d_elements:
            if d_u_key not in self.d_elements:
                continue
            d_u = self.d_elements[d_u_key]
            
            for d_u_prime_key in key_d_elements:
                if d_u_prime_key not in self.d_elements:
                    continue
                d_u_prime = self.d_elements[d_u_prime_key]
                
                # 计算乘积
                d_u_inv = d_u.inverse()
                delta_info = self.extract_delta_info(d_u_inv, d_u_prime, verbose=False)
                
                if delta_info:
                    for z1, (omega_deg, coeff) in delta_info.items():
                        U1.append((d_u_key, d_u_prime_key, z1, omega_deg, coeff))
        
        self._print(f"找到 {len(U1)} 个 (d_u, d_u', z1) 三元组:")
        for d_u, d_u_prime, z1, omega_deg, coeff in U1[:10]:  # 只显示前10个
            self._print(f"  (d_{{{d_u}}}, d_{{{d_u_prime}}}, {z1}): ω^{omega_deg}, 系数 = {self.format_coeff(coeff)}")
        
        if len(U1) > 10:
            self._print(f"  ... 共 {len(U1)} 个")
        
        return U1
    
    def run_full_chain(self, max_omega=None):
        """
        运行完整的计算链
        
        参数:
            max_omega: 最大验证的 ω 度数，None 使用默认值
        """
        self._print_header("运行完整计算链")
        total_start = time.time()
        
        # 验证基本支配权的交换性
        self._print("【验证1】基本支配权的交换性")
        assert self.x1 * self.x2 == self.x2 * self.x1, "x1*x2 ≠ x2*x1"
        assert self.x1 * self.x3 == self.x3 * self.x1, "x1*x3 ≠ x3*x1"
        assert self.x2 * self.x3 == self.x3 * self.x2, "x2*x3 ≠ x3*x2"
        self._print("  ✓ x_i 两两交换")
        
        # 验证 d_w 的构造
        self._print("\n【验证2】d_w 构造示例")
        # d_{s1} = s1 * x1 应该等于 ω·30 (论文结果)
        s1_ext = self.ext(0, self.s[1])
        d_s1_calc = s1_ext * self.x1
        d_s1_expected = self.ext(1, self.s[3] * self.s[0])
        
        self._print(f"  d_{{s1}} = s1 · x1 = {d_s1_calc}")
        self._print(f"  论文期望: ω·30 = {d_s1_expected}")
        assert d_s1_calc == d_s1_expected, "d_s1 计算错误"
        self._print("  ✓ d_s1 验证通过")
        
        # 验证 KL 乘积（同时提取 δ 系数）
        self.verify_kl_products(max_omega=max_omega)
        
        # 打印计算链摘要
        self.print_computation_chain_summary()
        
        total_elapsed = time.time() - total_start
        self._print_header(f"计算链验证完成 (总耗时 {total_elapsed:.2f} 秒)")
    
    def print_computation_chain_summary(self):
        """打印计算链摘要"""
        self._print_header("计算基础链摘要")
        
        self._print("┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第1步: 基本支配权 x_i 表达式 (论文第291页)                      │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print(f"  x₁ = {self.x1}")
        self._print(f"  x₂ = {self.x2}")
        self._print(f"  x₃ = {self.x3}")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第2步: d_w 表达式 (论文第292页公式)                             │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  公式: d_w = w · ∏_{α∈Δ, w(α)∈R⁻} x_α")
        for key in ['e', '1', '2', '3', '12', '21', '123121']:
            if key in self.d_elements:
                self._print(f"  d_{{{key}}} = {self.d_elements[key]}")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第3步: KL 基乘积公式 (引理3.1.1)                                │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  C_{w0}·C_{w0} = ([2]⁶ - 3[2]⁴ + 2[2]²) C_{w0}")
        self._print("  C_{w0}·C_{ω·w0} = ([2]³ - [2]) C_{x₁·w0}")
        self._print("  C_{w0}·C_{ω²·w0} = [2]² C_{x₂·w0}")
        self._print("  C_{w0}·C_{ω³·w0} = ([2]³ - [2]) C_{x₃·w0}")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第4步: δ 系数 → U₁ 集合 (论文第299-300页)                       │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  δ_{w0·d_u⁻¹, d_u'·w0, z₁·w0} 非零当且仅当 (d_u, d_u', z₁) ∈ U₁")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第5步: KL 系数 μ (定理3.2.1)                                    │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  μ(y,w) = Σ m_{x*,x',z₁*} δ_{w0·d_u⁻¹, d_u'·w0, z₁·w0}")


# ==========================================
# 主执行逻辑
# ==========================================

if __name__ == "__main__":
    import sys
    
    print("="*70)
    print("A3型仿射Weyl群 KL系数完整计算基础链")
    print("="*70)
    
    # 检查命令行参数
    fast_mode = '--fast' in sys.argv or '-f' in sys.argv
    max_omega = 1 if fast_mode else 3
    
    # 解析 --max-omega 参数
    for i, arg in enumerate(sys.argv):
        if arg == '--max-omega' and i + 1 < len(sys.argv):
            try:
                max_omega = int(sys.argv[i + 1])
            except ValueError:
                pass
    
    if fast_mode:
        print("\n*** 快速模式: 只验证部分公式 ***\n")
    
    # 创建计算器并运行完整链
    calc = A3KLComputationChain(verbose=True, fast_mode=fast_mode)
    calc.run_full_chain(max_omega=max_omega)
