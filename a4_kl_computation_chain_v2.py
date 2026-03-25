#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A4型仿射Weyl群 KL系数完整计算基础链

基于A3型代码升级，实现A4型 (Ã₄) 仿射Weyl群的KL系数计算

===============================================================================
Ã₄ 型仿射 Weyl 群基本信息
===============================================================================

假设 W 是 Ã₄ 型仿射 Weyl 群, l: W → ℕ 为 W 上的长度函数, "≤" 为上的 Bruhat 序.

【生成元集合】
  S = {s₀, s₁, s₂, s₃, s₄}

【Coxeter 关系】
  • Braid 关系: (s₀s₁)³ = (s₁s₂)³ = (s₂s₃)³ = (s₃s₄)³ = (s₄s₀)³ = 1
  • 平方关系: s₀² = s₁² = s₂² = s₃² = s₄² = 1
  • 交换关系: s₀s₂ = s₂s₀, s₀s₃ = s₃s₀, s₁s₃ = s₃s₁, s₁s₄ = s₄s₁, s₂s₄ = s₄s₂

【有限 Weyl 群 W₀】
  W₀ = ⟨s₁, s₂, s₃, s₄⟩ ≅ S₅ (对称群)
  |W₀| = 5! = 120 个元素
  最长元 w₀ = s₁s₂s₁s₃s₂s₁s₄s₃s₂s₁, l(w₀) = 10

【权格与根格】
  • 权格: Λ = ℤx₁ + ℤx₂ + ℤx₃ + ℤx₄
  • 根格: Λᵣ = ℤα₁ + ℤα₂ + ℤα₃ + ℤα₄
  • 扩张仿射 Weyl 群: W̃ = W₀ ⋊ Λ, 满足 W = W₀ ⋊ Λᵣ, W̃ = W₀ ⋊ Λ

【循环子群 Ω】
  存在循环子群 Ω, 使得 W̃ = Ω ⋊ W
  Ω = {e, ω, ω², ω³, ω⁴}, |Ω| = 5, ω⁵ = e

【ω 的作用规则】 (Dynkin 图旋转自同构: 0 → 1 → 2 → 3 → 4 → 0)
  1) s₀ω = ωs₁, s₁ω = ωs₂, s₂ω = ωs₃, s₃ω = ωs₄, s₄ω = ωs₀
  2) s₀ω² = ω²s₂, s₁ω² = ω²s₃, s₂ω² = ω²s₄, s₃ω² = ω²s₀, s₄ω² = ω²s₁
  3) s₀ω³ = ω³s₃, s₁ω³ = ω³s₄, s₂ω³ = ω³s₀, s₃ω³ = ω³s₁, s₄ω³ = ω³s₂
  4) s₀ω⁴ = ω⁴s₄, s₁ω⁴ = ω⁴s₀, s₂ω⁴ = ω⁴s₁, s₃ω⁴ = ω⁴s₂, s₄ω⁴ = ω⁴s₃

【简单根与基本支配权】
  设 s₁, s₂, s₃, s₄ 对应的根分别为 α₁, α₂, α₃, α₄
  
  4 个基本支配权为 (通过 ⟨xᵢ, αⱼ⟩ = δᵢⱼ 求得, 即 Cartan 矩阵的逆):
  • x₁ = ⁴⁄₅α₁ + ³⁄₅α₂ + ²⁄₅α₃ + ¹⁄₅α₄    (在群中表达: x₁ = ω·s₂s₃s₄s₀)
  • x₂ = ³⁄₅α₁ + ⁶⁄₅α₂ + ⁴⁄₅α₃ + ²⁄₅α₄    (在群中表达: x₂ = ω²·s₄s₀s₁s₃s₄s₀)
  • x₃ = ²⁄₅α₁ + ⁴⁄₅α₂ + ⁶⁄₅α₃ + ³⁄₅α₄    (在群中表达: x₃ = ω³·s₁s₂s₀s₁s₄s₀)
  • x₄ = ¹⁄₅α₁ + ²⁄₅α₂ + ³⁄₅α₃ + ⁴⁄₅α₄    (在群中表达: x₄ = ω⁴·s₃s₂s₁s₀)

计算基础链：
    正确的 xᵢ 表达式 → 正确的 dw 表达式 → 引理3.1.1中的 Cw 乘积公式 
                     → δ 系数信息 → 最终 KL 系数 μ
"""

from sage.all import *
import time

class A4KLComputationChain:
    """
    A4型仿射Weyl群 KL系数完整计算链
    
    实现从基本支配权到最终 KL 系数的完整计算流程
    """
    
    def __init__(self, verbose=True, fast_mode=False):
        """
        初始化 A4 型仿射 Weyl 群 KL 系数计算链
        
        参数:
            verbose: 是否打印详细信息
            fast_mode: 快速模式，跳过耗时的验证步骤
        """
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
        
        self._print_header("Ã₄ 型仿射 Weyl 群基本信息")
        self._print_a4_info()
        
        self._print_header("A4型仿射Weyl群 KL系数计算链初始化")
        
        start_time = time.time()
        
        # =========================================================
        # 第0步：初始化 Coxeter 群
        # =========================================================
        self._setup_coxeter_group()
        
        # =========================================================
        # 第1步：定义基本支配权 x_1, x_2, x_3, x_4
        # =========================================================
        self._setup_fundamental_weights()
        
        # =========================================================
        # 初始化 Hecke 代数
        # =========================================================
        self._setup_hecke_algebra()
        
        # =========================================================
        # 第2步：延迟构造 d_w（只存储信息，需要时再计算）
        # =========================================================
        self._setup_d_w_info()
        
        elapsed = time.time() - start_time
        self._print(f"初始化完成！(耗时 {elapsed:.2f} 秒)")
    
    def _print(self, msg):
        if self.verbose:
            print(msg)
    
    def _print_header(self, title):
        if self.verbose:
            print(f"\n{'='*70}")
            print(title)
            print(f"{'='*70}\n")
    
    def _print_a4_info(self):
        """打印 A4 型仿射 Weyl 群的基本信息"""
        info = """
假设 W 是 Ã₄ 型仿射 Weyl 群, l: W → ℕ 为 W 上的长度函数, "≤" 为上的 Bruhat 序.

【生成元集合】
  S = {s₀, s₁, s₂, s₃, s₄}

【Coxeter 关系】
  • Braid 关系: (s₀s₁)³ = (s₁s₂)³ = (s₂s₃)³ = (s₃s₄)³ = (s₄s₀)³ = 1
  • 平方关系: s₀² = s₁² = s₂² = s₃² = s₄² = 1
  • 交换关系: s₀s₂ = s₂s₀, s₀s₃ = s₃s₀, s₁s₃ = s₃s₁, s₁s₄ = s₄s₁, s₂s₄ = s₄s₂

【有限 Weyl 群 W₀】
  W₀ = ⟨s₁, s₂, s₃, s₄⟩ ≅ S₅ (对称群)
  |W₀| = 5! = 120 个元素
  最长元 w₀ = s₁s₂s₁s₃s₂s₁s₄s₃s₂s₁, l(w₀) = 10

【权格与根格】
  • 权格: Λ = ℤx₁ + ℤx₂ + ℤx₃ + ℤx₄
  • 根格: Λᵣ = ℤα₁ + ℤα₂ + ℤα₃ + ℤα₄
  • 扩张仿射 Weyl 群: W̃ = W₀ ⋊ Λ, 满足 W = W₀ ⋊ Λᵣ, W̃ = W₀ ⋊ Λ

【循环子群 Ω】
  存在循环子群 Ω, 使得 W̃ = Ω ⋊ W
  Ω = {e, ω, ω², ω³, ω⁴}, |Ω| = 5, ω⁵ = e

【ω 的作用规则】 (Dynkin 图旋转自同构: 0 → 1 → 2 → 3 → 4 → 0)
  1) s₀ω = ωs₁, s₁ω = ωs₂, s₂ω = ωs₃, s₃ω = ωs₄, s₄ω = ωs₀
  2) s₀ω² = ω²s₂, s₁ω² = ω²s₃, s₂ω² = ω²s₄, s₃ω² = ω²s₀, s₄ω² = ω²s₁
  3) s₀ω³ = ω³s₃, s₁ω³ = ω³s₄, s₂ω³ = ω³s₀, s₃ω³ = ω³s₁, s₄ω³ = ω³s₂
  4) s₀ω⁴ = ω⁴s₄, s₁ω⁴ = ω⁴s₀, s₂ω⁴ = ω⁴s₁, s₃ω⁴ = ω⁴s₂, s₄ω⁴ = ω⁴s₃

【简单根与基本支配权】
  设 s₁, s₂, s₃, s₄ 对应的根分别为 α₁, α₂, α₃, α₄
  
  4 个基本支配权为 (通过 ⟨xᵢ, αⱼ⟩ = δᵢⱼ 求得, 即 Cartan 矩阵的逆):
  • x₁ = ⁴⁄₅α₁ + ³⁄₅α₂ + ²⁄₅α₃ + ¹⁄₅α₄    (在群中表达: x₁ = ω·s₂s₃s₄s₀)
  • x₂ = ³⁄₅α₁ + ⁶⁄₅α₂ + ⁴⁄₅α₃ + ²⁄₅α₄    (在群中表达: x₂ = ω²·s₄s₀s₁s₃s₄s₀)
  • x₃ = ²⁄₅α₁ + ⁴⁄₅α₂ + ⁶⁄₅α₃ + ³⁄₅α₄    (在群中表达: x₃ = ω³·s₁s₂s₀s₁s₄s₀)
  • x₄ = ¹⁄₅α₁ + ²⁄₅α₂ + ³⁄₅α₃ + ⁴⁄₅α₄    (在群中表达: x₄ = ω⁴·s₃s₂s₁s₀)
"""
        self._print(info)
    
    # =========================================================
    # 第0步：Coxeter 群初始化
    # =========================================================
    
    def _setup_coxeter_group(self):
        """初始化 Ã₄ Coxeter 群 (5-环 Dynkin 图)"""
        n = 5  # A4 型有 5 个生成元
        M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
        # 5-环: 0-1-2-3-4-0
        edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
        for (i, j) in edges:
            M[i][j] = 3
            M[j][i] = 3
        matrix_M = Matrix(ZZ, M)
        self.W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
        
        # 仅保留一个兼容群对象，v2 不调用 Sage KL 多项式 API
        self.W_kl = CoxeterGroup(matrix_M, index_set=list(range(n)))

        from sage.rings.polynomial.laurent_polynomial_ring import LaurentPolynomialRing
        P_kl = LaurentPolynomialRing(QQ, 'q')
        q_kl = P_kl.gen()
        self.KL_poly = None
        self.q_kl = q_kl
        
        self.n = n  # 记录阶数
        self.s = {i: self.W.simple_reflection(i) for i in range(n)}
        self.e = self.W.one()
        
        # 有限 Weyl 群 W_0 = <s_1, s_2, s_3, s_4> 的最长元
        # w₀ = s₁s₂s₁s₃s₂s₁s₄s₃s₂s₁ (长度 10)
        self.w0 = (self.s[1] * self.s[2] * self.s[1] * self.s[3] * self.s[2] * 
                   self.s[1] * self.s[4] * self.s[3] * self.s[2] * self.s[1])
        
        # 有限 Weyl 群 W_0 的所有元素
        self.W0_elements = self._generate_W0_elements()
        
        self._print(f"✓ Coxeter 群初始化完成")
        self._print(f"  w₀ = {self._elem_str(self.w0)} (长度 {self.w0.length()})")
        self._print(f"  |W₀| = {len(self.W0_elements)}")
    
    def _generate_W0_elements(self):
        """生成有限 Weyl 群 W_0 = <s_1, s_2, s_3, s_4> 的所有元素"""
        elements = {self.e}
        queue = [self.e]
        
        while queue:
            w = queue.pop(0)
            for i in [1, 2, 3, 4]:  # 只用 s_1, s_2, s_3, s_4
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
        
        根据图片定义: s_iω = ωs_{i+1 mod 5}
        这意味着: ω^{-1} · s_i · ω = s_{i+1}
        所以: ω(s_i) = s_{i-1 mod 5} (逆时针旋转，与 A3 型相同)
        因此 ω^k(s_i) = s_{i-k mod 5}
        """
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i - k) % self.n for i in word]
        return self.W.from_reduced_word(new_word)
    
    def omega_inv_action(self, w, k):
        """
        计算 ω^{-k}(w)
        ω^{-k}(s_i) = s_{i+k mod 5}
        """
        if w == self.e:
            return w
        word = list(w.reduced_word())
        new_word = [(i + k) % self.n for i in word]
        return self.W.from_reduced_word(new_word)
    
    class ExtendedElement:
        """
        扩张仿射 Weyl 群 W̃ 中的元素
        表示为 ω^k · w，其中 k ∈ {0,1,2,3,4}，w ∈ W
        """
        def __init__(self, parent, k, w):
            self.parent = parent
            self.k = k % 5  # ω 是 5 阶的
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
            new_k = (self.k + other.k) % 5
            shifted_u = self.parent.omega_inv_action(self.w, other.k)
            new_w = shifted_u * other.w
            return self.parent.ExtendedElement(self.parent, new_k, new_w)
        
        def __eq__(self, other):
            return self.k == other.k and self.w == other.w
        
        def __hash__(self):
            return hash((self.k, tuple(self.w.reduced_word())))
        
        def inverse(self):
            """
            计算逆元: (ω^k · w)^{-1} = ω^{-k} · ω^k(w^{-1})
            """
            w_inv = self.w.inverse()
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
        定义基本支配权 x_1, x_2, x_3, x_4
        
        根据图片:
        • x₁ = ω · s₂s₃s₄s₀
        • x₂ = ω² · s₄s₀s₁s₃s₄s₀
        • x₃ = ω³ · s₁s₂s₀s₁s₄s₀
        • x₄ = ω⁴ · s₃s₂s₁s₀
        """
        s = self.s
        
        self.x1 = self.ext(1, s[2] * s[3] * s[4] * s[0])
        self.x2 = self.ext(2, s[4] * s[0] * s[1] * s[3] * s[4] * s[0])
        self.x3 = self.ext(3, s[1] * s[2] * s[0] * s[1] * s[4] * s[0])
        self.x4 = self.ext(4, s[3] * s[2] * s[1] * s[0])
        
        # 存储为字典便于查询
        self.fund_weights = {
            1: self.x1,  # α_1 对应 x_1
            2: self.x2,  # α_2 对应 x_2
            3: self.x3,  # α_3 对应 x_3
            4: self.x4   # α_4 对应 x_4
        }
        
        self._print(f"✓ 基本支配权定义完成")
        self._print(f"  x₁ = {self.x1}")
        self._print(f"  x₂ = {self.x2}")
        self._print(f"  x₃ = {self.x3}")
        self._print(f"  x₄ = {self.x4}")
    
    # =========================================================
    # 第2步：d_w 的构造
    # =========================================================
    
    def _setup_d_w_info(self):
        """
        准备 d_w 的构造信息（延迟计算）
        
        论文公式: d_w = w · ∏_{α ∈ Δ, w(α) ∈ R⁻} x_α
        
        其中 w(α_i) ∈ R⁻ 等价于 l(w·s_i) < l(w)，即 i 在 w 的**右下降集**中
        
        注意：原代码错误地使用了左下降集 l(s_i·w) < l(w)
        正确的应该是右下降集 l(w·s_i) < l(w)
        """
        self._d_descents = {}  # 存储每个 w 的右下降集
        self._d_cache = {}     # 缓存计算过的 d_w
        
        for w in self.W0_elements:
            # 计算 w 的右下降集 (哪些 i 使得 w(α_i) ∈ R⁻)
            # w(α_i) ∈ R⁻ 等价于 l(w·s_i) < l(w)
            right_descents = []
            for i in [1, 2, 3, 4]:
                w_si = w * self.s[i]  # 修正：使用右乘
                if w_si.length() < w.length():
                    right_descents.append(i)
            self._d_descents[self._elem_str(w)] = tuple(sorted(right_descents))
        
        self._print(f"\n✓ d_w 构造信息准备完成 (延迟计算模式)")
        self._print(f"  共 {len(self._d_descents)} 个 d_w 元素")
        
        # 显示部分示例
        if self.verbose:
            count = 0
            for w_str, descents in list(self._d_descents.items())[:5]:
                desc_str = ','.join(map(str, descents)) if descents else '∅'
                self._print(f"  d_{{{w_str}}}: 右下降集 = {{{desc_str}}}")
    
    def _compute_d_w(self, w):
        """
        计算 d_w（带缓存）
        
        公式: d_w = w · ∏_{i ∈ R(w)} x_i
        
        其中 R(w) 是 w 的右下降集，即 {i : l(w·s_i) < l(w)}
        """
        w_str = self._elem_str(w) if not isinstance(w, str) else w
        
        if w_str in self._d_cache:
            return self._d_cache[w_str]
        
        # 获取对应的群元素
        if isinstance(w, str):
            if w_str == 'e':
                w_elem = self.e
            else:
                w_elem = self.W.from_reduced_word([int(c) for c in w_str])
        else:
            w_elem = w
        
        descents = self._d_descents.get(w_str, ())
        
        # d_w = w · ∏_{i ∈ descents} x_i
        d_w = self.ext(0, w_elem)
        for i in descents:
            d_w = d_w * self.fund_weights[i]
        
        self._d_cache[w_str] = d_w
        return d_w
    
    def get_d(self, w):
        """获取 d_w，w 可以是群元素或字符串（延迟计算）"""
        return self._compute_d_w(w)
    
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
        """
        if coeff == 0:
            return "0"
        
        TWO = self.TWO
        two_powers = {0: self.R(1)}
        for k in range(1, 15):
            two_powers[k] = TWO ** k
        
        result_terms = []
        remaining = coeff
        
        for power in range(14, -1, -1):
            if remaining == 0:
                break
            
            two_p = two_powers[power]
            for c in range(-20, 21):
                if c == 0:
                    continue
                test = remaining - c * two_p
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
            return str(coeff)
        
        if not result_terms:
            return "0"
        
        result = result_terms[0]
        for term in result_terms[1:]:
            if term.startswith('-'):
                result += " " + term
            else:
                result += " +" + term
        
        return result
    
    def _is_lower_degree_two_poly(self, poly, max_power):
        """检查多项式是否可以用 [2]^k (k < max_power) 的线性组合表示"""
        if poly == 0:
            return True
        try:
            d = poly.dict()
            max_deg = max(abs(k) for k in d.keys()) if d else 0
            return max_deg < max_power
        except:
            return False
    
    def format_element_as_zw0(self, w, omega_deg=0):
        """
        将元素格式化为 z·w0 形式（如果可能）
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
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
            xi_w0 = xi * self.ext(0, self.w0)
            if w == xi_w0.w and omega_deg == xi_w0.k:
                return f"x{i}·w₀"
        
        # 检查是否是 translation·w0 形式
        z = w * self.w0  # z = w · w0
        z_len = z.length()
        
        if z_len <= 5:  # 只对短元素尝试
            z_str = self._elem_str(z) if z != self.e else "e"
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
    
    def _get_Cp(self, w):
        """获取 Cp(w)，带缓存"""
        w_key = tuple(w.reduced_word())
        if w_key not in self._cp_cache:
            self._cp_cache[w_key] = self.Cp(w)
        return self._cp_cache[w_key]
    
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

    def _lemma_212_5_step(self, y, w):
        """
        引理 2.1.2(5): 如果存在 s 使得 sw < w 且 sy > y，则 μ(y,w) = 0
        返回 (sy, s_idx) 如果存在这样的 s，否则 (None, None)
        """
        if y == w:
            return None, None
        for i in self._left_descents(w):
            sy = self.s[i] * y
            if sy.length() > y.length():
                return sy, i
        return None, None
    
    def _get_mu_fast(self, y, w):
        """
        快速计算 μ(y, w)，带缓存
        使用引理 2.1.2 全部5个条件 以及 KL 多项式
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
        
        poly = self._compute_P_recursive_dict(y, w)
        target_deg = (dy - 1) // 2
        mu = int(poly.get(target_deg, 0))
        
        self._mu_cache[key] = mu
        return mu

    def _poly_add_dict(self, a, b):
        out = dict(a)
        for deg, coef in b.items():
            out[deg] = out.get(deg, 0) + coef
            if out[deg] == 0:
                del out[deg]
        return out

    def _poly_sub_dict(self, a, b):
        out = dict(a)
        for deg, coef in b.items():
            out[deg] = out.get(deg, 0) - coef
            if out[deg] == 0:
                del out[deg]
        return out

    def _poly_shift_dict(self, a, shift):
        if not a:
            return {}
        return {int(deg) + int(shift): int(coef) for deg, coef in a.items() if coef != 0}

    def _poly_scale_dict(self, a, scale):
        if scale == 0:
            return {}
        out = {}
        for deg, coef in a.items():
            val = int(coef) * int(scale)
            if val != 0:
                out[int(deg)] = val
        return out

    def _compute_P_recursive_dict(self, y, w):
        if not y.bruhat_le(w):
            return {}
        if y == w:
            return {0: 1}

        key = (tuple(y.reduced_word()), tuple(w.reduced_word()))
        if key in self._P_cache:
            return self._P_cache[key]

        left_desc = list(w.descents(side='left'))
        if not left_desc:
            self._P_cache[key] = {}
            return {}

        s_idx = left_desc[0]
        s = self.s[s_idx]
        sw = s * w
        sy = s * y
        c = 1 if sy.length() < y.length() else 0

        p1 = self._compute_P_recursive_dict(sy, sw)
        p2 = self._compute_P_recursive_dict(y, sw)
        acc = self._poly_add_dict(
            self._poly_shift_dict(p1, 1 - c),
            self._poly_shift_dict(p2, c),
        )

        interval = self._bruhat_interval_leq(sw)
        lw = w.length()
        for z in interval:
            if z == sw:
                continue
            if not y.bruhat_le(z):
                continue
            if not z.has_descent(s_idx, side='left'):
                continue
            mu_z = self._get_mu_fast(z, sw)
            if mu_z == 0:
                continue
            shift = lw - z.length()
            if shift % 2 != 0:
                continue
            shift //= 2
            pyz = self._compute_P_recursive_dict(y, z)
            term = self._poly_shift_dict(self._poly_scale_dict(pyz, mu_z), shift)
            acc = self._poly_sub_dict(acc, term)

        self._P_cache[key] = acc
        return acc
    
    def _get_mu(self, y, w):
        """获取 μ(y, w) 系数（兼容旧接口）"""
        return self._get_mu_fast(y, w)
    
    def _reduced_subword_elements(self, w_word):
        """
        枚举 w_word 的所有 reduced 子词对应的群元素
        返回 {elem: (positions, subword)}
        """
        import itertools
        n = len(w_word)
        out = {}
        for k in range(n + 1):
            for comb in itertools.combinations(range(n), k):
                subw = [w_word[i] for i in comb]
                y = self.W.from_reduced_word(subw)
                if y.length() != k:
                    continue
                if y not in out or comb < out[y][0]:
                    out[y] = (comb, subw)
        return out
    
    def _candidates_from_subwords(self, s_idx, w, w_word):
        """
        引理 2.1.3 的候选集: y < w, sy < y, dy 为奇数
        使用 Bruhat 区间 + SageMath内置下降集
        引理 2.1.2 全部5条件过滤
        返回: (candidates, local_words)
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
            # 检查 sy < y (即 s_idx ∈ D_L(y))
            if not y.has_descent(s_idx, side='left'):
                continue
            if dy > 1:
                # 引理 2.1.2(5): D_L(w) ⊆ D_L(y) 且 D_R(w) ⊆ D_R(y)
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
        
        返回: {elem: coefficient}
        """
        s = self.s[s_idx]
        sw = s * w
        
        # 下降情况
        if sw.length() < w.length():
            return {w: self.TWO}
        
        # 上升情况: C_s · C_w = C_{sw} + Σ μ(y,w) C_y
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
        
        # 清理零系数
        return {k: c for k, c in out.items() if c != 0}
    
    def _decompose_once(self, u, preferred_word=None):
        """
        Phase A: 分解 C_u = C_s · C_r - Σ μ(y,r) C_y
        
        返回分解信息字典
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
        
        # 计算 C_s · C_r
        prod = self.Cs_times_Cw_lemma213(s_idx, r, w_word=r_word)
        
        # 分解: C_u = C_s · C_r - Σ (coeff != 1 for u) terms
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
    
    def _candidates_from_subwords_right(self, s_idx, w, w_word):
        """
        右乘版候选集: y < w, ys < y, l(w)-l(y) 为奇数
        使用 Bruhat 区间 + SageMath内置下降集
        引理 2.1.2 全部5条件过滤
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
            # 检查 ys < y (即 s_idx ∈ D_R(y))
            if not y.has_descent(s_idx, side='right'):
                continue
            if dy > 1:
                # 引理 2.1.2(5): D_L(w) ⊆ D_L(y) 且 D_R(w) ⊆ D_R(y)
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
        
        # 选择分解方向: 分解较短的那个因子
        if u.length() <= v.length():
            # 从左侧分解 u: C_u = C_s · C_r - lower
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
            # 从右侧分解 v: C_v = C_{r'} · C_t - lower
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
    
    def C_product_using_tree(self, u, v):
        """
        Phase B: 使用分解树计算 C_u · C_v
        
        核心思想:
        1. 只分解左因子 u
        2. 使用递归: C_u · C_v = (C_s · C_r - Σ lower) · C_v
                              = C_s · (C_r · C_v) - Σ lower · C_v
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
    
    def compute_Cs_Cw(self, s_idx, w):
        """兼容旧接口"""
        return self.Cs_times_Cw_lemma213(s_idx, w)
    
    def _get_bruhat_interval(self, u, w):
        """获取 Bruhat 区间 [u, w] 中的元素（带缓存）"""
        if u == self.e:
            return self._bruhat_interval_leq(w)
        key = (tuple(u.reduced_word()), tuple(w.reduced_word()))
        if key not in self._interval_cache:
            interval = list(self.W.bruhat_interval(u, w))
            self._interval_cache[key] = interval
        return self._interval_cache[key]
    
    def compute_Cw_product_recursive(self, w1, w2):
        """使用 Phase A/B 方法计算 C_{w1} · C_{w2}"""
        return self.C_product_using_tree(w1, w2)
    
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
        
        关键公式:
        C_{ω^{k1}·w1} · C_{ω^{k2}·w2} = T_ω^{k1+k2} · (C_{ω^{-k2}(w1)} · C_{w2})
        """
        k1, w1 = elem1.k, elem1.w
        k2, w2 = elem2.k, elem2.w
        
        # 对 w1 应用 ω^{-k2}
        w1_shifted = self.omega_inv_action(w1, k2)
        
        # 计算 W 中的 KL 乘积
        result_dict = self.compute_Cw_product(w1_shifted, w2)
        
        # 结果在 ω^{k1+k2} 度数
        total_k = (k1 + k2) % 5
        
        return total_k, result_dict
    
    # =========================================================
    # 验证和测试
    # =========================================================
    
    def verify_fundamental_weights(self):
        """验证基本支配权的交换性"""
        self._print_header("验证基本支配权的交换性")
        
        pairs = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
        all_pass = True
        
        for i, j in pairs:
            xi = self.fund_weights[i]
            xj = self.fund_weights[j]
            if xi * xj == xj * xi:
                self._print(f"  ✓ x{i} · x{j} = x{j} · x{i}")
            else:
                self._print(f"  ✗ x{i} · x{j} ≠ x{j} · x{i}")
                all_pass = False
        
        if all_pass:
            self._print("\n  ✓ 所有基本支配权两两交换")
        
        return all_pass
    
    def _process_product_and_extract_delta(self, idx, left_desc, right_desc, omega_deg, result, elapsed, target_degree):
        """
        统一处理乘积结果：打印并提取 δ 系数
        
        参数:
            idx: 示例编号
            left_desc: 左因子描述
            right_desc: 右因子描述
            omega_deg: ω 度数
            result: 乘积结果字典
            elapsed: 计算耗时
            target_degree: 目标提取的次数
        
        返回:
            提取的 δ 项列表
        """
        # 打印乘积结果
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
                omega_prefix = f"ω^{item[3]}·" if item[3] > 0 else ""
                self._print(f"    δ({left_desc}, {right_desc}, {omega_prefix}z₁={item[2]}·w₀) = {item[4]}")
        
        return extracted
    
    def verify_kl_products(self, max_omega=None):
        """
        验证 KL 基乘积，同时提取 δ 系数（v^9 项）
        
        计算所有 C_{w₀·d_u⁻¹} · C_{d_u'·w₀} 的乘积并提取 U₁ 集合
        """
        self._print_header("验证 KL 基乘积 & 提取 δ 系数 (完整 d_u 版本)")
        
        if max_omega is None:
            max_omega = 4 if not self.fast_mode else 1
        
        # A4 型: a = l(w0) = 10，目标提取 v^{a-1} = v^9 次项
        target_degree = 9
        self._print(f"目标提取 v^{target_degree} 次项系数 (δ 系数)")
        
        # 获取所有 W₀ 元素的字符串键
        all_w_strs = [self._elem_str(w) for w in self.W0_elements]
        self._print(f"|W₀| = {len(self.W0_elements)}，共 {len(all_w_strs)} 个 d_w 元素")
        
        self._U1_set = []
        total_products = 0
        
        # 遍历所有 (d_u, d_u') 对
        total_pairs = len(all_w_strs) ** 2
        self._print(f"需要计算 {total_pairs} 个 C_{{w₀·d_u⁻¹}} · C_{{d_u'·w₀}} 乘积")
        
        start_total = time.time()
        
        for i, d_u_key in enumerate(all_w_strs):
            d_u = self.get_d(d_u_key)
            d_u_inv = d_u.inverse()
            
            # 构造 w₀·d_u⁻¹
            w0_du_inv = self.ext(0, self.w0) * d_u_inv
            
            for j, d_u_prime_key in enumerate(all_w_strs):
                d_u_prime = self.get_d(d_u_prime_key)
                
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
                if total_products % 1000 == 0:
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

    def verify_kl_products_full(self, max_w0_elements=None):
        """
        完整验证 KL 基乘积 - 遍历所有 (d_u, d_u') 对
        
        警告: A4 型 |W₀| = 120，完整遍历需要 14400 个乘积，非常耗时
        
        参数:
            max_w0_elements: 限制处理的 W₀ 元素数量，None 表示全部
        """
        self._print_header("验证 KL 基乘积 & 提取 δ 系数 (完整 d_u 版本)")
        
        # A4 型: a = l(w0) = 10，目标提取 v^{a-1} = v^9 次项
        target_degree = 9
        self._print(f"目标提取 v^{target_degree} 次项系数 (δ 系数)")
        
        # 获取所有 d_w 元素
        all_w_strs = [self._elem_str(w) for w in self.W0_elements]
        if max_w0_elements is not None:
            all_w_strs = all_w_strs[:max_w0_elements]
        
        self._print(f"|W₀| = {len(self.W0_elements)}，处理 {len(all_w_strs)} 个 d_w 元素")
        
        self._U1_set = []
        total_products = 0
        total_pairs = len(all_w_strs) ** 2
        self._print(f"需要计算 {total_pairs} 个 C_{{w₀·d_u⁻¹}} · C_{{d_u'·w₀}} 乘积")
        
        start_total = time.time()
        
        for i, d_u_key in enumerate(all_w_strs):
            d_u = self.get_d(d_u_key)
            d_u_inv = d_u.inverse()
            
            # 构造 w₀·d_u⁻¹
            w0_du_inv = self.ext(0, self.w0) * d_u_inv
            
            for j, d_u_prime_key in enumerate(all_w_strs):
                d_u_prime = self.get_d(d_u_prime_key)
                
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
                
                # 提取 δ 系数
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
                if total_products % 500 == 0:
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

    def run_full_chain(self, max_omega=None):
        """
        运行完整的计算链
        
        参数:
            max_omega: 最大验证的 ω 度数，None 使用默认值
        """
        self._print_header("运行完整计算链")
        total_start = time.time()
        
        # 验证基本支配权的交换性
        self.verify_fundamental_weights()
        
        # 验证 d_w 的构造
        self._print("\n【验证】d_w 构造示例")
        # d_{s1} = s1 * x1
        s1_ext = self.ext(0, self.s[1])
        d_s1_calc = s1_ext * self.x1
        self._print(f"  d_{{s1}} = s1 · x1 = {d_s1_calc}")
        
        # 计算一个 d_w 示例
        d_1 = self.get_d('1')
        self._print(f"  d_{{1}} = {d_1}")
        
        # 验证 KL 乘积（同时提取 δ 系数）
        self.verify_kl_products(max_omega=max_omega)
        
        # 打印计算链摘要
        self.print_computation_chain_summary()
        
        total_elapsed = time.time() - total_start
        self._print_header(f"计算链验证完成 (总耗时 {total_elapsed:.2f} 秒)")
    
    def print_computation_chain_summary(self):
        """打印计算链摘要"""
        self._print_header("A4型计算基础链摘要")
        
        self._print("┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第1步: 基本支配权 xᵢ 表达式                                     │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print(f"  x₁ = {self.x1}")
        self._print(f"  x₂ = {self.x2}")
        self._print(f"  x₃ = {self.x3}")
        self._print(f"  x₄ = {self.x4}")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第2步: dw 表达式                                                │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  公式: d_w = w · ∏_{α∈Δ, w(α)∈R⁻} x_α")
        for key in ['e', '1', '2', '3', '4', '12', '21', '23', '32', '34', '43']:
            if key in self._d_descents:
                d_elem = self.get_d(key)
                self._print(f"  d_{{{key}}} = {d_elem}")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第3步: KL 基乘积公式                                            │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  C_{w0}·C_{ω^k·w0} 对于 k = 0, 1, 2, 3, 4")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第4步: δ 系数 → U₁ 集合                                         │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  δ_{w0·d_u⁻¹, d_u'·w0, z₁·w0} 非零当且仅当 (d_u, d_u', z₁) ∈ U₁")
        
        self._print("\n┌─────────────────────────────────────────────────────────────────┐")
        self._print("│ 第5步: KL 系数 μ                                                │")
        self._print("└─────────────────────────────────────────────────────────────────┘")
        self._print("  μ(y,w) = Σ m_{x*,x',z₁*} δ_{w0·d_u⁻¹, d_u'·w0, z₁·w0}")
    
    # =========================================================
    # 第4步：δ 系数提取 → U₁ 集合计算
    # =========================================================
    
    def _extract_coefficient(self, poly, degree):
        """
        从 Laurent 多项式中提取指定次数的系数
        
        参数:
            poly: Laurent 多项式（变量为 v）
            degree: 要提取的次数
        
        返回:
            该次数的系数（整数或有理数）
        """
        if poly == 0:
            return 0
        try:
            d = poly.dict()
            return d.get(degree, 0)
        except:
            return 0
    
    def _extract_U1_from_product(self, left_desc, right_desc, omega_deg, result_dict, target_degree=9):
        """
        从单个 KL 乘积结果中提取 U₁ 信息
        
        参数:
            left_desc: 左因子描述（字符串）
            right_desc: 右因子描述（字符串）
            omega_deg: 结果的 ω 度数
            result_dict: 乘积结果 {w: coefficient}
            target_degree: 目标次数（默认 v^9）
        
        返回:
            提取的 (left_desc, right_desc, z1_str, omega_deg, coeff, z1_formatted) 列表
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
        
        z1 ∈ {0, x₁, x₂, x₃, x₄} 其中 x₁, x₂, x₃, x₄ 是四个基本权
        
        返回格式化字符串，如 "0", "x₁", "x₂", "x₃", "x₄" 或原始形式
        """
        # z1 是 W 中的元素，需要结合 omega_deg 来判断
        # 完整的扩张群元素是 ω^{omega_deg} · z1
        
        z1_ext = self.ext(omega_deg, z1)
        
        # 检查是否是单位元 (0)
        if z1 == self.e and omega_deg == 0:
            return "0"
        
        # 检查是否是 x₁, x₂, x₃, x₄
        if z1_ext == self.x1:
            return "x₁"
        if z1_ext == self.x2:
            return "x₂"
        if z1_ext == self.x3:
            return "x₃"
        if z1_ext == self.x4:
            return "x₄"
        
        # 尝试检查是否是基本权的乘积组合
        # x_i · x_j 等
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
            for j, xj in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
                if z1_ext == xi * xj:
                    return f"x_{i}x_{j}"
        
        # 尝试三个基本权的乘积
        for i, xi in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
            for j, xj in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
                for k, xk in [(1, self.x1), (2, self.x2), (3, self.x3), (4, self.x4)]:
                    if z1_ext == xi * xj * xk:
                        return f"x_{i}x_{j}x_{k}"
        
        # 无法识别，返回原始形式
        if omega_deg == 0:
            return self._elem_str(z1)
        elif omega_deg == 1:
            return f"ω·{self._elem_str(z1)}"
        else:
            return f"ω^{omega_deg}·{self._elem_str(z1)}"


# ==========================================
# 主执行逻辑
# ==========================================

if __name__ == "__main__":
    import sys
    
    print("="*70)
    print("A4型仿射Weyl群 KL系数完整计算基础链")
    print("="*70)
    
    # 检查命令行参数
    fast_mode = '--fast' in sys.argv or '-f' in sys.argv
    max_omega = 1 if fast_mode else 4
    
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
    calc = A4KLComputationChain(verbose=True, fast_mode=fast_mode)
    calc.run_full_chain(max_omega=max_omega)
