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

class A4KLComputationChain:
    """
    A4型仿射Weyl群 KL系数完整计算链
    
    实现从基本支配权到最终 KL 系数的完整计算流程
    """
    
    def __init__(self, verbose=True):
        self.verbose = verbose
        self._print_header("Ã₄ 型仿射 Weyl 群基本信息")
        self._print_a4_info()
        
        self._print_header("A4型仿射Weyl群 KL系数计算链初始化")
        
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
    
    def _construct_all_d_w(self):
        """
        构造所有 d_w
        
        公式: d_w = w · ∏_{α ∈ Δ, w(α) ∈ R⁻} x_α
        
        其中:
        - Δ = {α_1, α_2, α_3, α_4} 是简单根系统
        - R⁻ 是负根集
        - w(α) ∈ R⁻ 等价于 l(s_α · w) < l(w)，即 w 的左下降集
        """
        self.d_elements = {}
        
        self._print(f"\n✓ 构造 d_w 元素")
        
        count = 0
        for w in self.W0_elements:
            # 计算 w 的左下降集 (哪些 α 使得 w(α) ∈ R⁻)
            left_descents = []
            for i in [1, 2, 3, 4]:
                # w(α_i) ∈ R⁻ 等价于 l(s_i · w) < l(w)
                si_w = self.s[i] * w
                if si_w.length() < w.length():
                    left_descents.append(i)
            
            # d_w = w · ∏_{i ∈ left_descents} x_i
            d_w = self.ext(0, w)
            for i in sorted(left_descents):  # 按索引排序保证一致性
                d_w = d_w * self.fund_weights[i]
            
            self.d_elements[self._elem_str(w)] = d_w
            
            # 只显示部分元素
            if self.verbose and count < 10:
                desc_str = ','.join(map(str, left_descents)) if left_descents else '∅'
                self._print(f"  d_{{{self._elem_str(w)}}} = {d_w}  (下降集: {{{desc_str}}})")
                count += 1
        
        self._print(f"  ... 共构造 {len(self.d_elements)} 个 d_w 元素")
    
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
    # 第3步：KL 基乘积计算
    # =========================================================
    
    def compute_Cw_product(self, w1, w2):
        """
        计算 C_{w1} · C_{w2} 在 W 中（不涉及 ω 度数）
        返回字典 {w: coefficient}
        """
        result = self.Cp(w1) * self.Cp(w2)
        return {w: coeff for w, coeff in result}
    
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
    
    def verify_kl_products(self):
        """验证 KL 基乘积"""
        self._print_header("验证 KL 基乘积")
        
        # 1. C_{w0} · C_{w0}
        self._print("【1】验证 C_{w₀} · C_{w₀}")
        result = self.compute_Cw_product(self.w0, self.w0)
        
        self._print(f"  结果:")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, 0)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
        
        # 2. C_{w0} · C_{0·w0}
        self._print("\n【2】验证 C_{w₀} · C_{0·w₀}")
        s0_w0 = self.s[0] * self.w0
        result = self.compute_Cw_product(self.w0, s0_w0)
        
        self._print(f"  结果:")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, 0)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
        
        # 3. C_{w0} · C_{ω·w0}
        self._print("\n【3】验证 C_{w₀} · C_{ω·w₀}")
        omega_w0 = self.ext(1, self.w0)
        omega_deg, result = self.compute_extended_product(self.ext(0, self.w0), omega_w0)
        
        self._print(f"  结果 (ω^{omega_deg} 度数):")
        for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
            elem_str = self.format_element_as_zw0(w, omega_deg)
            self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
        
        # 4-6. C_{w0} · C_{ω^k·w0} for k=2,3,4
        for k in [2, 3, 4]:
            self._print(f"\n【{k+2}】验证 C_{{w₀}} · C_{{ω^{k}·w₀}}")
            omega_k_w0 = self.ext(k, self.w0)
            omega_deg, result = self.compute_extended_product(self.ext(0, self.w0), omega_k_w0)
            
            self._print(f"  结果 (ω^{omega_deg} 度数):")
            for w, coeff in sorted(result.items(), key=lambda x: -x[0].length()):
                elem_str = self.format_element_as_zw0(w, omega_deg)
                self._print(f"    ({self.format_coeff(coeff)}) · C_{{{elem_str}}}")
    
    def run_full_chain(self):
        """运行完整的计算链"""
        self._print_header("运行完整计算链")
        
        # 验证基本支配权的交换性
        self.verify_fundamental_weights()
        
        # 验证 d_w 的构造
        self._print("\n【验证】d_w 构造示例")
        # d_{s1} = s1 * x1
        s1_ext = self.ext(0, self.s[1])
        d_s1_calc = s1_ext * self.x1
        self._print(f"  d_{{s1}} = s1 · x1 = {d_s1_calc}")
        
        # 验证 KL 乘积
        self.verify_kl_products()
        
        # 打印计算链摘要
        self.print_computation_chain_summary()
        
        self._print_header("计算链验证完成")
    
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
            if key in self.d_elements:
                self._print(f"  d_{{{key}}} = {self.d_elements[key]}")
        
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


# ==========================================
# 主执行逻辑
# ==========================================

if __name__ == "__main__":
    print("="*70)
    print("A4型仿射Weyl群 KL系数完整计算基础链")
    print("="*70)
    
    # 创建计算器并运行完整链
    calc = A4KLComputationChain(verbose=True)
    calc.run_full_chain()
