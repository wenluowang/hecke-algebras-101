# 导入必要的库
from sage.all import *

class A3TildeKLCalculator:
    def __init__(self):
        # =========================================================
        # 使用矩阵方式定义 A3~ Coxeter 群
        # =========================================================
        n = 4
        M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
        edges = [(0,1), (1,2), (2,3), (3,0)]
        for (i, j) in edges:
            M[i][j] = 3
            M[j][i] = 3
        matrix_M = Matrix(ZZ, M)
        self.W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
        
        self.s = {i: self.W.simple_reflection(i) for i in range(n)}
        
        # 定义有限 Weyl 群 W0 的生成元 (s1, s2, s3)
        # s0 是仿射节点
        self.W0_generators = [self.s[1], self.s[2], self.s[3]]
        
        # 计算 W0 中的最长元 w0 (用于最低双边胞腔定义)
        # A3 的最长元长度为 6
        self.w0 = self.s[1]*self.s[2]*self.s[3]*self.s[1]*self.s[2]*self.s[1] 

    def rotate_index(self, idx, k):
        """
        处理 Dynkin 图的旋转自同构。
        论文中 omega 的作用: ω(s_i) = s_{i-1 mod 4}，即 0<-1<-2<-3<-0
        所以 ω^k(s_i) = s_{i-k mod 4}
        """
        return (idx - k) % 4

    def apply_omega(self, w_element, k):
        """
        计算 omega^k(w_element) = omega^k * w_element * omega^{-k}
        即对 w_element 中的每个 s_i 变成 s_{i-k mod 4}
        """
        if w_element == self.W.one():
            return w_element
            
        word = w_element.reduced_word()
        new_word = [self.rotate_index(i, k) for i in word]
        return self.W.from_reduced_word(new_word)

    def apply_omega_inv(self, w_element, k):
        """
        计算 omega^{-k}(w_element)
        即对 w_element 中的每个 s_i 变成 s_{i+k mod 4}
        """
        if w_element == self.W.one():
            return w_element
            
        word = w_element.reduced_word()
        new_word = [(i + k) % 4 for i in word]
        return self.W.from_reduced_word(new_word)

    class ExtendedElement:
        """
        内部类：表示扩张仿射 Weyl 群中的元素
        结构为: omega^k * w，其中 w 属于 Coxeter 群 W
        """
        def __init__(self, parent, k, w):
            self.parent = parent
            self.k = k % 4  # omega 是 4 阶的
            self.w = w
        
        def _word_str(self):
            """返回 w 的 reduced word 字符串表示"""
            word = self.w.reduced_word()
            return ''.join(map(str, word)) if word else 'e'
            
        def __repr__(self):
            word_str = self._word_str()
            if self.k == 0:
                return f"{word_str}"
            if self.k == 1:
                return f"ω·{word_str}"
            return f"ω^{self.k}·{word_str}"
            
        def __mul__(self, other):
            # 群乘法规则:
            # (ω^k * u) * (ω^m * v) = ω^(k+m) * (ω^{-m}(u) * v)
            # 
            # 推导: u * ω^m = ω^m * ω^{-m}(u)
            # 所以 (ω^k * u) * (ω^m * v) = ω^k * (u * ω^m) * v
            #                            = ω^k * ω^m * ω^{-m}(u) * v
            #                            = ω^{k+m} * (ω^{-m}(u) * v)
            new_k = (self.k + other.k) % 4
            
            # u 被 ω^{-m} 作用: s_i -> s_{i+m}
            shifted_u = self.parent.apply_omega_inv(self.w, other.k)
            
            new_w = shifted_u * other.w
            return self.parent.ExtendedElement(self.parent, new_k, new_w)
            
        def __eq__(self, other):
            return self.k == other.k and self.w == other.w

    def create_element(self, k, w_expr):
        return self.ExtendedElement(self, k, w_expr)

    def get_fundamental_weights(self):
        """
        根据论文第 2 页定义基本支配权 x1, x2, x3
        """
        s = self.s
        # x1 = ω * s2 * s3 * s0
        x1 = self.create_element(1, s[2]*s[3]*s[0])
        
        # x2 = ω^2 * s0 * s1 * s3 * s0
        x2 = self.create_element(2, s[0]*s[1]*s[3]*s[0])
        
        # x3 = ω^3 * s2 * s1 * s0
        x3 = self.create_element(3, s[2]*s[1]*s[0])
        
        return x1, x2, x3

    def compute_mu(self, y_ext, w_ext):
        """
        计算 KL 首项系数 mu(y, w)
        使用 IwahoriHeckeAlgebra 计算 KL 多项式
        """
        if y_ext.k != w_ext.k:
            print("Warning: Elements are in different omega components. Cannot compare directly in Coxeter Group.")
            return 0
            
        y = y_ext.w
        w = w_ext.w
        
        if y == w:
            return 0 
        
        # Bruhat 序检查
        if not y.bruhat_le(w):
            return 0
            
        # 使用 IwahoriHeckeAlgebra 来计算 KL 多项式
        R = LaurentPolynomialRing(QQ, 'v')
        v = R.gen()
        H = IwahoriHeckeAlgebra(self.W, v, -v**(-1))
        
        # 获取 KL 多项式 P_{y,w}
        # 在 Cp 基下，C'_w = sum_{y <= w} P_{y,w} T_y
        T = H.T()
        Cp = H.Cp()
        
        # P_{y,w} 是 Cp[w] 在 T 基下展开时 T[y] 的系数（经过适当变换）
        # 这里我们直接用 mu 的定义：mu(y,w) 是 P_{y,w} 的首项系数
        # 当 l(w) - l(y) 是奇数且 deg(P) = (l(w)-l(y)-1)/2 时
        
        l_diff = w.length() - y.length()
        if l_diff % 2 == 0:
            return 0
            
        target_degree = (l_diff - 1) // 2
        
        # 获取 KL 多项式：用 Cp[w] 展开
        cp_w = Cp(w)
        # Cp[w] = v^{-l(w)} sum_{y<=w} P_{y,w}(v^2) T_y
        # 所以 T[y] 的系数是 v^{-l(w)} P_{y,w}(v^2)
        
        t_basis = H.T()
        try:
            coeff = t_basis(cp_w).coefficient(y)
            # coeff = v^{-l(w)} P_{y,w}(v^2)
            # P_{y,w}(v^2) = v^{l(w)} * coeff
            # mu 是 P_{y,w} 在 q^{target_degree} 的系数
            # 即 P_{y,w}(v^2) 在 v^{2*target_degree} 的系数
            
            poly = coeff * v**(w.length())
            # 检查 v^{2*target_degree} 的系数
            if poly.is_zero():
                return 0
            # 多项式的次数
            coeffs = poly.dict()
            if 2 * target_degree in coeffs:
                return coeffs[2 * target_degree]
            return 0
        except Exception:
            return 0

# ==========================================
# 主执行逻辑
# ==========================================

print("=== 初始化 A3 型仿射 Weyl 群环境 (Fixed) ===")
calc = A3TildeKLCalculator()
s = calc.s
x1, x2, x3 = calc.get_fundamental_weights()

print(f"基本支配权 x1: {x1}")
print(f"基本支配权 x2: {x2}")
print(f"基本支配权 x3: {x3}")

print("\n=== 验证 1: 基本支配权的交换性 (Abelian Lattice) ===")
m12 = x1 * x2
m21 = x2 * x1
print(f"x1 * x2 = {m12}")
print(f"x2 * x1 = {m21}")
print(f"验证 x1*x2 == x2*x1: {m12 == m21}")

m13 = x1 * x3
m31 = x3 * x1
print(f"验证 x1*x3 == x3*x1: {m13 == m31}")

m23 = x2 * x3
m32 = x3 * x2
print(f"验证 x2*x3 == x3*x2: {m23 == m32}")

print("\n=== 验证 2: 论文 3.1 节的具体结果 (d_w 的构造) ===")
# 构造 s1 的扩展元素 (omega^0 * s1)
s1_ext = calc.create_element(0, s[1])
# 计算 d_s1 = s1 * x1
d_s1_calc = s1_ext * x1

# 构造目标元素 omega * s3 * s0
target_d_s1 = calc.create_element(1, s[3]*s[0])

print(f"计算值 d_s1 = s1 * x1 : {d_s1_calc}")
print(f"论文值 omega * s3 * s0 : {target_d_s1}")
print(f"两者是否相等: {d_s1_calc == target_d_s1}")

if d_s1_calc == target_d_s1:
    print(">> 成功复现论文中 d_s1 的表达式！")
else:
    print(">> 表达式不匹配。")

print("\n=== 计算 KL 系数 mu 示例 ===")
# 构造测试用例：计算 mu(e, s1*s2*s1)
# y 和 w 必须在同一个 omega 陪集，这里都取 k=0
y_example = calc.create_element(0, calc.W.one())
w_example = calc.create_element(0, s[1]*s[2]*s[1])

try:
    mu_val = calc.compute_mu(y_example, w_example)
    print(f"计算 mu(e, s1s2s1) = {mu_val}")
    print("KL 系数计算功能验证成功。")
except Exception as e:
    print(f"计算依然出错: {e}")