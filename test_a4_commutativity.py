from sage.all import *

# 初始化 A4~ Coxeter 群
n = 5
M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
edges = [(0,1), (1,2), (2,3), (3,4), (4,0)]
for (i, j) in edges:
    M[i][j] = 3
    M[j][i] = 3
matrix_M = Matrix(ZZ, M)
W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
s = {i: W.simple_reflection(i) for i in range(n)}
e = W.one()

def elem_str(w):
    return ''.join(map(str, w.reduced_word())) if w.reduced_word() else 'e'

def omega_action(w, k):
    """ω^k 的作用: s_i -> s_{i-k mod n}"""
    if w == e:
        return e
    word = w.reduced_word()
    new_word = [(i - k) % n for i in word]
    return W.from_reduced_word(new_word)

def omega_inv_action(w, k):
    """ω^{-k} 的作用: s_i -> s_{i+k mod n}"""
    if w == e:
        return e
    word = w.reduced_word()
    new_word = [(i + k) % n for i in word]
    return W.from_reduced_word(new_word)

class ExtendedElement:
    def __init__(self, k, w):
        self.k = k % n
        self.w = w
        
    def __repr__(self):
        ws = elem_str(self.w)
        if self.k == 0:
            return ws if ws != 'e' else 'e'
        if self.k == 1:
            return f"ω·{ws}"
        return f"ω^{self.k}·{ws}"
        
    def __mul__(self, other):
        # (ω^k · u) * (ω^m · v) = ω^{k+m} · (ω^{-m}(u) · v)
        new_k = (self.k + other.k) % n
        shifted_u = omega_inv_action(self.w, other.k)
        new_w = shifted_u * other.w
        return ExtendedElement(new_k, new_w)
        
    def __eq__(self, other):
        return self.k == other.k and self.w == other.w

# 基本支配权
x1 = ExtendedElement(1, s[2] * s[3] * s[4] * s[0])
x2 = ExtendedElement(2, s[4] * s[0] * s[1] * s[3] * s[4] * s[0])
x3 = ExtendedElement(3, s[1] * s[2] * s[0] * s[1] * s[4] * s[0])
x4 = ExtendedElement(4, s[3] * s[2] * s[1] * s[0])

print("基本支配权:")
print(f"  x₁ = {x1}")
print(f"  x₂ = {x2}")
print(f"  x₃ = {x3}")
print(f"  x₄ = {x4}")
print()

print("验证交换性:")
print(f"  x₁ · x₂ = {x1 * x2}")
print(f"  x₂ · x₁ = {x2 * x1}")
print(f"  x₁ · x₂ == x₂ · x₁ ? {x1 * x2 == x2 * x1}")
print()

print(f"  x₁ · x₃ = {x1 * x3}")
print(f"  x₃ · x₁ = {x3 * x1}")
print(f"  x₁ · x₃ == x₃ · x₁ ? {x1 * x3 == x3 * x1}")
print()

print(f"  x₁ · x₄ = {x1 * x4}")
print(f"  x₄ · x₁ = {x4 * x1}")
print(f"  x₁ · x₄ == x₄ · x₁ ? {x1 * x4 == x4 * x1}")
print()

print(f"  x₂ · x₃ = {x2 * x3}")
print(f"  x₃ · x₂ = {x3 * x2}")
print(f"  x₂ · x₃ == x₃ · x₂ ? {x2 * x3 == x3 * x2}")
print()

print(f"  x₂ · x₄ = {x2 * x4}")
print(f"  x₄ · x₂ = {x4 * x2}")
print(f"  x₂ · x₄ == x₄ · x₂ ? {x2 * x4 == x4 * x2}")
print()

print(f"  x₃ · x₄ = {x3 * x4}")
print(f"  x₄ · x₃ = {x4 * x3}")
print(f"  x₃ · x₄ == x₄ · x₃ ? {x3 * x4 == x4 * x3}")
