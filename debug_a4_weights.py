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

def elem_str(w):
    return ''.join(map(str, w.reduced_word())) if w.reduced_word() else 'e'

# 测试基本支配权的 W 部分
print("基本支配权 W 部分验证:")
print()

# x1 = ω · s2s3s4s0
x1_w = s[2] * s[3] * s[4] * s[0]
print(f"x₁ = ω · s₂s₃s₄s₀")
print(f"  输入: 2340")
print(f"  实际: {elem_str(x1_w)}")
print()

# x2 = ω² · s4s0s1s3s4s0
x2_w = s[4] * s[0] * s[1] * s[3] * s[4] * s[0]
print(f"x₂ = ω² · s₄s₀s₁s₃s₄s₀")
print(f"  输入: 401340")
print(f"  实际: {elem_str(x2_w)}")
print()

# x3 = ω³ · s1s2s0s1s4s0
x3_w = s[1] * s[2] * s[0] * s[1] * s[4] * s[0]
print(f"x₃ = ω³ · s₁s₂s₀s₁s₄s₀")
print(f"  输入: 120140")
print(f"  实际: {elem_str(x3_w)}")
print()

# x4 = ω⁴ · s3s2s1s0
x4_w = s[3] * s[2] * s[1] * s[0]
print(f"x₄ = ω⁴ · s₃s₂s₁s₀")
print(f"  输入: 3210")
print(f"  实际: {elem_str(x4_w)}")
