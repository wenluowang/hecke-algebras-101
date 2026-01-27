#!/usr/bin/env sage
"""验证 KL 乘法"""
from sage.all import *
import sys

n = 4
M = [[1 if i == j else 2 for j in range(n)] for i in range(n)]
edges = [(0,1), (1,2), (2,3), (3,0)]
for (i, j) in edges:
    M[i][j] = 3
    M[j][i] = 3

matrix_M = Matrix(ZZ, M)
W = CoxeterGroup(matrix_M, implementation='coxeter3', index_set=list(range(n)))
S = {i: W.simple_reflection(i) for i in range(n)}
e = W.one()

def word_to_elem(word):
    w = e
    for i in word:
        w *= S[int(i)]
    return w

def elem_str(w):
    return ''.join(map(str, w.reduced_word())) if w.reduced_word() else 'e'

def omega_rotate(word_list, k):
    return [(i + k) % 4 for i in word_list]

w0 = word_to_elem([1,2,1,3,2,1])
w0_word = list(w0.reduced_word())
w0_inv = word_to_elem(omega_rotate(w0_word, -1))

print(f"w0 = {elem_str(w0)}", file=sys.stderr, flush=True)
print(f"omega^-1(w0) = {elem_str(w0_inv)}", file=sys.stderr, flush=True)

# 群乘法
wv_product = w0_inv * w0
print(f"omega^-1(w0) * w0 = {elem_str(wv_product)}", file=sys.stderr, flush=True)
print(f"长度: {w0_inv.length()} + {w0.length()} = {w0_inv.length() + w0.length()}, 实际 = {wv_product.length()}", file=sys.stderr, flush=True)

# 使用 SageMath 的 KL 乘法
R = LaurentPolynomialRing(QQ, 'q')
q = R.gen()
H = IwahoriHeckeAlgebra(W, q)
Cp = H.Cp()

print("\n使用 SageMath 验证 Cp[omega^-1(w0)] * Cp[w0]:", file=sys.stderr, flush=True)
result = Cp(w0_inv) * Cp(w0)
print(str(result), file=sys.stderr, flush=True)
