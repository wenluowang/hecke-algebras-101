import sys
import time
sys.path.insert(0, '/mnt/d/workspace/github/hecke-algebras-101')
from a4_persistent_computation import A4PersistentComputation as Base
from a4_persistent_computation_v2 import A4PersistentComputation as V2

N = 20

b = Base(output_dir='a4_results', verbose=False)
v = V2(output_dir='a4_results', verbose=False)

def norm(res):
    return sorted([
        (''.join(map(str, w.reduced_word())), str(c))
        for w, c in res.items()
    ])

pairs = []
for idx in range(min(N, b.total_pairs)):
    i, j = b._pair_from_index(idx)
    pairs.append((idx, b.d_keys[i], b.d_keys[j]))

all_ok = True
base_total = 0.0
v2_total = 0.0

print('REGRESSION_N', len(pairs))
for idx, du_key, dup_key in pairs:
    # baseline
    d_u = b.d_elements[du_key]
    d_u_inv = d_u.inverse()
    w0_du_inv = b.ext(0, b.w0) * d_u_inv
    d_up = b.d_elements[dup_key]
    du_prime_w0 = d_up * b.ext(0, b.w0)
    t0 = time.time()
    kb, rb = b.compute_extended_product(w0_du_inv, du_prime_w0)
    tb = time.time() - t0

    # v2
    d_u2 = v.d_elements[du_key]
    d_u2_inv = d_u2.inverse()
    w0_du_inv2 = v.ext(0, v.w0) * d_u2_inv
    d_up2 = v.d_elements[dup_key]
    du_prime_w02 = d_up2 * v.ext(0, v.w0)
    t1 = time.time()
    kv, rv = v.compute_extended_product(w0_du_inv2, du_prime_w02)
    tv = time.time() - t1

    same = (kb == kv and norm(rb) == norm(rv))
    all_ok = all_ok and same
    base_total += tb
    v2_total += tv

    print('IDX', idx, 'PAIR', du_key, dup_key, 'SAME', same, 'BASE_TERMS', len(rb), 'V2_TERMS', len(rv), 'BASE_S', round(tb,4), 'V2_S', round(tv,4))

print('ALL_OK', all_ok)
print('BASE_TOTAL_S', round(base_total,4))
print('V2_TOTAL_S', round(v2_total,4))
print('V2_CACHE_HIT_RATIO', round(v.cache_store.hit_ratio(), 6))
