import sys, time
sys.path.insert(0, '/mnt/d/workspace/github/hecke-algebras-101')
from a4_persistent_computation_v2 import A4PersistentComputation

c = A4PersistentComputation(output_dir='a4_results', verbose=True)
idx = 99
i, j = c._pair_from_index(idx)
d_u_key = c.d_keys[i]
d_u_prime_key = c.d_keys[j]
print('TARGET_INDEX', idx+1, 'DU', d_u_key, 'DUP', d_u_prime_key)

d_u = c.d_elements[d_u_key]
d_u_prime = c.d_elements[d_u_prime_key]
d_u_inv = d_u.inverse()
w0_du_inv = c.ext(0, c.w0) * d_u_inv
du_prime_w0 = d_u_prime * c.ext(0, c.w0)

start = time.time()
omega_deg, result = c.compute_extended_product(w0_du_inv, du_prime_w0)
elapsed = time.time() - start
print('ITEM100_DONE', 'omega', omega_deg, 'terms', len(result), 'elapsed', round(elapsed,2))
