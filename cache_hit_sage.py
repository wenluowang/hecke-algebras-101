import sys
import os
sys.path.insert(0, '/mnt/d/workspace/github/hecke-algebras-101')
from a4_persistent_computation_v2 import A4PersistentComputation as V2

pairs = [('e','e'), ('e','1'), ('1','e'), ('1','1')]

v = V2(output_dir='a4_results', verbose=False)

def run_once(tag):
    for du_key, dup_key in pairs:
        d_u = v.d_elements[du_key]
        d_u_inv = d_u.inverse()
        w0_du_inv = v.ext(0, v.w0) * d_u_inv
        d_up = v.d_elements[dup_key]
        du_prime_w0 = d_up * v.ext(0, v.w0)
        v.compute_extended_product(w0_du_inv, du_prime_w0)
    print(tag, 'HIT_RATIO', round(v.cache_store.hit_ratio(), 6))

run_once('PASS1')
run_once('PASS2')
cache_root = '/mnt/d/workspace/github/hecke-algebras-101/a4_results/cache'
files = [f for f in os.listdir(cache_root) if f.endswith('.json')]
print('CACHE_FILES', len(files))
