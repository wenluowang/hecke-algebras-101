#!/usr/bin/env sage
import os
import shutil
import sys
sys.setrecursionlimit(50000)

output_dir = 'a4_results'

# 清除旧结果，重新计算
results_dir = os.path.join(output_dir, 'results')
if os.path.exists(results_dir):
    shutil.rmtree(results_dir)
for f in ['progress.json', 'U1_set.json', 'computation_report.txt']:
    p = os.path.join(output_dir, f)
    if os.path.exists(p):
        os.remove(p)

if os.environ.get("A4_USE_BASELINE", "0") == "1":
    from a4_persistent_computation import A4PersistentComputation
else:
    from a4_persistent_computation_v2 import A4PersistentComputation

calc = A4PersistentComputation(output_dir=output_dir, verbose=True)
calc.run(release_cache_interval=120)
