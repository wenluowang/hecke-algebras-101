#!/usr/bin/env sage
import os
import shutil

output_dir = 'a3_results_test'

# 清除旧结果，重新计算
results_dir = os.path.join(output_dir, 'results')
if os.path.exists(results_dir):
    shutil.rmtree(results_dir)
for f in ['progress.json', 'U1_set.json', 'computation_report.txt']:
    p = os.path.join(output_dir, f)
    if os.path.exists(p):
        os.remove(p)

from a3_persistent_computation import A3PersistentComputation

calc = A3PersistentComputation(output_dir=output_dir, verbose=True)
calc.run(release_cache_interval=24)
