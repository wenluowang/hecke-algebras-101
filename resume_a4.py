#!/usr/bin/env sage
"""续算 A4 — 不清除已有结果，从上次进度继续"""
import os
import sys
sys.setrecursionlimit(50000)

if os.environ.get("A4_USE_BASELINE", "0") == "1":
	from a4_persistent_computation import A4PersistentComputation
else:
	from a4_persistent_computation_v2 import A4PersistentComputation

calc = A4PersistentComputation(output_dir='a4_results', verbose=True)
calc.run(release_cache_interval=120)
