"""
A4 KL 计算基准测试脚本
只运行核心的 verify_kl_products 来比较耗时
"""
import sys
import time

# 引入计算链
from a4_kl_computation_chain import A4KLComputationChain

print("=" * 70)
print("A4 KL 计算基准测试")
print("=" * 70)

# 创建计算器
calc = A4KLComputationChain(verbose=True, fast_mode=False)

# 运行完整链（包含所有步骤）
print("\n开始完整计算链...")
start = time.time()
calc.run_full_chain(max_omega=4)
total = time.time() - start

print(f"\n{'=' * 70}")
print(f"总耗时: {total:.2f} 秒 ({total/60:.1f} 分钟)")
print(f"{'=' * 70}")
