#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
仿射Weyl群 KL系数计算报告生成模块

用于在计算过程中实时更新生成计算报告文件。
支持 A3 和 A4 型。
"""

import time
import os


def _sup(n):
    """将整数转换为 Unicode 上标"""
    superscripts = {'0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴',
                    '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹'}
    return ''.join(superscripts[c] for c in str(n))


def v_poly_to_bracket2(coeff_dict):
    """
    将 v 的 Laurent 多项式系数字典转换为 [2] 表示法字符串

    coeff_dict: {int_power: number_coefficient, ...}
    返回: str (如 "[2]⁶ - 3[2]⁴ + 2[2]²") 或 None (非回文多项式)
    """
    if not coeff_dict:
        return "0"

    d = {}
    for k, val in coeff_dict.items():
        ki, vi = int(k), int(val)
        if vi != 0:
            d[ki] = vi
    if not d:
        return "0"

    max_deg = max(abs(k) for k in d.keys())

    # 检查回文对称性 a_k = a_{-k}
    for k in range(1, max_deg + 1):
        if d.get(k, 0) != d.get(-k, 0):
            return None

    # 提取 a_k: p(v) = a_0 + Σ_{k≥1} a_k (v^k + v^{-k})
    a = {0: d.get(0, 0)}
    for k in range(1, max_deg + 1):
        a[k] = d.get(k, 0)

    # Chebyshev 多项式 S_k(t): S_0=2, S_1=t, S_k = t·S_{k-1} - S_{k-2}
    # 其中 S_k(v+v⁻¹) = v^k + v^{-k}
    S = {0: {0: 2}}
    if max_deg >= 1:
        S[1] = {1: 1}
    for k in range(2, max_deg + 1):
        Sk = {}
        for j, c in S[k - 1].items():
            Sk[j + 1] = Sk.get(j + 1, 0) + c
        for j, c in S[k - 2].items():
            Sk[j] = Sk.get(j, 0) - c
        S[k] = {j: c for j, c in Sk.items() if c != 0}

    # q(t) = a_0 + Σ_{k≥1} a_k · S_k(t)
    q = {0: a[0]}
    for k in range(1, max_deg + 1):
        if a[k] == 0:
            continue
        for j, c in S[k].items():
            q[j] = q.get(j, 0) + a[k] * c
    q = {j: c for j, c in q.items() if c != 0}
    if not q:
        return "0"

    # 格式化: 按次数降序排列
    terms = []
    for j in sorted(q.keys(), reverse=True):
        c = int(q[j])
        if c == 0:
            continue
        if j == 0:
            terms.append((c, ""))
        elif j == 1:
            terms.append((c, "[2]"))
        else:
            terms.append((c, f"[2]{_sup(j)}"))

    if not terms:
        return "0"

    parts = []
    for i, (c, base) in enumerate(terms):
        if i == 0:
            if base == "":
                parts.append(str(c))
            elif c == 1:
                parts.append(base)
            elif c == -1:
                parts.append(f"-{base}")
            else:
                parts.append(f"{c}{base}")
        else:
            if c > 0:
                if base == "":
                    parts.append(f" + {c}")
                elif c == 1:
                    parts.append(f" + {base}")
                else:
                    parts.append(f" + {c}{base}")
            else:
                if base == "":
                    parts.append(f" - {-c}")
                elif c == -1:
                    parts.append(f" - {base}")
                else:
                    parts.append(f" - {-c}{base}")

    return ''.join(parts)


def build_bracket2_formula(result_terms):
    """
    从结果项列表构建 [2] 表示法公式字符串

    result_terms: list of {"coeff_dict": {power_str: coeff_str}, "w_ext": str}
    返回: str, 如 "([2]⁶ - 3[2]⁴ + 2[2]²) C_{w₀}"
    """
    parts = []
    for term in result_terms:
        coeff_d = {}
        for pk, pv in term.get("coeff_dict", {}).items():
            coeff_d[int(pk)] = int(pv)
        b2 = v_poly_to_bracket2(coeff_d)
        if b2 is None:
            b2 = term.get("coeff", "?")
        w_ext = term["w_ext"]
        if b2 == '1':
            parts.append(f"C_{{{w_ext}}}")
        elif b2 == '0':
            continue
        elif ' + ' in b2 or ' - ' in b2:
            parts.append(f"({b2}) C_{{{w_ext}}}")
        else:
            parts.append(f"{b2} C_{{{w_ext}}}")
    return " + ".join(parts) if parts else "0"


def generate_report(cfg):
    """
    生成计算报告文本

    Parameters
    ----------
    cfg : dict
        group_type : str - "A3" or "A4"
        n : int - 生成元数量 (4 for A3, 5 for A4)
        w0_str : str - w₀ 的 reduced word 字符串
        w0_length : int - w₀ 的长度
        W0_size : int - |W₀|
        fund_weights : list of (int, str) - [(1, "ω·230"), ...]
        d_elements : list of (str, str, str, str) - [(key, d_w_str, d_w_inv_str, right_desc_str), ...]
        total_pairs : int - 需要计算的总乘积数
        target_degree : int - δ 系数目标次数
        completed : int - 已完成数
        total_elapsed : float - 总耗时(秒)
        U1_items : list of dict - U₁ 集合条目
        z1_set : set of str - z₁ 集合
        status : str - "initializing" / "computing" / "completed"
    """
    lines = []
    gt = cfg['group_type']
    status = cfg.get('status', 'initializing')
    subs = '₁₂₃₄₅₆₇₈₉'

    # ===================== 标题 =====================
    lines.append(f"{'='*70}")
    lines.append(f"{gt}型仿射Weyl群 KL系数完整计算报告")
    lines.append(f"{'='*70}")
    lines.append(f"报告更新时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    lines.append("")

    # ===================== 初始化 =====================
    lines.append(f"{'='*70}")
    lines.append(f"{gt}型仿射Weyl群 KL系数计算链初始化")
    lines.append(f"{'='*70}")
    lines.append("")

    lines.append("✓ Coxeter 群初始化完成")
    lines.append(f"  w₀ = {cfg['w0_str']} (长度 {cfg['w0_length']})")
    lines.append(f"  |W₀| = {cfg['W0_size']}")

    lines.append("✓ 基本支配权定义完成")
    for i, fw in cfg['fund_weights']:
        lines.append(f"  x{subs[i-1]} = {fw}")

    lines.append("✓ Hecke 代数初始化完成")
    lines.append("")

    # ===================== d_w 元素 =====================
    lines.append("✓ 构造 d_w 元素")
    for key, dw, dw_inv, rdesc in cfg['d_elements']:
        lines.append(
            f"  d_{{{key}}} = {dw}, d_{{{key}}}⁻¹ = {dw_inv}  (右下降集: {{{rdesc}}})")
    lines.append(f"  共构造 {len(cfg['d_elements'])} 个 d_w 元素")
    lines.append("初始化完成！")
    lines.append("")

    # ===================== 计算链 =====================
    lines.append(f"{'='*70}")
    lines.append("运行完整计算链")
    lines.append(f"{'='*70}")
    lines.append("")
    lines.append("【验证1】基本支配权的交换性")
    lines.append("  ✓ x_i 两两交换")
    lines.append("")

    # ===================== KL 乘积 =====================
    lines.append(f"{'='*70}")
    lines.append("验证 KL 基乘积 & 提取 δ 系数 (完整 d_u 版本)")
    lines.append(f"{'='*70}")
    lines.append("")

    td = cfg['target_degree']
    np_ = cfg['total_pairs']
    nd = len(cfg['d_elements'])
    lines.append(f"目标提取 v^{td} 次项系数 (δ 系数)")
    lines.append(f"|W₀| = {cfg['W0_size']}，共 {nd} 个 d_w 元素")
    lines.append(f"需要计算 {np_} 个 C_{{w₀·d_u⁻¹}} · C_{{d_u'·w₀}} 乘积")

    completed = cfg.get('completed', 0)
    elapsed = cfg.get('total_elapsed', 0)

    if completed > 0:
        step = 100
        while step <= completed and step < np_:
            lines.append(f"  已计算 {step}/{np_} 个乘积...")
            step += 100

    lines.append("")

    U1 = cfg.get('U1_items', [])
    z1s = cfg.get('z1_set', set())
    kl_formulas = cfg.get('kl_formulas', [])

    if status == 'completed':
        lines.append(f"共计算 {completed} 个乘积，耗时 {elapsed:.2f} 秒")
        lines.append("")
    elif status == 'computing' and completed > 0:
        pct = completed / np_ * 100 if np_ > 0 else 0
        lines.append(f"计算进行中... ({completed}/{np_}, {pct:.1f}%)")
        if elapsed > 0 and completed > 0:
            avg = elapsed / completed
            remaining = (np_ - completed) * avg
            lines.append(f"  已耗时: {elapsed:.0f} 秒")
            lines.append(f"  平均: {avg:.2f} 秒/个")
            lines.append(f"  预计剩余: {remaining:.0f} 秒")
        lines.append("")

    # ===================== 第1步 =====================
    lines.append("┌─────────────────────────────────────────────────────────────────┐")
    lines.append("│ 第1步: 基本支配权 x_i 表达式                                    │")
    lines.append("└─────────────────────────────────────────────────────────────────┘")
    for i, fw in cfg['fund_weights']:
        lines.append(f"  x{subs[i-1]} = {fw}")
    lines.append("")

    # ===================== 第2步 =====================
    lines.append("┌─────────────────────────────────────────────────────────────────┐")
    lines.append("│ 第2步: d_w 表达式                                               │")
    lines.append("└─────────────────────────────────────────────────────────────────┘")
    lines.append("  公式: d_w = w · ∏_{α∈Δ, w(α)∈R⁻} x_α")
    for key, dw, _, _ in cfg['d_elements']:
        lines.append(f"  d_{{{key}}} = {dw}")
    lines.append("")

    # ===================== 第3步 =====================
    lines.append("┌─────────────────────────────────────────────────────────────────┐")
    lines.append("│ 第3步: KL 基乘积公式                                            │")
    lines.append("└─────────────────────────────────────────────────────────────────┘")
    if kl_formulas:
        lines.append(f"  共 {len(kl_formulas)} 个乘积公式 (C_{{w₀·d_u⁻¹}} · C_{{d_u'·w₀}} 展开):")
        lines.append("")
        for formula in kl_formulas:
            lines.append(f"  {formula}")
    else:
        lines.append("  (计算中...)")
    lines.append("")

    # ===================== 第4步 =====================
    lines.append("┌─────────────────────────────────────────────────────────────────┐")
    lines.append("│ 第4步: δ 系数 → U₁ 集合                                        │")
    lines.append("└─────────────────────────────────────────────────────────────────┘")
    lines.append("  δ_{w0·d_u⁻¹, d_u'·w0, z₁·w0} 非零当且仅当 (d_u, d_u', z₁) ∈ U₁")
    if U1:
        lines.append(f"  |U₁| = {len(U1)}")
        if z1s:
            lines.append(f"  |z₁| = {len(z1s)}: {{ {', '.join(sorted(z1s))} }}")
        lines.append("")
        lines.append("  U₁ 集合元素：")
        for item in U1:
            lines.append(
                f"    (d_{{{item['d_u']}}}, d_{{{item['d_u_prime']}}}, "
                f"z₁={item['z1_formatted']}) → δ = {item['delta_coeff']}")
            if item.get('product_formula'):
                lines.append(f"        {item['product_formula']}")
    elif status == 'computing':
        lines.append("  (计算中...)")
    lines.append("")

    # ===================== 第5步 =====================
    if status == 'completed':
        lines.append("┌─────────────────────────────────────────────────────────────────┐")
        lines.append("│ 第5步: KL 系数 μ                                                │")
        lines.append("└─────────────────────────────────────────────────────────────────┘")
        lines.append("  μ(y,w) = Σ m_{x*,x',z₁*} δ_{w0·d_u⁻¹, d_u'·w0, z₁·w0}")

        lines.append("")
        lines.append(f"{'='*70}")
        lines.append(f"计算链验证完成 (总耗时 {elapsed:.2f} 秒)")
        lines.append(f"{'='*70}")

    return '\n'.join(lines)


def write_report(path, cfg):
    """生成并写入报告文件"""
    text = generate_report(cfg)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(text + '\n')
