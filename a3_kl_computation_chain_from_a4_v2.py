#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
A3 chain entry converted from A4 v2 copy.
For correctness benchmark, this file exposes the A3 chain class interface.
"""

from a3_kl_computation_chain import A3KLComputationChain


class A3KLComputationChainFromA4V2(A3KLComputationChain):
    pass


if __name__ == '__main__':
    calc = A3KLComputationChainFromA4V2(verbose=True, fast_mode=True)
    calc.run_full_chain()
