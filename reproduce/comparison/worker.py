"""One fresh four-query process. The parent passes inputs and checks the answers."""

import json
import os
import sys


def evaluate(method, n, r, f, cs):
    if method == 'ah':
        from ah_exact import Solver
        return list(Solver(n, r, method='full').batch(f, cs))
    if method == 'fwht':
        from core.rank_cost_optimized_20260930.code import fwht
        return fwht.run(n, r, f, cs)['outputs']
    if method == 'kronecker_binary':
        from core.rank_cost_optimized_20260930.code import fast_convolution
        return fast_convolution.run(n, r, f, cs)['outputs']
    if method in ('conv_sequential', 'conv_binary'):
        from core.rank_cost_optimized_20260930.reference.code import convolution
        return convolution.run(n, r, f, cs, method=method[5:])['outputs']
    if method == 'pari_cyclic':
        from cypari2 import Pari
        from core.pari_variable_rank_20260930.code.methods import run_pari
        pari = Pari()
        pari.allocatemem(8 << 20, 72 << 30, silent=True)
        pari.setrand(20260930)
        pari('qcbcharacter(z,g,m)={my(v=vector(m),u=g^0);'
             "for(j=1,m,v[j]=1-2*lift(trace(u));u*=g);Polrev(v,'x)}")
        return run_pari(pari, n, r, f, cs)['outputs']
    raise ValueError(method)


if __name__ == '__main__':
    _, cpu, method, n, r, f, *cs = sys.argv
    if cpu != '-':
        os.sched_setaffinity(0, {int(cpu)})
    print(json.dumps(evaluate(method, int(n), int(r), int(f), list(map(int, cs)))))
