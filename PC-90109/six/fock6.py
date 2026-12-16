"""Exact six-photon Fock expansion. Standard Python only."""
from collections import defaultdict
from itertools import combinations, product
from math import factorial, prod

# Input sites 0,...,4 go through the Fourier network, site 5 is the auxiliary.
# Output exponents are ordered (0H,1H,0V,1V). The fifth is the exponent of s=sqrt(eta).
# The five integer coefficients of 1,z,...,z^4 represent an element of Z[z]/Phi_5.
def zero():
    return [0]*5


def require(ok):
    if not ok:
        raise ArithmeticError("Fock certificate failed")


def reduce_integer(v):
    require(v[1] == v[2] == v[3] == v[4])
    return v[0]-v[4]


def amplitudes():
    sites = set(range(6))
    for i,j in combinations(range(5),2):
        S = {5,i,j}
        # z^(i+j) [2 - z^(2i-2j) - z^(2j-2i)]
        w = ((i+j,2),(3*i-j,-1),(3*j-i,-1))
        for V,sign in ((S,1),(sites-S,-1)):
            yield V, [(a,sign*b) for a,b in w]


def expand(states):
    out = defaultdict(zero)
    norm = zero()
    for V,weights in states:
        for (a,b),(c,d) in product(weights,repeat=2):
            norm[(a-c)%5] += b*d
        for choices in product((0,1),repeat=5):
            key = [0]*5
            key[2*int(5 in V)] = 1
            shift = 0
            for j,mode in enumerate(choices):
                key[2*int(j in V)+mode] += 1
                key[4] += 1-mode
                shift += j*mode
            for a,b in weights:
                out[tuple(key)][(a+shift)%5] += b
    return reduce_integer(norm), {k:reduce_integer(v) for k,v in out.items() if reduce_integer(v)}


def fock_norm(out):
    powers = defaultdict(int)
    require(len(set(k[:4] for k in out)) == len(out))
    for k,c in out.items():
        powers[k[4]] += c*c*prod(factorial(x) for x in k[:4])
    # Exponents refer to eta after squaring amplitudes.
    return dict(powers)


def main():
    norm, out = expand(amplitudes())
    require(norm == 150)
    require(out == {(3,0,0,3,2):-25, (2,1,1,2,2):75,
                    (1,2,2,1,2):-75, (0,3,3,0,2):25})
    require(fock_norm(out) == {2:600*norm})
    base, ref = expand([(set(),[(0,1)])])
    require(base == 1 and fock_norm(ref) == {0:120,5:720})
    # (3 / 9^(2/5))^5 > (2 / 24^(1/5))^5
    require(3**5 * 24 > 2**5 * 9**2)
    print("input norm squared",norm)
    print("unnormalized output",out)
    print("normalized probability polynomials without common factor (1-eta)/5^5")
    print("entangled", {k:v//norm for k,v in fock_norm(out).items()})
    print("identical",fock_norm(ref))
    print("PASS  optimum ratio fifth power 3 exceeds 4/3")


if __name__ == '__main__':
    main()
