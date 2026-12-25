# m5check.sage -- program of the paper "Hankel determinants in the class of Stern's diatomic sequence" (G.-N. Han).
# Standalone SageMath script.
#
#   sage m5check.sage        output: m5check.out
#
# It computes the data of the paper that were obtained by computer:
#   1. the table of the polynomials r_i, 1 <= i <= 16 (Section 1);
#   2. the determinants H_n of Examples 7.1 and 7.2, and the sequence D_i of Example 7.3;
#   3. the rank of r_1, ..., r_d for d <= 1024 (Conjecture 7.6, for q <= 128).
# The proofs of the paper do not use this program. All the computations are exact.
#
# Notation of the paper: rho in Z[x] with rho(0) = 1, G = prod_{k>=0} rho(x^(2^k)), f = xG, H_n = det(f_(i+j))_(0<=i,j<=n-1);
# a polynomial rho is given by the list of its coefficients [1, c_1, c_2, ...].

# ---------------------------------------------------------------- the polynomials p_k and r_i, (1.4) and (1.5)
Q = 128                                                  # Conjecture 7.6 is checked for q <= Q
R.<mu> = GF(2)[]
p = {-2: R(1), -1: R(1), 0: R(0), 1: R(0), 2: R(0)}
for k in range(3, 4*Q + 2):
    p[k] = mu*(p[k-2] + p[k-3] + p[k-4])

def r(i):
    if i % 2 == 1:
        j = (i - 1)//2; return p[j] + mu*(p[j-1] + p[j-2])^2
    j = (i - 2)//2; return mu*p[j-1]^2

print('1. Table of the polynomials r_i')
for i in range(1, 17):
    print('   r_%d = %s' % (i, r(i)))

# ---------------------------------------------------------------- Hankel determinants
def series_f(rho, L):
    """The coefficients f_0, ..., f_(L-1) of f = xG, from G(x) = rho(x) G(x^2)."""
    g = [ZZ(1)]
    for m in range(1, L):
        g.append(sum(c*g[(m - i)//2] for i, c in enumerate(rho) if i <= m and (m - i) % 2 == 0))
    return [ZZ(0)] + g[:L-1]

def hankel(rho, ns):
    f = series_f(rho, 2*max(ns))
    return [matrix(ZZ, n, n, lambda i, j: f[i+j]).det() for n in ns]

def show(h):
    """2-adic form of an integer: sign 2^v * odd part."""
    if h == 0: return '0'
    v = h.valuation(2); u = abs(h) >> v; s = '-' if h < 0 else ''
    if v == 0: return s + str(u)
    return s + ('2' if v == 1 else '2^%d' % v) + ('' if u == 1 else '*%d' % u)

print('\n2. Examples 7.1 and 7.2: H_2, ..., H_9')
for name, rho in (('1+x+x^2', [1,1,1]), ('1+x+x^2+4x^4', [1,1,1,0,4]), ('1+x+x^2+4x^5', [1,1,1,0,0,4]),
                  ('1+x-3x^2-8x^3-8x^4', [1,1,-3,-8,-8]), ('1+x+5x^2', [1,1,5])):
    print('   rho = %s: %s' % (name, ', '.join(show(h) for h in hankel(rho, range(2, 10)))))

print('\n   Example 7.3: rho = 1+x+x^2+4x^9, gamma = r_9 = %s' % r(9))
M = 20                                                   # D_0, ..., D_M
Y.<y> = PowerSeriesRing(GF(2), default_prec=M + 2)
s = r(9)(y/(1 + y)^2); Theta = Y(0)                      # Theta = sum_k gamma^(2^k), then (1.7)
while s != 0 and s.valuation() < M + 2:
    Theta += s; s = s^2
D = 1/(1 + y) + (Theta >> 1); D = [D[i] for i in range(M + 1)]
print('   D_0, ..., D_%d from the generating function: %s' % (M, ','.join(str(d) for d in D)))
ns = [4*i + 5 for i in range(M + 1)]
H = hankel([1,1,1,0,0,0,0,0,0,4], ns)
eq = [n for n, h in zip(ns, H) if h != 0 and h.valuation(2) == n - 1]
ge = [n for n, h in zip(ns, H) if h == 0 or h.valuation(2) >= n]
print('   from the determinants, n <= %d: v_2(H_n) = n-1 for n = %s' % (ns[-1], eq))
print('                                   v_2(H_n) >= n for n = %s' % ge)
assert eq == [4*i + 5 for i in range(M + 1) if D[i] == 1] and sorted(eq + ge) == ns

# ---------------------------------------------------------------- Conjecture 7.6
print('\n3. Conjecture 7.6: rank of r_1, ..., r_d over F_2, d <= %d' % (8*Q))
basis = {}; jumps = []                                   # Gaussian elimination; basis indexed by the degree
for i in range(1, 8*Q + 1):
    h = r(i)
    while h != 0 and h.degree() in basis:
        h += basis[h.degree()]
    if h != 0:
        basis[h.degree()] = h; jumps.append(i)
for q in range(1, Q + 1):
    assert sum(1 for i in jumps if i <= 8*q) == 3*q - 2
print('   the rank of r_1, ..., r_(8q) is 3q-2 for every q with 1 <= q <= %d' % Q)
assert jumps == [2] + [8*q + e for q in range(1, Q) for e in (1, 3, 5)]
print('   the rank increases exactly at d = 2 and at d = 8q+1, 8q+3, 8q+5 (q >= 1)')
print('\nall checks passed')
