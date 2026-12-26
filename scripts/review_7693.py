"""Independent finite checks for the PEPS review. All arithmetic is rational."""
from fractions import Fraction as F
from itertools import product
from math import prod


def check_triples():
    # H, V and T denote horizontal, vertical and mixed adjacent edge pairs.
    # Vertical Bell vectors have one free rank in their own four-dimensional sector.
    for column in (-2, -1, 0, 1):
        horizontal = mixed = vertical = 0
        for bits in product((0, 1), repeat=12):
            a, b, c, d, e, f = bits[:6]
            left = b == c == (d if column >= 0 else 0)
            right = d == e == (f if column + 1 >= 0 else 0)
            horizontal += left and right
            mixed += left and bits[6:8] == (0, 0)
            vertical += bits[6:10] == (0,) * 4
        assert horizontal == mixed == vertical == 256
    print("Reference triples: four column positions, all three layouts have rank 256")


def check_row():
    # F = I + u v^T/8192 is a non-normal four-leg shear with (u v^T)^2=0.
    scale = 8192
    u = [1 if (i & 5) in (0, 5) else -1 for i in range(16)]
    v = [1 if (i & 10) in (0, 10) else -1 for i in range(16)]
    assert sum(x*y for x, y in zip(u, v)) == 0 and u != v
    forward = [[scale*(i == j) + u[i]*v[j] for j in range(16)] for i in range(16)]
    inverse = [[scale*(i == j) - u[i]*v[j] for j in range(16)] for i in range(16)]
    assert all(sum(inverse[i][k]*forward[k][j] for k in range(16)) == scale**2*(i == j)
               for i, j in product(range(16), repeat=2))
    # Arbitrary output functionals and arbitrary vertical superpositions.
    # Contract F after conjugated prefix units. Evaluate the two sides by distinct path sums.
    tests = 0
    for n in range(1, 9):
        for trial in range(5):
            columns = []
            for site in range(n):
                bra = [(trial + 3*site + j*j) % 13 - 6 for j in range(16)]
                vertical = [(5*trial + site + j) % 7 - 3 for j in range(4)]
                columns.append([sum(bra[a]*forward[a][4*b+c]*vertical[c]
                                    for a in range(16) for c in range(4)) for b in range(4)])
            for x, y in [(0, 1), (1, 0)]:
                lhs = rhs = F()
                for inside in product((0, 1), repeat=n-1):
                    for start in (x, y):
                        seq = (start, *inside, y)
                        pairs = [2*a+b for a, b in zip(seq, seq[1:])]
                        power = sum(1 if b == 3 else 2*j + 3 if b == 1 else 0
                                    for j, b in enumerate(pairs))
                        weight = F(1, 64**power)
                        if start == x:
                            lhs += weight * prod(columns[i][b] for i, b in enumerate(pairs))
                            continue
                        for j in range(1, n+1):
                            if pairs[j-1] != 3*y:
                                break
                            image = [3*x]*(j-1) + [2*x+y] + pairs[j:]
                            rhs += weight * F(1, 64**(j-1+2*y)) * prod(
                                columns[i][b] for i, b in enumerate(image))
                assert lhs == rhs
                tests += 1
    print(f"Non-normal shear: {tests} row identities passed through width eight")


def transpose(a):
    return [list(r) for r in zip(*a)]


def multiply(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in transpose(b)] for r in a]


def det(a):
    return a[0][0]*a[1][1] - a[1][0]*a[0][1]


def check_compressions():
    # B^{-1} = I + delta times the 3x3 nilpotent shift. Its error norm equals delta.
    # X is a non-isometric 3 by 2 embedding; G=X*X, S=X*BX.
    tests = 0
    for k in range(1, 32):
        t = F(k, 32)
        b = [[1, -t, t*t], [0, 1, -t], [0, 0, 1]]
        for i, j in product((-2, 0, 1, 3), repeat=2):
            x = [[1, 1], [0, 1], [i, j]]
            g = multiply(transpose(x), x)
            s = multiply(transpose(x), multiply(b, x))
            assert F(det(g))/(1+t)**2 <= abs(det(s)) <= F(det(g))/(1-t)**2
            inv = [[F(g[1][1], det(g)), F(-g[0][1], det(g))],
                   [F(-g[1][0], det(g)), F(g[0][0], det(g))]]
            h = multiply(transpose(s), multiply(inv, s))
            for sign in (-1, 1):
                m = [[sign * (h[r][c] - g[r][c] / (1+sign*t)**2)
                      for c in range(2)] for r in range(2)]
                assert min(m[0][0], m[1][1], det(m)) >= 0
            tests += 1
    print(f"Accretive compression: {tests} non-normal singular and determinant bounds passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_triples()
    check_row()
    check_compressions()
