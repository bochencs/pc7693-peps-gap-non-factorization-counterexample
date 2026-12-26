"""Small exact tests for the PC-7693 construction. All bond normalizations cancel."""
from fractions import Fraction as Q
from itertools import product

bits = (0, 1)
q = Q(1, 4096)


def weight(column, left, right):
    if right == 0:
        return Q(1)
    if left == 1:
        return q
    return q ** (1 + 2 * max(0, column))


def check_constants():
    perturbation = 2 * Q(1, 256) + Q(1, 256) ** 2
    assert perturbation + perturbation / (1 - perturbation) < Q(1, 32)
    assert q == Q(1, 64) ** 2
    assert 1 - 12 * (Q(1, 64) + Q(1, 32)) == Q(7, 16)
    a = 2 * q / (1 - 2 * Q(1, 64))
    b = 2 / (1 - 2 * Q(1, 64))
    assert (a, b, a*b) == (Q(1, 1984), Q(64, 31), Q(1, 961))
    assert (1 - a*b) / (1 + a*b) == Q(480, 481)


def check_bonds():
    for i in range(-4, 12):
        for a, c in product(bits, repeat=2):
            weights = [weight(i, a, b) * weight(i + 1, b, c) for b in bits]
            ref = 0 if i < 0 else c
            assert weights[1 - ref] <= q * weights[ref]
        for a, d in product(bits, repeat=2):
            # Exhaust the four interior physical bits at fixed outer endpoints.
            count = 0
            for b1, b2, c1, c2 in product(bits, repeat=4):
                if b1 == b2 == (0 if i < 0 else c1) and c1 == c2 == (0 if i+1 < 0 else d):
                    count += 1
            assert count == 1
            # Direct trace of the product of the two true horizontal ground projectors.
            # Only b1=b2 and c1=c2 contribute. The common line contributes exactly 1.
            table = [[weight(i, a, b)*weight(i+1, b, c)*weight(i+2, c, d)
                      for c in bits] for b in bits]
            trace = sum(table[b][c] ** 2 / (sum(table[b]) * sum(row[c] for row in table))
                        for b, c in product(bits, repeat=2))
            assert 0 <= trace - 1 <= (2 * Q(1, 64)) ** 2


def check_transfers():
    row = [[Q(1), Q(0)], [Q(0), Q(1)]]
    for n in range(1, 65):
        row = [[sum(row[x][b]*weight(n, b, y) for b in bits) for y in bits] for x in bits]
        assert row[0][1] <= Q(1, 1984) ** 2 * row[1][1]
        assert row[1][0] <= Q(64, 31) ** 2 * row[0][0]
        ratio = row[0][0] * row[1][1] / (row[0][1] * row[1][0])
        assert ratio >= (1 - q)**2 / q**2


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(a*b for a, b in zip(row, column)) for column in columns] for row in left]


def check_coupled_row():
    # F = I + all-ones/4096, up to a common scalar. Retain all virtual and physical labels.
    size = 16
    k = 4096
    indices = range(size)
    forward = [[k*(i == j) + 1 for j in indices] for i in indices]
    reverse = [[(k+size)*(i == j) - 1 for j in indices] for i in indices]
    denom = k*(k+size)
    identity = [[denom*(i == j) for j in indices] for i in indices]
    assert multiply(forward, reverse) == identity

    def matrix_unit(target, source):
        # Label horizontal pairs by 0=00, 1=01, 2=10, 3=11. Last two bits are vertical.
        unit = [[int(i//4 == target and j//4 == source and i%4 == j%4) for j in indices]
                for i in indices]
        return multiply(forward, multiply(unit, reverse))

    for updown1, updown2 in product(range(4), repeat=2):
        maps = {}
        for x, y in product(bits, repeat=2):
            # Direct sum over the one internal bond. Overall multiplier k^2 * 64^8.
            terms = []
            for middle in bits:
                w = weight(1, x, middle)*weight(2, middle, y)
                power = (w.denominator.bit_length() - 1) // 12
                assert q**power == w
                terms.append((64**(8-power), 4*(2*x+middle)+updown1, 4*(2*middle+y)+updown2))
            maps[x, y] = [[sum(scale*forward[i][a]*forward[j][b] for scale, a, b in terms)
                           for j in indices] for i in indices]
        for x, y in [(0, 1), (1, 0)]:
            src = 3*y
            changed = 2*x+y
            one_site = multiply(matrix_unit(changed, src), maps[y, y])
            two_sites = multiply(matrix_unit(3*x, src), maps[y, y])
            two_sites = multiply(two_sites, list(zip(*matrix_unit(changed, src))))
            for i, j in product(indices, repeat=2):
                assert maps[x, y][i][j]*denom**2*64**(1+2*y) == (
                    64*denom*one_site[i][j] + two_sites[i][j])


def check_compressions():
    # Non-Hermitian left and right factors with off-diagonal exterior blocks.
    left = [[(7*i + 3*j) % 11 + 70*(i == j) for j in range(4)] for i in range(4)]
    right = [[(2*i + 5*j) % 13 - 80*(i == j) for j in range(4)] for i in range(4)]
    labels = list(product(bits, repeat=3))
    full_left = [[left[2*x+z][2*u+w]*(y == v) for u, w, v in labels] for x, z, y in labels]
    full_right = [[right[2*z+y][2*w+v]*(x == u) for u, w, v in labels] for x, z, y in labels]
    full = multiply(full_right, full_left)
    determinants = {}
    for x, y in product(bits, repeat=2):
        block = [[full[4*x+2*z+y][4*x+2*w+y] for w in bits] for z in bits]
        determinants[x, y] = block[0][0]*block[1][1] - block[0][1]*block[1][0]
    assert determinants[0, 0]*determinants[1, 1] == determinants[1, 0]*determinants[0, 1] != 0


if __name__ == "__main__":
    for check in (check_constants, check_bonds, check_transfers, check_coupled_row,
                  check_compressions):
        check()
        print(check.__name__, "passed")
