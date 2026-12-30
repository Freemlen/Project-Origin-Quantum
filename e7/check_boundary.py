"""Verify the explicit E7 protocols and all 3969 averaged entries.
Python 3.9+, standard library only. Run python3 check_boundary.py.

The two Bob pairs are encoded from senahimenohoshi, V21, witness_v21.json.
Source revision 770743fd23ee9aef21a9d9fd3913be62836c8d5a.
See NOTICE.txt for provenance and license. Alice is reconstructed by row.
This short program proves achievability only. For the upper bound use verify_e7.cpp.
"""
from fractions import Fraction
from itertools import combinations, product

BOB = (
    (0x03203B3E5C240282, 0x769A469F17B51FA0),
    (0x421FF80002DDC07F, 0x401C479DD2BFC800),
)
I = range(63)


def check(test):
    if not test:
        raise ArithmeticError("Certificate mismatch")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


R = [tuple(2 * ((k == v) - (k == u)) for k in range(8))
     for u, v in combinations(range(8), 2)]
R += [tuple(1 if k == 7 or k in tri else -1 for k in range(8))
      for tri in combinations(range(7), 3)]
check(len(R) == 63 and all(dot(x, x) == 8 and sum(x) == 0 for x in R))
check(all(dot(x, y) % 4 == 0 for x, y in product(R, repeat=2)))
H = [[dot(x, y) // 4 for y in R] for x in R]  # 2G
S = [[H[i][j] - 2 * (i == j) for j in I] for i in I]
check(all(dot(H[i], H[j]) == 18 * H[i][j] for i, j in product(I, repeat=2)))
check(sum(dot(a, b) for a, b in zip(S, H)) == 2016)
heights = [sum(row) // 2 for row in H]
check(all(sum(row) % 2 == 0 for row in H))
print("Heights 1..17:", *[heights.count(i) for i in range(1, 18)])
check(sum(heights) == 399 and sum(max(0, t-7) for t in heights) == 89)


def endpoint(pair, prefer_positive):
    words = [[1 - 2 * ((mask >> i) & 1) for i in I] for mask in pair]
    E, forced, ties = [], [], []
    for i in I:
        # Row alternatives are (score, diagonal entry, message, Alice sign).
        choices = [(s * dot(S[i], word), s * word[i], j, s)
                   for j, word in enumerate(words) for s in (-1, 1)]
        best = max(t[0] for t in choices)
        opt = [t for t in choices if t[0] == best]
        possible = {t[1] for t in opt}
        if possible == {-1}:
            forced.append(i)
        if len(possible) == 2:
            ties.append(i)
        _, _, msg, out = (max if prefer_positive else min)(opt)
        E.append([out * sign for sign in words[msg]])
    T = sum(dot(row, s) for row, s in zip(E, S))
    D = sum(E[i][i] for i in I)
    print("D =", D, "T =", T, "forced negative", forced, "ties", ties)
    check(T == 1000)
    check((D, forced, ties) == ((63, [], [19]) if prefer_positive
                                else (57, [22, 57], [58])))
    return E


A = endpoint(BOB[0], True)
B = endpoint(BOB[1], False)
index = {tuple(sign * x for x in r): (i, sign)
         for i, r in enumerate(R) for sign in (-1, 1)}
check(len(index) == 126)
moves = []
for r, row in zip(R, H):
    action = [index[tuple(u - c * v for u, v in zip(y, r))]
              for y, c in zip(R, row)]
    check(len({i for i, _ in action}) == 63)
    moves.append(action)

# Each orbit is a connected component of a graph of ordered pairs.
# A negative circuit pairs opposite contributions in the group average.
unseen = set(product(I, repeat=2))
sizes = []
verified = 0
while unseen:
    first = min(unseen)
    signs = {first: 1}
    queue = [first]
    odd = False
    for i, j in queue:
        for move in moves:
            x, a = move[i]
            y, b = move[j]
            sign = a * b * signs[i, j]
            if (x, y) not in signs:
                queue.append((x, y))
                signs[x, y] = sign
            elif signs[x, y] != sign:
                odd = True
    sizes.append((len(queue), odd))
    means = [Fraction(0) if odd else
             Fraction(sum(signs[i, j] * table[i][j] for i, j in queue), len(queue))
             for table in (A, B)]
    for i, j in queue:
        unseen.remove((i, j))
        x, y = [signs[i, j] * mean for mean in means]
        check(x == (1 if i == j else Fraction(125 * H[i][j], 252)))
        check(y == (Fraction(19, 21) if i == j else Fraction(125 * H[i][j], 252)))
        check((11 * x + y) / 12 == Fraction(125 * H[i][j], 252))
        verified += 1
check(sorted(sizes) == [(63, False), (1890, True), (2016, False)])
check(verified == 3969)
print("Ordered pair orbits (size, negative circuit):", sorted(sizes))
print("PASS: 3969 entries of (125/126) G. White-noise simulation at p = 1/126.")

