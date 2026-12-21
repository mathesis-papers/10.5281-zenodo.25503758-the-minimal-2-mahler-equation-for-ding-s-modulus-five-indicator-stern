"""Exact determinant checks for the modulus-five series. Run with Python 3.8+."""
from fractions import Fraction
from math import prod

def determinant(rows):
    a = [list(map(Fraction, row)) for row in rows]
    sign = 1
    for i in range(len(a)):
        k = next((k for k in range(i, len(a)) if a[k][i]), None)
        if k is None:
            return 0
        if i != k:
            a[i], a[k] = a[k], a[i]
            sign *= -1
        for j in range(i + 1, len(a)):
            ratio = a[j][i] / a[i][i]
            if ratio:
                a[j] = [u - ratio * v for u, v in zip(a[j], a[i])]
    value = sign * prod(row[i] for i, row in enumerate(a))
    assert value.denominator == 1
    return int(value)

def block(r):
    return 1 + 2 * (r % 5)

def digit(bit):
    m = [[0]*12 for _ in range(12)]
    if bit:
        m[block(1)][0] = m[block(1)+1][0] = 1
    else:
        m[0][0] = 1
    m[11][11] = 1 + bit
    for r in range(5):
        j = block(r)
        if bit:
            i = 11 if r == 4 else block(r * pow(1+r, -1, 5))
            m[i][j] = m[i][j+1] = 1
            if i != 11:
                m[i+1][j+1] = 1
        else:
            i = block(r+1)
            m[i][j] = m[i+1][j] = m[i+1][j+1] = 1
    return m

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

even, odd = digit(0), digit(1)
c = [0] + [1,0]*5 + [1]
a = [0,1]
for k in range(2,4097):
    j = k//2
    a.append(a[j] + (a[j+(a[j]%5 != 0)] if k%2 else 0))
vectors = [[1]+[0]*11]
for n in range(1,4096):
    u,v = a[n:n+2]
    row = [0]*12
    if u%5:
        j = block(v*pow(u,-1,5))
        row[j:j+2] = [u,v]
    else:
        row[11] = u
    vectors.append(row)
for n,row in enumerate(vectors):
    assert dot(c,row) == a[n]
    assert row == [dot(b,vectors[n//2]) for b in (even,odd)[n%2]]
indices = list(range(17)) + [18,20,21,23,24,25,32]
test = [vectors[i] + (vectors[i-1] if i else [0]*12) for i in indices]
print("Digit states and outputs agree for 0 <= n <= 4095.")
print("det M(0), det C =", determinant(even), determinant(test))
assert (determinant(even),determinant(test)) == (1,976562500)

def pencil(z):
    return [[(u+z*v)%101 for u,v in zip(row,col)] for row,col in zip(even,odd)]

obs = [c]
z = 2
for level in range(12):
    columns = list(zip(*pencil(z)))
    obs = [[dot(row,col)%101 for col in columns] for row in obs] + [c]
    z = z*z%101
    if level == 10:
        d = determinant(obs)%101
        e = determinant(pencil(z))%101
        print("Modulo 101, det O_11(2), 2^2048, det M(2^2048) =",d,z,e)
        assert (d,z,e) == (53,25,26)
minors = [(-1)**i * determinant(obs[:i]+obs[i+1:])%101 for i in range(13)]
assert all(dot(minors,col)%101 == 0 for col in zip(*obs))
assert minors == [3,100,99,13,84,17,64,86,19,49,29,60,65]
print("Signed minors at 2 modulo 101 =", *minors)
