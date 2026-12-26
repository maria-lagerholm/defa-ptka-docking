import math


def centroid(points):
    count = len(points)
    return [sum(p[k] for p in points) / count for k in range(3)]


def shift(points, origin):
    return [[p[k] - origin[k] for k in range(3)] for p in points]


def jacobi(matrix, sweeps=100):
    size = len(matrix)
    a = [row[:] for row in matrix]
    v = [[1.0 if i == j else 0.0 for j in range(size)]
         for i in range(size)]
    for _ in range(sweeps):
        off = 0.0
        for i in range(size):
            for j in range(i + 1, size):
                off += a[i][j] ** 2
        if off < 1e-20:
            break
        for p in range(size):
            for q in range(p + 1, size):
                if abs(a[p][q]) < 1e-18:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                sign = 1.0 if theta >= 0 else -1.0
                t = sign / (abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(size):
                    akp = a[k][p]
                    akq = a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(size):
                    apk = a[p][k]
                    aqk = a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(size):
                    vkp = v[k][p]
                    vkq = v[k][q]
                    v[k][p] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    values = [a[i][i] for i in range(size)]
    return values, v


def rotation(mobile, reference):
    s = [[0.0] * 3 for _ in range(3)]
    for m, r in zip(mobile, reference):
        for i in range(3):
            for j in range(3):
                s[i][j] += m[i] * r[j]
    sxx, sxy, sxz = s[0]
    syx, syy, syz = s[1]
    szx, szy, szz = s[2]
    k = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    values, vectors = jacobi(k)
    best = values.index(max(values))
    q = [vectors[i][best] for i in range(4)]
    norm = math.sqrt(sum(x * x for x in q))
    w, x, y, z = [x / norm for x in q]
    return [
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z),
         2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z),
         2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x),
         1 - 2 * (x * x + y * y)],
    ]


def turn(rot, point):
    return [sum(rot[i][k] * point[k] for k in range(3)) for i in range(3)]


def fit(mobile, reference):
    origin = centroid(mobile)
    target = centroid(reference)
    rot = rotation(shift(mobile, origin), shift(reference, target))
    return rot, origin, target


def place(point, rot, origin, target):
    moved = turn(rot, [point[k] - origin[k] for k in range(3)])
    return [moved[k] + target[k] for k in range(3)]


def rmsd(mobile, reference, rot, origin, target):
    total = 0.0
    for m, r in zip(mobile, reference):
        total += math.dist(place(m, rot, origin, target), r) ** 2
    return math.sqrt(total / len(mobile))
