# generates benchmark LPs in MPS format
import random, sys, os

def write_mps(path, name, rows, cols, obj, sense):
    # rows: list of (name, type 'L'/'G'/'E', rhs); cols: list of (name, {row: val}, lb, ub)
    with open(path, 'w') as f:
        f.write(f"NAME {name}\n")
        if sense == 'max':
            f.write("OBJSENSE\n    MAX\n")
        f.write("ROWS\n N  OBJ\n")
        for rn, t, _ in rows:
            f.write(f" {t}  {rn}\n")
        f.write("COLUMNS\n")
        for (cn, entries, lb, ub), c in zip(cols, obj):
            if c != 0:
                f.write(f"    {cn}  OBJ  {c:.12g}\n")
            for r, v in entries.items():
                f.write(f"    {cn}  {rows[r][0]}  {v:.12g}\n")
        f.write("RHS\n")
        for rn, t, rhs in rows:
            if rhs != 0:
                f.write(f"    RHS  {rn}  {rhs:.12g}\n")
        f.write("BOUNDS\n")
        for cn, entries, lb, ub in cols:
            if lb != 0:
                f.write(f" LO BND  {cn}  {lb:.12g}\n")
            if ub is not None:
                f.write(f" UP BND  {cn}  {ub:.12g}\n")
        f.write("ENDATA\n")

def transport(m, n, seed):
    rnd = random.Random(seed)
    supply = [rnd.randint(50, 150) for _ in range(m)]
    tot = sum(supply)
    demand = [tot // n] * n
    demand[-1] += tot - sum(demand)
    rows = [(f"S{i}", 'L', supply[i]) for i in range(m)] + [(f"D{j}", 'G', demand[j]) for j in range(n)]
    cols, obj = [], []
    for i in range(m):
        for j in range(n):
            cols.append((f"x{i}_{j}", {i: 1.0, m + j: 1.0}, 0, None))
            obj.append(rnd.randint(1, 100))
    return rows, cols, obj, 'min'

def random_lp(m, n, nzpercol, seed):
    rnd = random.Random(seed)
    x0 = [rnd.uniform(0, 10) for _ in range(n)]
    entries = []
    act = [0.0] * m
    for j in range(n):
        e = {}
        for _ in range(nzpercol):
            r = rnd.randrange(m)
            v = round(rnd.uniform(-10, 10), 3)
            if v != 0:
                e[r] = v
        for r, v in e.items():
            act[r] += v * x0[j]
        entries.append(e)
    rows = []
    for i in range(m):
        t = rnd.choice(['L', 'G', 'L'])
        rows.append((f"R{i}", t, round(act[i] + (5 if t == 'L' else -5), 4)))
    cols = [(f"C{j}", entries[j], 0, round(rnd.uniform(10, 50), 2)) for j in range(n)]
    obj = [round(rnd.uniform(-5, 5), 3) for _ in range(n)]
    return rows, cols, obj, 'max'

def setcover(m, n, seed):
    rnd = random.Random(seed)
    rows = [(f"E{i}", 'G', 1) for i in range(m)]
    cols, obj = [], []
    covered = set()
    for j in range(n):
        k = rnd.randint(2, 12)
        e = {r: 1.0 for r in rnd.sample(range(m), k)}
        covered |= set(e)
        cols.append((f"S{j}", e, 0, 1))
        obj.append(rnd.randint(1, 20))
    for i in range(m):
        if i not in covered:
            cols[0][1][i] = 1.0
    return rows, cols, obj, 'min'

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
write_mps(f"{out}/transport120.mps", "TRANS", *transport(120, 120, 1))
write_mps(f"{out}/random2k.mps", "RAND2K", *random_lp(2000, 4000, 5, 2))
write_mps(f"{out}/random4k.mps", "RAND4K", *random_lp(4000, 8000, 4, 3))
write_mps(f"{out}/setcover.mps", "SETCOV", *setcover(3000, 12000, 4))
