"""Merge the quintic GV tables into data/x5_gv.json (T[g][d-1], None = unknown; g <= 99, d <= 44).
Sources: data/one-parameter/GVTables_X5.m of the repository (complete for d <= 29, genus <= 99) and data/quintic_gv_g83_d44.csv
(exact HAE through genus 83, degrees <= 44). Zeros above the Castelnuovo bound are filled in."""
import json, csv, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
t = open(os.path.join(HERE, '..', '..', '..', 'data', 'one-parameter', 'GVTables_X5.m')).read()
body = t[t.find('GVTab = {') + 8:]
rows, depth, cur = [], 0, ''
for ch in body:
    if ch == '{':
        depth += 1; cur = ''; continue
    if ch == '}':
        depth -= 1
        if depth == 0: break
        rows.append([int(x) for x in cur.replace('\n', '').split(',') if x.strip()]); continue
    if depth == 2: cur += ch
G, D = 99, 44
T = [[None] * D for g in range(G + 1)]
for g, r in enumerate(rows):
    for d, n in enumerate(r): T[g][d] = n
for row in csv.DictReader(open(os.path.join(HERE, 'data', 'quintic_gv_g83_d44.csv'))):
    g, d, n = int(row['genus']), int(row['degree']), int(row['gv'])
    if T[g][d - 1] is not None: assert T[g][d - 1] == n, (g, d)
    else: T[g][d - 1] = n
def gC(d): return 1 + (math.floor(2 * d * d / 15 + d / 3) if d < 5 else math.floor(d * d / 10 + d / 2))
for d in range(1, D + 1):
    for g in range(G + 1):
        if g > gC(d):
            assert T[g][d - 1] in (None, 0), (g, d)
            T[g][d - 1] = 0
json.dump(T, open(os.path.join(HERE, 'data', 'x5_gv.json'), 'w'))
if __name__ == '__main__':
    print(len(rows), 'genus rows from GVTables_X5.m;', 'first unknown genus per degree:',
          {d: next((g for g in range(G + 1) if T[g][d - 1] is None), None) for d in range(28, 45)})
