#!/usr/bin/env python3
"""Exact dihedral orbit and boundary graph enumeration for viable zero sets of C9."""
from itertools import combinations

N=9

def independent(Z):
    Z=set(Z)
    return all(((i+1)%N not in Z) for i in Z)

def rot(Z,k): return frozenset((i+k)%N for i in Z)
def refl(Z): return frozenset((-i)%N for i in Z)
def orbit(Z):
    Z=frozenset(Z)
    return frozenset([rot(Z,k) for k in range(N)] + [rot(refl(Z),k) for k in range(N)])
def canonical(Z): return min(tuple(sorted(x)) for x in orbit(Z))
def gapword(Z):
    Z=sorted(Z)
    if not Z: return ()
    gaps=[]
    for i,a in enumerate(Z):
        b=Z[(i+1)%len(Z)] + (N if i==len(Z)-1 else 0)
        gaps.append(b-a)
    # canonical dihedral word
    words=[]
    m=len(gaps)
    for g in (gaps, list(reversed(gaps))):
        words += [tuple(g[k:]+g[:k]) for k in range(m)]
    return min(words)

allZ=[]
for m in range(0,5):
    for Z in combinations(range(N),m):
        if independent(Z): allZ.append(frozenset(Z))
classes={}
for Z in allZ:
    classes.setdefault(canonical(Z),[]).append(Z)
expected={
    (): (),
    (0,): (9,),
    (0,2): (2,7),
    (0,3): (3,6),
    (0,4): (4,5),
    (0,2,4): (2,2,5),
    (0,2,5): (2,3,4),
    (0,3,6): (3,3,3),
    (0,2,4,6): (2,2,2,3),
}
# Empty plus 8 nonempty? Full support and 8 zero orbits = 9 total.
assert len(classes)==9, (len(classes), classes.keys())
actual={k:gapword(k) for k in classes}
assert actual==expected, (actual,expected)

# Boundary graph: add one zero while staying independent, modulo dihedral action.
graph={k:set() for k in classes}
for k, members in classes.items():
    for Z in members:
        for j in range(N):
            if j not in Z and independent(set(Z)|{j}):
                graph[k].add(canonical(set(Z)|{j}))
expected_graph={
    (): {(0,)},
    (0,): {(0,2),(0,3),(0,4)},
    (0,2): {(0,2,4),(0,2,5)},
    (0,3): {(0,2,5),(0,3,6)},
    (0,4): {(0,2,4),(0,2,5)},
    (0,2,4): {(0,2,4,6)},
    (0,2,5): {(0,2,4,6)},
    (0,3,6): set(),
    (0,2,4,6): set(),
}
assert graph==expected_graph, (graph,expected_graph)

print('[OK] C9 viable zero sets have exactly 9 dihedral orbits (including empty/full support).')
for k in sorted(classes, key=lambda z:(len(z),z)):
    print(f'  Z={str(k or "empty"):>12} gap={actual[k] or "full"} size={len(classes[k])} children={sorted(graph[k])}')
print('[OK] Boundary graph is exact and terminates at (3,3,3) and (2,2,2,3).')
print('DONE-SUPPORT-ORBITS')
