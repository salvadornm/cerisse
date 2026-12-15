"""Generate one watertight, outward-oriented cylinder for both cases (SI)."""
from math import cos, sin, tau, hypot
from pathlib import Path


def facet(stream, a, b, c):
    u = [j-i for i, j in zip(a, b)]
    v = [j-i for i, j in zip(a, c)]
    n = [u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3)]
    print("  facet normal", *(t/hypot(*n) for t in n), file=stream)
    print("    outer loop", file=stream)
    for vertex in (a, b, c):
        print("      vertex", *vertex, file=stream)
    print("    endloop\n  endfacet", file=stream)


def cylinder(stream, count=128):
    # Caps beyond the domain and its ghost cells leave x boundaries to AMReX.
    left, right = -0.1, 0.85
    ring = [(0.05*cos(tau*i/count), 0.05*sin(tau*i/count)) for i in range(count)]
    print("solid pipe", file=stream)
    for p, q in zip(ring, ring[1:] + ring[:1]):
        a, b = (left, *p), (left, *q)
        c, d = (right, *p), (right, *q)
        facet(stream, a, b, d)
        facet(stream, a, d, c)
        facet(stream, (left, 0, 0), b, a)
        facet(stream, (right, 0, 0), c, d)
    print("endsolid pipe", file=stream)


if __name__ == "__main__":
    with Path(__file__).with_name("pipe.stl").open("w") as stream:
        cylinder(stream)
