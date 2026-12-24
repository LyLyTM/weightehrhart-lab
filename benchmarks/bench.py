"""Benchmark / census tables for weightehrhart-lab (exact, stdlib only).

Run:  python3 -m benchmarks.bench
"""

import itertools
import time

from weightehrhartlab.core import (
    COUNTEREXAMPLE_FORM, COUNTEREXAMPLE_VERTS, box_h_star, census_random,
    classic_h_star, h_star_weighted, parallelepiped_points, psd_failures,
    reeve_simplex, standard_simplex,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Standard simplex: h* = [0, sum l_i^2, (sum l_i)^2, 0, ...]")
    for d in range(1, 7):
        form = tuple(range(1, d + 1))
        print(f"  d={d} l={form} h*={h_star_weighted(standard_simplex(d), form)}")

    table("2. Counterexample in dimension 4 (exact)")
    print(f"  verts={COUNTEREXAMPLE_VERTS}")
    print(f"  classic h*={classic_h_star(COUNTEREXAMPLE_VERTS)}"
          f"  PSD failures={psd_failures(COUNTEREXAMPLE_VERTS)}")
    print(f"  l={COUNTEREXAMPLE_FORM}"
          f"  weighted h*={h_star_weighted(COUNTEREXAMPLE_VERTS, COUNTEREXAMPLE_FORM)}")

    table("3. Random simplex census, PSD of every H_k (exact principal minors)")
    for d, coord, trials, seed in [(2, 6, 1500, 5), (3, 6, 2000, 6),
                                   (4, 6, 2500, 23), (4, 6, 2000, 7),
                                   (5, 4, 800, 9)]:
        r = census_random(d, coord, trials, seed)
        print(f"  d={d} coord<={coord} seed={seed}: checked={r['checked']}"
              f" fail={r['fail_simplices']} by_k={r['by_k']}"
              f" det_fail={r['det_fail']} max|det|={r['max_det']}")

    table("4. Origin as a vertex (d=4) vs general position")
    r = census_random(4, 6, 2000, 8, origin_vertex=True)
    print(f"  origin vertex: checked={r['checked']} fail={r['fail_simplices']}")

    table("5. Reeve-type simplices conv(0,e1,...,e_{d-1},v)")
    for d, vs in [(3, [(1, 1, r) for r in range(1, 41)]),
                  (4, [(1, 1, 1, r) for r in range(1, 61)]
                      + [(1, 2, 3, r) for r in range(1, 41)])]:
        fails = sum(1 for v in vs if psd_failures(reeve_simplex(d, v)))
        print(f"  d={d}: checked={len(vs)} PSD failures={fails}")

    table("6. Boxes (direct enumeration of tP)")
    for sides, form in [((1, 1, 1), (1, 1, 1)), ((2, 2, 2), (1, 2, 3)),
                        ((1, 1, 1, 1), (1, 1, 1, 1)), ((2, 1, 3), (1, -1, 2))]:
        print(f"  box{sides} l={form} h*={box_h_star(sides, form)}")
    neg = 0
    tot = 0
    for sides in [(1, 2, 3), (2, 2, 2), (1, 1, 1, 1)]:
        for form in itertools.product((-1, 0, 1, 2), repeat=len(sides)):
            if all(v == 0 for v in form):
                continue
            tot += 1
            neg += any(v < 0 for v in box_h_star(sides, form))
    print(f"  box form census: {tot} forms, {neg} with a negative coefficient")

    table("7. Translating the counterexample (position vs origin matters)")
    base = COUNTEREXAMPLE_VERTS
    for shift in [(0, 0, 0, 0), (-1, -10, -12, -9), (10, 0, 0, 0),
                  (0, 0, 0, 10), (-5, -5, -5, -5), (5, 5, 5, 5)]:
        vv = [tuple(v[i] + shift[i] for i in range(4)) for v in base]
        print(f"  shift={shift} PSD failures={psd_failures(vv)}"
              f" h*(l)={h_star_weighted(vv, COUNTEREXAMPLE_FORM)}")

    table("8. Affine weight (l.x + c)^2 on the standard simplex: c<0 breaks 3d")
    for d in (3, 4):
        for c in range(-3, 4):
            print(f"  d={d} c={c} h*={h_star_weighted(standard_simplex(d), (1,) * d, c=c)}")

    table("9. Dilating the counterexample mP restores PSD")
    for m in (1, 2, 3):
        vv = [tuple(m * x for x in v) for v in base]
        print(f"  m={m} PSD failures={psd_failures(vv)}"
              f" h*(l)={h_star_weighted(vv, COUNTEREXAMPLE_FORM)}"
              f" classic h*={classic_h_star(vv)}")

    table("10. Parallelepiped heights = classical h*; support of weighted h*")
    pts, det = parallelepiped_points(base)
    print(f"  counterexample: |det|={abs(det)} heights="
          f"{sorted(h for _, h in pts)} classic h*={classic_h_star(base)}")
    print("  weighted h* can be nonzero only in degrees h..h+2 over"
          " parallelepiped heights h")

    print(f"\nTotal: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
