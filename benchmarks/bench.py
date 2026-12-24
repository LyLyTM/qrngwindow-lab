"""Benchmark tables for qrngwindow-lab.  Run: python3 -m benchmarks.bench"""

from fractions import Fraction as F

from qrngwindowlab.core import (
    REJECT, AdaptivePolicy, FixedPolicy, OraclePolicy, phat_dist,
    safe_output, schedule_constant, schedule_drift, schedule_oscillate,
    schedule_step, simulate, window_stats,
)

LADDER = [(16, 16), (32, 32), (64, 64)]


def pct(x):
    return f"{100 * float(x):.2f}%"


def show(name, pol, sched):
    r = simulate(pol, sched)
    print(f"  {name:<28} acc={float(r['accepted']):8.2f} "
          f"rate={float(r['accepted'] / r['consumed']):.4f} "
          f"flagged={float(r['flagged']):6.3f} "
          f"excess={float(r['excess']):7.2f} "
          f"consumed={float(r['consumed']):7.1f}")
    return r


def het_prob(w, p1, p2, tau):
    return sum(pa * pb for a, pa in phat_dist(w, p1)
               for b, pb in phat_dist(w, p2) if abs(a - b) > tau)


def main():
    print("Table 1: safe output length floor(n*H), exact 2^m p^n <= 1")
    for p in [F(1, 2), F(9, 16), F(5, 8), F(3, 4), F(7, 8), F(15, 16)]:
        row = [safe_output(n, p) for n in (16, 32, 64, 128)]
        print(f"  p={str(p):>6}  " + "  ".join(f"n={n}:{m}" for n, m in
                                               zip((16, 32, 64, 128), row)))

    print("\nTable 2: stationary p=3/4, no correction: flag prob -> 1/2 "
          "as W grows; optimal base correction c* ~ sqrt(W)")
    for w in (8, 16, 32, 64, 128, 256):
        acc, flag, _ = window_stats(w, w, F(3, 4), F(3, 4), 0)
        best_acc, best_c = max(
            ((window_stats(w, w, F(3, 4), F(3, 4), c)[0], c)
             for c in range(25)), key=lambda t: t[0])
        best_flag = window_stats(w, w, F(3, 4), F(3, 4), best_c)[1]
        print(f"  W={w:>4} safe={safe_output(w, F(3, 4)):>4} "
              f"flag(c=0)={pct(flag)} acc(c=0)={float(acc):7.2f} "
              f"c*={best_c:>3} acc(c*)={float(best_acc):7.2f} "
              f"flag(c*)={pct(best_flag)}")

    print("\nTable 3: base correction sweep, W=64 stationary p=3/4 "
          "vs stale estimate (obs p=1/2, ext p=3/4)")
    for c in range(0, 20, 2):
        a, f, _ = window_stats(64, 64, F(3, 4), F(3, 4), c)
        a2, f2, e2 = window_stats(64, 64, F(1, 2), F(3, 4), c)
        print(f"  c={c:>3} stat acc={float(a):6.2f} flag={pct(f)} | "
              f"stale acc={float(a2):5.2f} flag={pct(f2)} "
              f"excess={float(e2):6.2f}")

    print("\nTable 4: heterogeneity index D=|p_hat1-p_hat2|, W=64: "
          "false alarm vs detection")
    for tau in [F(1, 32), F(1, 16), F(1, 8), F(3, 16), F(1, 4)]:
        print(f"  tau={str(tau):>5} false={pct(het_prob(64, F(3,4), F(3,4), tau))} "
              f"detect 1/2->3/4={pct(het_prob(64, F(1,2), F(3,4), tau))} "
              f"detect 5/8->3/4={pct(het_prob(64, F(5,8), F(3,4), tau))}")

    step = schedule_step(F(1, 2), F(3, 4), at=6, steps=12, lag=1)
    print("\nTable 5: step change p 1/2->3/4 at step 6/12, obs lag 1, "
          "base c0=6")
    show("fixed64", FixedPolicy(64, 64, base=6), step)
    show("switch only", AdaptivePolicy(LADDER, F(1, 16), base=6), step)
    show("correction +8 only", AdaptivePolicy(LADDER, F(1, 16), base=6,
                                              correction=8, switch=False),
         step)
    show("switch + correction +8", AdaptivePolicy(LADDER, F(1, 16), base=6,
                                                  correction=8), step)
    show("switch + reject", AdaptivePolicy(LADDER, F(1, 16), base=6,
                                           correction=REJECT), step)
    show("oracle64", OraclePolicy(64), step)

    stat = schedule_constant(F(3, 4), 12)
    print("\nTable 6: stationary p=3/4: adaptive false-alarm cost")
    show("fixed64", FixedPolicy(64, 64, base=6), stat)
    show("switch only", AdaptivePolicy(LADDER, F(1, 16), base=6), stat)
    show("switch + correction +8", AdaptivePolicy(LADDER, F(1, 16), base=6,
                                                  correction=8), stat)
    show("switch+corr tau=1/8", AdaptivePolicy(LADDER, F(1, 8), base=6,
                                               correction=8), stat)
    show("oracle64", OraclePolicy(64), stat)

    print("\nTable 7: tau sweep (switch + correction +8), step vs stationary")
    for tau in [F(1, 64), F(1, 32), F(1, 16), F(1, 8), F(1, 4)]:
        pol = lambda: AdaptivePolicy(LADDER, tau, base=6, correction=8)
        print(f" tau={tau}")
        show("  step", pol(), step)
        show("  stationary", pol(), stat)

    print("\nTable 8: drift 1/2->3/4 and oscillation period 2")
    for name, sched in [("drift", schedule_drift(F(1, 2), F(3, 4), 12)),
                        ("oscillate", schedule_oscillate(F(1, 2), F(3, 4),
                                                         2, 12))]:
        print(f" {name}")
        show("  fixed64", FixedPolicy(64, 64, base=6), sched)
        show("  switch + correction +8",
             AdaptivePolicy(LADDER, F(1, 16), base=6, correction=8), sched)
        show("  oracle64", OraclePolicy(64), sched)

    print("\nTable 9: observation lag after step change (detection delay)")
    for lag in (0, 1, 2, 3):
        sched = schedule_step(F(1, 2), F(3, 4), at=6, steps=12, lag=lag)
        print(f" lag={lag}")
        show("  fixed64", FixedPolicy(64, 64, base=6), sched)
        show("  switch + correction +8",
             AdaptivePolicy(LADDER, F(1, 16), base=6, correction=8), sched)


if __name__ == "__main__":
    main()
