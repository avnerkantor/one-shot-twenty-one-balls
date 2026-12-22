#!/usr/bin/env python3
"""
test_verify_arb.py -- negative controls for verify_arb.py.

A verifier that accepts everything proves nothing. Each case below is a
statement that is false, or is not known to be true, and that lies close
to a statement of Theorems B to E; verify_arb.py must refuse every one
of them. One true statement is included to show that the harness itself
can accept.

usage: python proof/test_verify_arb.py
"""
import copy
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_arb as VA
from flint import ctx

ctx.prec = 600
VA.set_constants()


def attempt(data, plan, pieces, vlo, vhi, N=4, closed=False):
    try:
        VA.verify_rectangle(data, plan, pieces, vlo, vhi, N, "", closed=closed, quiet=True)
        return "accepted"
    except (VA.Fail, VA.Miss) as exc:
        return "refused (%s)" % str(exc).strip(": ")[:90]


def main():
    chain = json.load(open(os.path.join(VA.ROOT, VA.CHAIN)))
    cluster = json.load(open(os.path.join(VA.ROOT, VA.CLUSTER)))
    plan, cplan = VA.plan_of(chain, 600), VA.plan_of(cluster, 600)
    v0 = F(float(chain["v0"]))
    vc = F(float(cluster["v0"]))
    box = [(-F("1e-90"), F("1e-90"))]
    cases = []

    def case(name, expect, *a, **k):
        got = attempt(*a, **k)
        ok = got.startswith(expect)
        cases.append(ok)
        print("  %-66s %s%s" % (name, got, "" if ok else "   UNEXPECTED"), flush=True)

    print("test_verify_arb.py  negative controls, Arb ball arithmetic, 600 bits")
    case("control: chain, V0 in [10, 10.1], box of 1e-90", "accepted",
         chain, plan, box, F(10), F("10.1"))
    case("chain: directions just above the window", "refused",
         chain, plan, [(F("9.0454e-43"), F("9.0456e-43"))], F(10), F("10.1"))
    case("chain: directions just below the window", "refused",
         chain, plan, [(F("-4.3588e-44"), F("-4.3586e-44"))], F(10), F("10.1"))
    case("chain: one direction above the window (phi* + 9.0455e-43)", "refused",
         chain, plan, [(F("9.0455e-43"), F("9.0455e-43") + F("1e-90"))], F(10), F("10.1"))
    case("chain: speeds down to 9.3212, below V_c(phi*)", "refused",
         chain, plan, box, F("9.3212"), F("9.33"))
    case("chain: one speed below V_c(phi*), 9.32127016", "refused",
         chain, plan, box, F("9.32127016"), F("9.32127016") + F("1e-30"))
    p2 = list(plan)
    i = max(k for k, e in enumerate(p2) if e[0] == "pocket")
    p2[i] = ("pocket", p2[i][1], "M-b" if p2[i][2] != "M-b" else "M-t")
    case("chain: last pocket of the plan replaced by another", "refused",
         chain, p2, box, F(10), F("10.1"))
    p3 = [e for k, e in enumerate(plan) if not (e[0] == "wall" and k == max(
        j for j, x in enumerate(plan) if x[0] == "wall"))]
    case("chain: last cushion contact removed from the plan", "refused",
         chain, p3, box, F(10), F("10.1"))
    c2 = copy.deepcopy(chain)
    c2["balls"][10][0] = float(c2["balls"][10][0]) + 1e-12
    case("chain: one ball moved by 1e-12 m", "refused", c2, plan, box, F(10), F("10.1"))
    c3 = copy.deepcopy(chain)
    c3["phi"] = float(c3["phi"]) + 1e-15
    case("chain: direction changed by 1e-15 rad", "refused", c3, plan, box, F(10), F("10.1"))
    case("chain: closed mode, directions above the window", "refused",
         chain, plan, [(F("9.0454e-43"), F("9.0456e-43"))], None, F("9.321315"), closed=True)
    case("cluster: directions phi + [9.15e-4, 3e-3]", "refused",
         cluster, cplan, [(F("9.15e-4"), F("3e-3"))], vc - F("0.01"), vc, N=6)
    case("cluster: directions phi + [-1e-3, -2.5e-5]", "refused",
         cluster, cplan, [(F("-1e-3"), F("-2.5e-5"))], vc - F("0.01"), vc, N=6)
    c4 = copy.deepcopy(cluster)
    c4["balls"][5][1] = float(c4["balls"][5][1]) + 2e-3
    case("cluster: one ball moved by 2 mm", "refused",
         c4, cplan, [(F(0), F("1e-5"))], vc - F("0.001"), vc, N=6)
    cp = list(cplan)
    i = max(k for k, e in enumerate(cp) if e[0] == "wall" and e[1] == "cue")
    cp[i] = ("wall", "cue", "top" if cp[i][2] != "top" else "left")
    case("cluster: last planned cushion of the cue ball replaced", "refused",
         cluster, cp, [(F(0), F("1e-5"))], vc - F("0.001"), vc, N=6)

    def miss_case(name, a, b):
        try:
            VA.miss_interval(chain, plan, F(a), F(b), 4, max_depth=8)
            got = "accepted"
        except (VA.Fail, VA.Miss) as exc:
            got = "refused (%s)" % str(exc).strip(": ")[:90]
        ok = got.startswith("refused")
        cases.append(ok)
        print("  %-66s %s%s" % (name, got, "" if ok else "   UNEXPECTED"), flush=True)

    miss_case("miss claimed on phi* + [9.0454e-43, 1.6e-42] (enters the window)",
              "9.0454e-43", "1.6e-42")
    miss_case("miss claimed on phi* + [-4e-43, -4.3586e-44] (enters the window)",
              "-4e-43", "-4.3586e-44")
    miss_case("miss claimed on phi* + [1e-43, 2e-43] (inside the window)",
              "1e-43", "2e-43")
    print("")
    if all(cases):
        print("ALL CONTROLS BEHAVE: the true statement is accepted, the %d others are refused."
              % (len(cases) - 1))
        return 0
    print("CONTROLS FAILED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
