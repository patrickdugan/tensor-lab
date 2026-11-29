"""CPU-only matched-target QPU04 challenger. No service or hardware calls.

Input JSON: {"b":7,"initial":[...],"final":[...],"gates":[["cx",0,1],...]}
The maps are logical-to-physical permutations on the frozen seven-node graph.
Accept only a phase-preserving match to the incumbent approximate unitary.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

PARENT = Path(__file__).resolve().parent.parent / "qft01"
sys.path.insert(0, str(PARENT))
from recursive import simulate
from radial_qft import radial_matrix
from selective import core, bound
from route_dp import index
from qpu04_design import EDGES, ORDERS

B = 7
D = 1 << B
ROUTED_CX_INCUMBENT = 199
MATCH_TOL = 1e-10


def permutation(x):
    if type(x) is not list or len(x) != B or any(type(v) is not int for v in x):
        raise ValueError("invalid permutation")
    if sorted(x) != list(range(B)):
        raise ValueError("invalid permutation")
    return x


def wire(w):
    if type(w) is not int or not 0 <= w < B:
        raise ValueError("invalid wire")
    return w


def angle(a):
    if type(a) not in (float, int) or not math.isfinite(a) or abs(a) > 1e6:
        raise ValueError("invalid angle")
    return float(a)


def validated(gates):
    if type(gates) is not list or len(gates) > 10000:
        raise ValueError("invalid circuit or gate budget")
    out = []
    for g in gates:
        if type(g) is not list or not g or type(g[0]) is not str:
            raise ValueError("invalid gate")
        op = g[0]
        if op == "phase" and len(g) == 2:
            out.append((op, angle(g[1])))
        elif op in ("x", "h", "t", "tdg") and len(g) == 2:
            out.append((op, wire(g[1])))
        elif op in ("ry", "rz", "p") and len(g) == 3:
            out.append((op, wire(g[1]), angle(g[2])))
        elif op == "cx" and len(g) == 3:
            a, z = wire(g[1]), wire(g[2])
            if a == z or (a, z) not in EDGES and (z, a) not in EDGES:
                raise ValueError("nonadjacent or self-controlled CX")
            out.append((op, a, z))
        else:
            raise ValueError("unknown gate or arity")
    return out


def score(candidate):
    if type(candidate) is not dict or candidate.get("b") != B:
        raise ValueError("expected b=7")
    if set(candidate) != {"b", "initial", "final", "gates"}:
        raise ValueError("unexpected keys")
    initial = permutation(candidate["initial"])
    final = permutation(candidate["final"])
    gates = validated(candidate["gates"])
    I = np.eye(D, dtype=complex)
    # The exact incumbent arm D, including its fixed truncation and phase.
    ref = simulate(core(B, "commutator", "rev", level_orders=ORDERS), B, I)
    exact = radial_matrix(D - 1)
    u = simulate(gates, B, I[:, index(B, initial)])[index(B, final), :]
    match = float(np.linalg.norm(u - ref, ord=2))
    err = float(np.linalg.norm(u - exact, ord=2))
    unitarity = float(np.max(np.abs(u.conj().T @ u - I)))
    count = sum(g[0] == "cx" for g in gates)
    accepted = match <= MATCH_TOL and err <= bound(B) + MATCH_TOL and unitarity <= MATCH_TOL
    return dict(scope="OFFLINE_MATCHED_QPU04_TARGET", b=B, columns=D,
                matched_operator_error=match, exact_shell_operator_error=err,
                incumbent_exact_shell_error=float(np.linalg.norm(ref-exact, ord=2)),
                analytic_bound=float(bound(B)), unitarity_error=unitarity,
                routed_cx=count, incumbent_routed_cx=ROUTED_CX_INCUMBENT,
                accepted=accepted, improves_routed_cx=accepted and count < ROUTED_CX_INCUMBENT)


def self_test():
    # Recreate the actual routed incumbent from the frozen design. This may take
    # longer than evaluating a candidate; it never contacts a backend.
    from qpu04_design import regenerate
    design = json.loads((PARENT / "qpu04_b7_r0.json").read_text())
    _, routed, _ = regenerate(design)["D"]
    candidate = dict(b=B, initial=list(routed["initial"]), final=list(routed["final"]),
                     gates=[list(g) for g in routed["gates"]])
    result = score(candidate)
    assert result["accepted"] and result["routed_cx"] == ROUTED_CX_INCUMBENT
    assert not score({**candidate, "gates": candidate["gates"] + [["phase", .01]]})["accepted"]
    assert not score({**candidate, "gates": []})["accepted"]
    try:
        score({**candidate, "gates": [["cx", 0, 6]]})
    except ValueError:
        pass
    else:
        raise AssertionError("invalid edge accepted")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", nargs="?", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test == bool(args.candidate):
        parser.error("supply a candidate file or --self-test")
    result = self_test() if args.self_test else score(json.loads(args.candidate.read_text()))
    print(json.dumps(result, indent=2))
    sys.exit(0 if result["accepted"] else 1)
