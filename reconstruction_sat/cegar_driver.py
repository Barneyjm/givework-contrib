#!/usr/bin/env python3
"""
cegar_driver.py - CEGAR loop around the phase-1 DIMACS encoding.

Loop:
  1. solve the current CNF with an external DIMACS solver (cadical/minisat/kissat),
  2. read the model back into labelled graphs (G,H) via the .map.json sidecar,
  3. check EXACTLY, out of solver, with verify_pair.common_card_count + networkx.is_isomorphic:
       - if G !~ H and common cards == n  -> genuine counterexample, stop and print,
       - else the model is spurious -> append a blocking clause and re-solve.

Blocking clause (current, simple): negate the exact (G,H) edge assignment. This blocks one
labelled pair per iteration -- correct but weak. IMPROVEMENT (documented, not yet implemented):
block the whole nauty isomorphism class of the spurious (G,H) so isomorphic relabellings are
killed in one clause, which is what makes CEGAR converge at useful n.

Requires: python3, networkx, and a solver binary on PATH. NOT executed by the author.
"""
import sys, os, json, subprocess, argparse, itertools
import networkx as nx
import verify_pair


def read_model(solver_out):
    truthy = set()
    sat = None
    for line in solver_out.splitlines():
        if line.startswith("s "):
            sat = "SATISFIABLE" in line
        if line.startswith("v "):
            for tok in line[2:].split():
                lit = int(tok)
                if lit == 0:
                    continue
                if lit > 0:
                    truthy.add(lit)
    return sat, truthy


def model_to_graphs(varmap, truthy):
    n = varmap["n"]
    G = nx.Graph(); G.add_nodes_from(range(n))
    H = nx.Graph(); H.add_nodes_from(range(n))
    for key, var in varmap["g"].items():
        a, b = map(int, key.split("_"))
        if var in truthy:
            G.add_edge(a, b)
    for key, var in varmap["h"].items():
        a, b = map(int, key.split("_"))
        if var in truthy:
            H.add_edge(a, b)
    return G, H


def block_clause(varmap, truthy):
    lits = []
    for group in ("g", "h"):
        for _, var in varmap[group].items():
            lits.append(-var if var in truthy else var)
    return lits


def append_clause(cnf_path, clause):
    with open(cnf_path) as f:
        lines = f.read().splitlines()
    header = lines[0].split()
    nvars, nclauses = int(header[2]), int(header[3])
    lines[0] = "p cnf %d %d" % (nvars, nclauses + 1)
    lines.append(" ".join(map(str, clause)) + " 0")
    with open(cnf_path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cnf")
    ap.add_argument("mapjson")
    ap.add_argument("--solver", default="cadical")
    ap.add_argument("--max-iters", type=int, default=100000)
    args = ap.parse_args()
    varmap = json.load(open(args.mapjson))
    n = varmap["n"]
    for it in range(args.max_iters):
        proc = subprocess.run([args.solver, args.cnf], capture_output=True, text=True)
        sat, truthy = read_model(proc.stdout)
        if sat is False:
            print("UNSAT after %d refinements: class is reconstructible under the encoded conditions at n=%d." % (it, n))
            return 0
        if sat is None:
            print("solver did not report status; stdout follows:\n" + proc.stdout)
            return 2
        G, H = model_to_graphs(varmap, truthy)
        iso = nx.is_isomorphic(G, H)
        common, _ = verify_pair.common_card_count(G, H)
        if not iso and common == n:
            print("COUNTEREXAMPLE at iter %d: non-isomorphic hypomorphic pair." % it)
            print("G edges:", sorted(G.edges()))
            print("H edges:", sorted(H.edges()))
            return 0
        print("iter %d: spurious (iso=%s, common=%d/%d) -> blocking" % (it, iso, common, n))
        append_clause(args.cnf, block_clause(varmap, truthy))
    print("iteration cap reached without resolution")
    return 3


if __name__ == "__main__":
    sys.exit(main())
