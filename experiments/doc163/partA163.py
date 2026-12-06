"""Doc 163 part A (originator: Shawn Dykes): advance test of the registered excess rule R1/R2 on new sectors
(criteria163.json, commit 6b98502, pushed before this code). Free, local."""
import sys, os, json, time, math, pickle
os.environ.setdefault("WORK162", "/workspace/sam3-163-work")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "doc162")); sys.path.insert(0, os.path.join(HERE, "..", "doc162", "addendum1"))
import sectors162 as S
import explain162a1 as X
import numpy as np
PROG = "/workspace/sam3-163-progress.txt"; S.PROG = PROG; S.AL.PROG = PROG
AL = S.AL; WORK = S.WORK
NEW = [(14, 0), (16, 0), (18, 0), (0, 14), (0, 16), (0, 18), (12, 2), (14, 2), (10, 4), (2, 12)]
SAT = [1, 6, 15, 20, 15, 6]


def r1(p, q):
    if p >= 4 and q >= 2: return SAT
    if p == 2 and q >= 2: return [1, 6, 13, 16, 13, 6]
    if p == 0 and q >= 2: return [1, 2, 5, 8, 5, 2]
    if p >= 4 and q == 0: return [1, 4, 9, 12, 9, 4]
    return None


def r2(p, q, homs, r):
    if homs == SAT: return 3
    if (p, q) == (2, 0) or ((p, q) == (0, 0) and abs(r + 3) < 1e-9): return 0
    return 1


def find_op(p, q):
    for w in (WORK, "/workspace/sam3-13-work", "/workspace/sam3-137e-work"):
        fn = os.path.join(w, f"irr_{p}_{q}.pkl")
        if os.path.exists(fn): return fn
    return None


def test_sector(p, q, control=False):
    fn = find_op(p, q)
    if fn is None: return dict(pq=[p, q], status="NOT_BUILT")
    rec = pickle.load(open(fn, "rb"))
    if "b" not in rec: return dict(pq=[p, q], status="NO_INVARIANT", swap=list(rec["swap"]))
    X.W162 = os.path.dirname(fn)
    row = X.e4_row(p, q)
    homs = [len(rec["b"][k]) for k in range(6)]
    op = X.op_of(p, q); ev = AL.finite_eigs(op); roots = X.roots_of(op)
    eig_ok = bool(ev) and all(min(abs(complex(a, b) - z) for z in roots) < 1e-6 for a, b in ev) and all(min(abs(complex(a, b) - z) for a, b in ev) < 1e-6 for z in roots)
    cons = {}
    if "cas_formula" in rec:
        cons = dict(cas=abs(rec["cas"] - rec["cas_formula"]) < 1e-8, dd=rec["dd"] < 1e-10, orth=rec["orth"] < 1e-10, bracket=max(rec["bracket_check"]) < 1e-10,
                    sv_gap=(rec.get("sv_gap") is None) or rec["sv_gap"]["min_kept_sv"] / max(rec["sv_gap"]["max_dropped_sv"], 1e-300) > 1e5)
    out = dict(pq=[p, q], dim=rec["dim"], homs=homs, r1_pred=r1(p, q), r1_ok=(r1(p, q) is None or homs == r1(p, q)), swap=list(rec["swap"]),
               gauge_rank=row["gauge_rank"], finite_eigs=ev, eig_ok=eig_ok, consistency=cons, roots=[])
    for ent in row["roots"]:
        pred = r2(p, q, homs, ent["root"]); grey = ent["grey1"] or ent["grey2"] or ent["excess1"] != ent["excess2"]
        lab = "GREY" if grey else ("PASS" if ent["excess1"] == pred else "FAIL")
        out["roots"].append(dict(ent, predicted=pred, label=lab, teeth=ent["kernel_at_shift"] == row["gauge_rank"]))
    labs = [x["label"] for x in out["roots"]]
    out["status"] = "FAIL" if "FAIL" in labs else ("GREY" if "GREY" in labs else ("PASS" if out["r1_ok"] else "R1_FAIL"))
    S.checkpoint(f"doc163 A {'control ' if control else ''}({p},{q}): homs={homs} r1_ok={out['r1_ok']} roots=" +
                 "; ".join(f"{x['root']:.4f} e={x['excess1']}/{x['excess2']} pred={x['predicted']} {x['label']}" for x in out["roots"]) +
                 f" eig_ok={eig_ok} cons={cons} status={out['status']}")
    return out


def main(cmd, *a):
    fn = os.path.join(HERE, "resultsA163.json"); res = json.load(open(fn)) if os.path.exists(fn) else {"sectors": {}, "controls": {}}
    if cmd == "build": S.stage_build(int(a[0]), int(a[1]))
    elif cmd == "test":
        p, q = int(a[0]), int(a[1]); res["sectors"][str((p, q))] = test_sector(p, q)
    elif cmd == "controls":
        for p, q in ((4, 8), (0, 2), (2, 0)): res["controls"][str((p, q))] = test_sector(p, q, control=True)
    json.dump(res, open(fn, "w"), indent=1, default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])
