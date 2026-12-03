"""Summary table of the lattice enumeration (PART2 section 3): per configuration and K.C, the numbers of
candidate classes (summed over all admissible labellings), known ones, those proved not effective, and those
left open, with the realisation types of the open ones.  Input: cand_<CONFIG>_d4_p2.json and cand_<CONFIG>_d3_p4.json (regenerate with enumerate.py).
Output: enumeration_summary.json, enumeration_d3_exhaustive.json and stdout.
"""
import collections
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    out = {}
    for name in ["7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h"]:
        R = json.load(open(os.path.join(HERE, f"cand_{name}_d4_p2.json")))
        tab = collections.defaultdict(lambda: collections.Counter())
        opentypes = collections.defaultdict(collections.Counter)
        for r in R:
            for c in r["candidates"]:
                key = c["d"]
                if c["known"]:
                    tab[key]["known"] += 1
                elif c["decision"] == "not effective":
                    tab[key]["not effective"] += 1
                else:
                    tab[key]["open"] += 1
                    opentypes[key][c["decision"]] += 1
        out[name] = {"labellings": len(R),
                     "by_KC": {str(k): dict(v) for k, v in sorted(tab.items())},
                     "open_types": {str(k): dict(v) for k, v in sorted(opentypes.items())}}
        print(name, len(R), "labellings;",
              "; ".join(f"K.C={k}: {dict(v)}" for k, v in sorted(tab.items())))
        for k, v in sorted(opentypes.items()):
            print("    open at K.C =", k, dict(v))
    json.dump(out, open(os.path.join(HERE, "enumeration_summary.json"), "w"), indent=1)
    # K.C <= 3, all arithmetic genera (p_a <= 4 by Hodge index)
    ex = {}
    for name in ["7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h"]:
        R = json.load(open(os.path.join(HERE, f"cand_{name}_d3_p4.json")))
        tab = collections.Counter()
        types = collections.Counter()
        for r in R:
            for c in r["candidates"]:
                st = "known" if c["known"] else ("ne" if c["decision"] == "not effective" else "open")
                tab[(c["d"], c["pa"], st)] += 1
                if st == "open":
                    types[(c["d"], c["decision"])] += 1
        ex[name] = {f"d{d}": {p: (tab[(d, p, "known")], tab[(d, p, "ne")], tab[(d, p, "open")]) for p in range(5)}
                    for d in (1, 2, 3)}
        ex[name]["open_types"] = {str(k): v for k, v in types.items()}
        print(name, "K.C = 3 open by p_a:", [ex[name]["d3"][p][2] for p in range(5)])
    json.dump(ex, open(os.path.join(HERE, "enumeration_d3_exhaustive.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
