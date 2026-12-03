"""Converts the computed results (JSON) to CSV tables.
Run: python vositalar/json_csv.py [folder]   (default: natijalar/json)
Output: natijalar_csv/json/<file>__<inner path>.csv. Lists of equal length become the columns of one
table; a list of records (e.g. variants) is written as rows, and the time series inside them
are written to a "long" table together with the variant parameters; a multi-dimensional array is written
with indices i0, i1, ...; single numbers go to <file>__skalyarlar.csv."""
import csv, glob, json, os, sys
import numpy as np

PAPKA = os.path.join("natijalar_csv", "json")


def skalyar(v):
    return v is None or isinstance(v, (int, float, str, bool))


def yoz(nom, sarlavha, qatorlar):
    os.makedirs(PAPKA, exist_ok=True)
    yol = os.path.join(PAPKA, nom + ".csv")
    with open(yol, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f); w.writerow(sarlavha); w.writerows(qatorlar)


def tekis(d, old=""):
    """Single values and short lists of a dict into one row (column name = path)."""
    r = {}
    for k, v in d.items():
        n = f"{old}{k}"
        if skalyar(v):
            r[n] = v
        elif isinstance(v, list) and all(skalyar(x) for x in v) and len(v) <= 8:
            for i, x in enumerate(v):
                r[f"{n}_{i}"] = x
        elif isinstance(v, dict) and all(skalyar(x) for x in v.values()):
            r.update(tekis(v, n + "."))
    return r


def ustunlar(d):
    """Groups the long one-dimensional lists of a dict by length."""
    g = {}
    for k, v in d.items():
        if isinstance(v, list) and len(v) > 8 and all(isinstance(x, (int, float)) or x is None for x in v):
            g.setdefault(len(v), {})[k] = v
    return g


def massiv(nom, k, v, sk):
    a = np.asarray(v, dtype=float)
    if a.ndim >= 2:
        q = [list(ix) + [a[ix]] for ix in np.ndindex(a.shape)]
        yoz(f"{nom}__{k}", [f"i{j}" for j in range(a.ndim)] + [k], q)
        return True
    return False


def yur(o, nom, sk, yol=""):
    if isinstance(o, dict):
        for k, v in o.items():
            if skalyar(v):
                sk.append([yol + k, v])
        for L, g in ustunlar(o).items():
            n = f"{nom}__{yol.replace('.', '_')}{'_'.join(g)[:40]}"
            yoz(n, list(g), list(zip(*g.values())))
        for k, v in o.items():
            p = f"{yol}{k}"
            if isinstance(v, list) and v and all(skalyar(x) for x in v) and len(v) <= 8:
                sk.append([p, ";".join(str(x) for x in v)])
            elif isinstance(v, list) and v and isinstance(v[0], list):
                try:
                    massiv(nom, p.replace(".", "_"), v, sk)
                except (ValueError, TypeError):
                    pass
            elif isinstance(v, (dict, list)) and not (isinstance(v, list) and all(skalyar(x) for x in v)):
                yur(v, nom, sk, p + ".")
    elif isinstance(o, list) and o and all(isinstance(x, dict) for x in o):
        id_ = [tekis(x) for x in o]
        kal = sorted({k for r in id_ for k in r}, key=lambda k: list(id_[0]).index(k) if k in id_[0] else 999)
        yoz(f"{nom}__{yol.replace('.', '_')}yozuvlar".replace("__yozuvlar", "__yozuvlar"), ["№"] + kal,
            [[i] + [r.get(k, "") for k in kal] for i, r in enumerate(id_)])
        # long series inside every record: long table
        ichki = {}
        for i, x in enumerate(o):
            for k, v in x.items():
                if isinstance(v, dict):
                    for L, g in ustunlar(v).items():
                        ichki.setdefault(k, []).append((i, g))
                elif isinstance(v, list) and v and isinstance(v[0], dict):
                    for j, y in enumerate(v):
                        ichki.setdefault(k, []).append((i, {0: {kk: [vv] for kk, vv in tekis(y).items()}}))
            for L, g in ustunlar(x).items():
                ichki.setdefault("qatorlar", []).append((i, g))
        for k, lst in ichki.items():
            kal = []
            for _, g in lst:
                for gg in g.values():
                    for c in gg:
                        if c not in kal:
                            kal.append(c)
            q = []
            for i, g in lst:
                for gg in g.values():
                    n = len(next(iter(gg.values())))
                    for t in range(n):
                        q.append([i] + [gg[c][t] if c in gg else "" for c in kal])
            yoz(f"{nom}__{yol.replace('.', '_')}{k}", ["№"] + kal, q)
    elif isinstance(o, list) and o and isinstance(o[0], list):
        massiv(nom, yol.rstrip(".") or "qiymat", o, sk)


if __name__ == "__main__":
    ildiz = sys.argv[1] if len(sys.argv) > 1 else os.path.join("natijalar", "json")
    for f in sorted(glob.glob(os.path.join(ildiz, "**", "*.json"), recursive=True)):
        nom = os.path.splitext(os.path.basename(f))[0]
        sk = []
        yur(json.load(open(f, encoding="utf-8")), nom, sk)
        if sk:
            yoz(f"{nom}__skalyarlar", ["kalit", "qiymat"], sk)
        print("CSV:", f)
