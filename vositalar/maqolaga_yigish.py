"""Collects the figures and tables of the article, with their article numbers, in one folder.
Run: python vositalar/maqolaga_yigish.py [en]
Output: natijalar/maqola_uchun/ (Rasm_1.png ... Rasm_7.png, jadval_*.csv, jadvallar.md, royxat.txt).
A missing figure is marked "YO'Q" (missing) in the list."""
import os, shutil, sys

EN = "en" in sys.argv[1:]
q = "_en" if EN else ""
P = os.path.join("natijalar", "maqola_uchun")
os.makedirs(P, exist_ok=True)
rasmlar = [
    (1, "natijalar/sxemalar/rasm1_sxema" + ("" if EN else "_uz") + ".png", "uch qatlamli tizim sxemasi", "t0_sxema.py"),
    (2, f"natijalar/grafiklar/t4_dalem{q}.png", "Dalem tajribasi", "t4_dalem.py"),
    (3, f"natijalar/2D/t10_K_maydonlar{q}.png", "filtratsiya koeffitsiyentlari maydonlari", "t10_maydonlar_profil.py"),
    (4, f"natijalar/grafiklar/t6_qalin_ajratuvchi{q}.png", "qalin gilli ajratuvchilar: pasayish va suv manbalari", "t6_qalin_ajratuvchi.py"),
    (5, f"natijalar/2D/t10_pasayish_xarita{q}.png", "bir yildan keyingi pasayish xaritalari", "t10_maydonlar_profil.py"),
    (6, f"natijalar/grafiklar/t10_ajratuvchi_profil{q}.png", "1-ajratuvchi ichidagi profil va oqimlar", "t10_maydonlar_profil.py"),
    (7, f"natijalar/grafiklar/t12_sath_kechikishi{q}.png", "bosimsiz qatlam sathining kechikishi", "t12_sath_kechikishi.py"),
]
royxat = []
for n, yol, nom, skript in rasmlar:
    if os.path.exists(yol):
        shutil.copy2(yol, os.path.join(P, f"Rasm_{n}{q}.png"))
        royxat.append(f"{n}-rasm: {nom} <- {yol} ({skript})")
    else:
        royxat.append(f"{n}-rasm: YO'Q {yol} (avval tajribalar/{skript})")
J = os.path.join("natijalar", "jadvallar")
if os.path.isdir(J):
    for f in sorted(os.listdir(J)):
        if not f.endswith((".csv", ".md")):
            continue
        shutil.copy2(os.path.join(J, f), os.path.join(P, f))
        royxat.append(f"jadval: {f}")
else:
    royxat.append("jadvallar: YO'Q (avval python vositalar/jadvallar.py)")
open(os.path.join(P, "royxat.txt"), "w", encoding="utf-8").write("\n".join(royxat) + "\n")
print("\n".join(royxat))
