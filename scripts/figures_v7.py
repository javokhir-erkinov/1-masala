"""Figures 1-7 and D.1-D.3 of the article (numbering of the submitted text), drawn with scripts/figures.py.

The figure functions of scripts/figures.py (and through it the figure modules of experiments/) are called; no
number is computed and no data are changed. The axes are placed by the layout of the figure modules, as in the
submitted article (not in the fixed boxes AXES_BOX of scripts/figures.py). Changed in memory only:
  * PNG 1000 dpi (scripts/figures.py writes 600 dpi), PDF with TrueType fonts (no Type 3 fonts);
  * no author, program or library name in the metadata of the PDF and PNG files;
  * the drawings are written into a temporary folder and copied as Figure_1 ... Figure_7, Figure_D1 ... Figure_D3
    (with <name>_sources.json and <name>_data.csv) in the order of configs/bounds30.json E.order.

Usage: python scripts/figures_v7.py [--out DIR]          (default results/figures)
Written: <out>/Figure_<N>.png, .pdf, _sources.json, _data.csv and <out>/figures_v7.json (PNG SHA-256, wall time).
"""
import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "figures"
if "--out" in sys.argv:
    OUT = Path(sys.argv[sys.argv.index("--out") + 1]).resolve()
argv, sys.argv = sys.argv, sys.argv[:1]                 # scripts/figures.py reads --out at import
sys.path.insert(0, str(ROOT / "scripts"))
import figures as FG  # noqa: E402
sys.argv = argv
import matplotlib  # noqa: E402
import matplotlib.figure  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

CFG_PATH = ROOT / "configs" / "bounds30.json"
ORDER = json.loads(CFG_PATH.read_text(encoding="utf-8"))["E"]["order"]
DPI = 1000
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
_orig_savefig = matplotlib.figure.Figure.savefig


def _savefig(self, fname, *a, **kw):
    s = str(fname)
    if s.endswith(".png"):
        kw["dpi"] = DPI
        kw["metadata"] = {"Software": None}
    elif s.endswith(".pdf"):
        kw["metadata"] = {"Creator": None, "Producer": None, "CreationDate": None, "Author": None, "Title": None,
                          "Subject": None, "Keywords": None}
    return _orig_savefig(self, fname, *a, **kw)


matplotlib.figure.Figure.savefig = _savefig


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        FG.OUT = FG.FC.FIG = FG.K23.OUT = FG.FK.OUT = work
        for new, name in ORDER.items():
            t1 = time.time()
            fig, note, extra, used = FG.FC.build(name, "en")      # the layout of the article: no fixed axes box
            FG.FC.save(fig, name, "en", note, extra, used)
            plt.close("all")
            for src, dst in ((f"{name}_en.png", f"{new}.png"), (f"{name}_en.pdf", f"{new}.pdf"),
                             (f"{name}_data.csv", f"{new}_data.csv")):
                if (work / src).exists():
                    shutil.copyfile(work / src, OUT / dst)
            man = json.loads((work / f"{name}_en_sources.json").read_text(encoding="utf-8"))
            man.update({"figure": new, "drawing": name, "png_dpi": DPI, "pdf_fonttype": 42,
                        "script_v7": "scripts/figures_v7.py", "script_v7_sha256": FG.sha(__file__)})
            (OUT / f"{new}_sources.json").write_text(json.dumps(FG.FC.X.jsonable(man), indent=1, ensure_ascii=False),
                                                     encoding="utf-8")
            res[new] = {"drawing": name, "png_sha256": FG.sha(OUT / f"{new}.png"), "seconds": round(time.time() - t1, 1)}
            print(new, name, res[new]["seconds"], "s", flush=True)
    out = {"script": "scripts/figures_v7.py", "figures": res, "wall_time_s": round(time.time() - t0, 1),
           "versions": {"python": sys.version.split()[0], "matplotlib": matplotlib.__version__}}
    (OUT / "figures_v7.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"{len(res)} figures -> {OUT}, {out['wall_time_s']} s")


if __name__ == "__main__":
    main()
