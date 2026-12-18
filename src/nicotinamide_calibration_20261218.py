"""Read-only Lambda 650 import for the 18 Dec nicotinamide calibration."""
import csv
import os
from pathlib import Path
import re
import struct

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RAW = ROOT / "实验" / "261218"
OUT = ROOT / "data" / "processed"
STEM = "20261218_烟酰胺标定_262nm"
# Concentration identities confirmed by the experimenter, not inferred from A.
SAMPLES = [(10,37939), (20,37938), (40,37937), (80,37936),
           (100,37941), (200,37934), (400,37933)]
UV_GRID = list(range(347, 176, -5))


def read_scan(path):
    # WinLab appends a non-tabular footer after the numeric rows.
    lines = path.read_bytes().split(b"\x00", 1)[0].decode("utf-8-sig").splitlines()
    if lines[1].strip() != "nm,A":
        raise ValueError(f"Unexpected units in {path}")
    rows = [tuple(map(float, line.split(","))) for line in lines[2:] if line.strip()]
    if [r[0] for r in rows] != UV_GRID:
        raise ValueError(f"Unexpected wavelength grid in {path}")
    values = dict(rows)
    raw = path.with_suffix(".sp").read_bytes()
    clock = re.search(rb"dec 18 (\d\d:\d\d:\d\d) 2026 ", raw.lower())
    # This batch's 35-double data block. Check the native values against
    # the displayed CSV precision before using the 4-decimal CSV readings.
    marker = bytes.fromhex("7c8b1e010000167518010000")
    if raw.count(marker) != 1 or not clock:
        raise ValueError(f"Missing data block or timestamp in {path}")
    native = struct.unpack_from("<35d", raw, raw.index(marker) + len(marker))
    np.testing.assert_allclose(native, list(values.values()), atol=0.00005001, rtol=0)
    return clock.group(1).decode(), values


def plot(x, y, k, b, r2):
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": True, "axes.spines.right": True,
        "axes.linewidth": 0.8, "axes.labelweight": "bold",
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    })
    fig = plt.figure(figsize=(89/25.4, 72/25.4), facecolor="white")
    ax = fig.add_axes([0.158, 0.168, 0.816, 0.785])
    ax.set(xlim=(0, 425), ylim=(0, 1.4), xticks=np.arange(0, 401, 100),
           yticks=np.arange(0, 1.41, 0.2))
    ax.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(25))
    ax.yaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.1))
    ax.tick_params(which="major", direction="out", length=3.3, width=0.75, pad=3)
    ax.tick_params(which="minor", direction="out", length=1.8, width=0.55)
    ax.set_xlabel("Nicotinamide concentration (μM)", fontsize=9.5, labelpad=4)
    ax.set_ylabel("Absorbance at 262 nm", fontsize=9.5, labelpad=5)
    ax.scatter(x, y, s=13, marker="s", color="black", linewidths=0, zorder=3)
    ax.plot([x[0], x[-1]], [k*x[0]+b, k*x[-1]+b], color="black", lw=0.75)
    sign = "−" if b < 0 else "+"
    ax.text(0.073, 0.866, f"$A$ = {k:.8f}$C$ {sign} {abs(b):.6f}",
            fontsize=8.5, transform=ax.transAxes)
    ax.text(0.073, 0.773, f"$R^2$ = {r2:.6f}", fontsize=8.5, transform=ax.transAxes)
    fig.canvas.draw()
    file = OUT / "figures" / STEM
    fig.savefig(file.with_suffix(".pdf"))
    fig.savefig(file.with_suffix(".svg"))
    fig.savefig(file.with_suffix(".png"), dpi=600)
    fig.savefig(file.with_suffix(".tiff"), dpi=600, pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)


def main():
    scans = sorted(RAW.glob("*.csv"))
    base, = [p for p in scans if "基线" in p.name]
    records = [(base, *read_scan(base))]
    for _, num in SAMPLES:
        path, = [p for p in scans if p.name.startswith(f"Sample{num}.")]
        records.append((path, *read_scan(path)))
    if len(scans) != len(records):
        raise ValueError("Unassigned CSV. Review identities before fitting.")
    x = np.array([c for c, _ in SAMPLES], dtype=float)
    y = np.array([v[262] for _, _, v in records[1:]])
    k, b = np.linalg.lstsq(np.column_stack((x, np.ones_like(x))), y, rcond=None)[0]
    fitted = k*x + b
    resid = y - fitted
    r2 = 1 - resid @ resid / ((y-y.mean()) @ (y-y.mean()))
    calc = (y-b)/k
    with (OUT / (STEM+".csv")).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["序号","文件名","创建时间_GMT+8","类型","标称浓度_μM","A262_仪器导出",
                         "纳入拟合","A262_拟合","残差_实测减拟合","回算浓度_μM","回算相对偏差_pct",
                         "A257","A267","A342","斜率_每μM","截距","R2"])
        for i, (path, time, v) in enumerate(records):
            j = i-1
            stats = ["否","","","",""] if i == 0 else [
                "是", f"{fitted[j]:.8f}", f"{resid[j]:.8f}", f"{calc[j]:.5f}",
                f"{100*(calc[j]/x[j]-1):.4f}"]
            writer.writerow([i+1,path.name,time,"仪器基线修正" if not i else "标准液",
                             "" if not i else int(x[j]),f"{v[262]:.4f}", *stats,
                             *[f"{v[w]:.4f}" for w in (257,267,342)],
                             *([f"{k:.12f}",f"{b:.12f}",f"{r2:.12f}"] if i else ["","",""])])
    print(f"{len(records)} scans, {len(x)} standards, k={k:.12f}, b={b:.12f}, R2={r2:.12f}")
    print("Local maxima (247 to 277 nm):",
          [max(range(247,278,5), key=v.get) for _, _, v in records[1:]])
    plot(x,y,k,b,r2)


if __name__ == "__main__":
    main()
