"""
Guard-ring şekil testi: kaynak 28x28 alanını aydınlattığında (±2.52 cm)
merkez 24x24 bölgenin profili değişiyor mu?

Mutlak eV/source değerleri kaynak alanı farklı olduğu için doğrudan
karşılaştırılmaz. İki yol kullanılır:
  (a) Şekil: her harita kendi ortalamasına bölünür.
  (b) Birim fluence: geniş kaynak değerleri alan oranıyla çarpılır,
      A_geniş/A_dar = (5.04/4.32)^2 = 1.3611 (kaynak yoğunluğu aynı olur).

Kullanım (Verification_v3 dizininde): python analyze_guardwide.py
Çıktılar: analysis/guardwide/
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import analyze_v3 as A

OUT = os.path.join(A.OUT, "guardwide")
AREA_RATIO = (2 * 2.52) ** 2 / (2 * 2.16) ** 2

SP = {
    "flood_1M_s1": A.STATEPOINTS["OLD_flood_1M_s1"],
    "flood_1M_s2": A.STATEPOINTS["flood_1M_s2"],
    "guard_1M_s1": A.STATEPOINTS["OLD_guard_1M_s1"],
    "guard_1M_s2": A.STATEPOINTS["guard_1M_s2"],
    "guardwide_1M_s1": "Verification_v3/runs/guardwide_1M_s1/statepoint.100.h5",
    "guardwide_1M_s2": "Verification_v3/runs/guardwide_1M_s2/statepoint.100.h5",
}
EDGE = (A.ROW == 0) | (A.ROW == 23) | (A.COL == 0) | (A.COL == 23)
CORNER = np.isin(A.ROW, [0, 23]) & np.isin(A.COL, [0, 23])
CENTER = A.R < 10


def main():
    os.makedirs(OUT, exist_ok=True)
    d = {k: A.load(os.path.join(A.FS, v)) for k, v in SP.items()}
    # birim fluence ölçeğine getirilmiş kopyalar
    f = {}
    for k, v in d.items():
        s = AREA_RATIO if k.startswith("guardwide") else 1.0
        f[k] = dict(v, m=v["m"] * s, s=v["s"] * s)

    lines = []
    pr = lambda x="": (print(x), lines.append(x))  # noqa: E731

    pr("=" * 78)
    pr("GUARD-RING ŞEKİL TESTİ — merkez 24x24 tally, 511 keV, 1M geçmiş")
    pr(f"Alan oranı (geniş/dar kaynak) = {AREA_RATIO:.4f}")
    pr("=" * 78)
    pr(f"{'koşu':17s}{'seed':>5s}{'ham ort.':>10s}{'birim-fl. ort.':>16s}"
       f"{'CV%':>7s}{'kenar/ort':>11s}{'köşe/ort':>10s}{'iç-dış (yp)':>16s}"
       f"{'leakage':>10s}")
    summ = {}
    for k in SP:
        m, s = d[k]["m"], d[k]["s"]
        mu = m.mean()
        io = A.inner_outer(m, s)
        summ[k] = dict(seed=d[k]["seed"], raw_mean=mu,
                       fluence_mean=f[k]["m"].mean(),
                       fluence_mean_sd=np.sqrt((f[k]["s"] ** 2).sum()) / m.size,
                       cv=100 * m.std(ddof=1) / mu,
                       edge_norm=m[EDGE].mean() / mu,
                       edge_norm_sd=np.sqrt((s[EDGE] ** 2).sum()) / EDGE.sum() / mu,
                       corner_norm=m[CORNER].mean() / mu,
                       inner_outer_pp=io[2], inner_outer_pp_sd=io[3],
                       leak=d[k]["leak"])
        S = summ[k]
        pr(f"{k:17s}{S['seed']:>5d}{mu:>10.3f}{S['fluence_mean']:>9.3f}±{S['fluence_mean_sd']:.3f}"
           f"{S['cv']:>7.3f}{S['edge_norm']:>7.4f}±{S['edge_norm_sd']:.4f}"
           f"{S['corner_norm']:>9.4f}{S['inner_outer_pp']:>9.2f}±{S['inner_outer_pp_sd']:.2f}"
           f"{S['leak']:>10.5f}")

    pr(); pr("RADYAL PROFİL (kendi ortalamasına normalize)")
    keys = list(SP)
    pr(f"{'r (mm)':10s}{'n':>4s}" + "".join(f"{k:>18s}" for k in keys))
    rp = {k: A.radial(d[k]["m"], d[k]["s"]) for k in keys}
    for j in range(len(A.RBINS) - 1):
        a, b, n = rp[keys[0]][j][:3]
        row = f"{a:>2.0f}–{min(b, 30):<4.0f}   {n:>4d}"
        for k in keys:
            mu = d[k]["m"].mean()
            row += f"   {rp[k][j][3]/mu:.4f}±{rp[k][j][4]/mu:.4f}"
        pr(row)

    pr(); pr("BİRİM FLUENCE'TA HÜCRE BAZINDA KARŞILAŞTIRMA")
    pr(" Bağımsız seed'ler (Z testi geçerli):")
    comps = []
    for a, b in [("flood_1M_s1", "guardwide_1M_s2"),
                 ("flood_1M_s2", "guardwide_1M_s1"),
                 ("guard_1M_s1", "guardwide_1M_s2"),
                 ("guard_1M_s2", "guardwide_1M_s1")]:
        r = A.compare_independent(a, b, f[a], f[b]); comps.append(r)
        dm = f[b]["m"] - f[a]["m"]
        pr(f"   {r['pair']:34s} ΔT={r['dtotal_pct']:+.3f}% (z={r['dtotal_z']:+.2f})"
           f"  χ²/dof={r['chi2_dof']:.3f}  >3σ={r['n_gt3']:2d}"
           f"  kenar Δ={100*dm[EDGE].mean()/f[a]['m'][EDGE].mean():+.2f}%"
           f"  merkez(r<10) Δ={100*dm[CENTER].mean()/f[a]['m'][CENTER].mean():+.2f}%")
    pr(" Aynı seed (eşleşik, yalnız büyüklük):")
    for a, b in [("guard_1M_s1", "guardwide_1M_s1"),
                 ("guard_1M_s2", "guardwide_1M_s2")]:
        dm = f[b]["m"] - f[a]["m"]
        pr(f"   {a} -> {b}: kenar Δ={100*dm[EDGE].mean()/f[a]['m'][EDGE].mean():+.2f}%"
           f"  merkez Δ={100*dm[CENTER].mean()/f[a]['m'][CENTER].mean():+.2f}%"
           f"  iç-dış: {summ[a]['inner_outer_pp']:.2f} → {summ[b]['inner_outer_pp']:.2f} yp")

    # grafikler
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    sty = {"flood": ("tab:blue", "o"), "guard_": ("tab:green", "s"),
           "guardwide": ("tab:red", "^")}
    for k in keys:
        col, mk = next(v for p, v in sty.items() if k.startswith(p))
        mu = d[k]["m"].mean()
        xc = [(a + min(b, 30)) / 2 for a, b, *_ in rp[k]]
        ax.errorbar(xc, [r[3] / mu for r in rp[k]],
                    yerr=[r[4] / mu for r in rp[k]], color=col, marker=mk,
                    ls="-" if k.endswith("s1") else "--", capsize=3, label=k)
    ax.set_xlabel("r (mm)"); ax.set_ylabel("Bin mean / own map mean")
    ax.set_title("Central 24x24: source ±2.16 cm vs ±2.52 cm (guard ring)")
    ax.grid(alpha=.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "radial_shape.png"), dpi=150)
    plt.close(fig)

    ext = [-21.6, 21.6, -21.6, 21.6]
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.4))
    for ax, k in zip(axs, ["flood_1M_s1", "guardwide_1M_s2"]):
        im = ax.imshow((f[k]["m"] / f[k]["m"].mean()).reshape(24, 24),
                       origin="lower", extent=ext, vmin=0.82, vmax=1.15,
                       interpolation="nearest")
        ax.set_title(f"{k} (normalized to own mean)")
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    fig.colorbar(im, ax=axs, label="E / mean")
    fig.savefig(os.path.join(OUT, "maps_normalized.png"), dpi=150)
    plt.close(fig)

    for k in ("guardwide_1M_s1", "guardwide_1M_s2"):
        A.write_csv.__globals__["OUT"] = A.OUT   # csv/ altına yaz
        A.write_csv(k, d[k])
    with open(os.path.join(OUT, "summary_guardwide.json"), "w") as fh:
        json.dump({"area_ratio": AREA_RATIO, "runs": summ,
                   "comparisons_fluence": comps}, fh, indent=2,
                  ensure_ascii=False, default=float)
    with open(os.path.join(OUT, "report_guardwide.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nÇıktılar: {OUT}")


if __name__ == "__main__":
    main()
