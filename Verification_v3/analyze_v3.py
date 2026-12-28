"""
v3 analizi: eski ve yeni statepoint'leri OKUR, sonuçları yalnızca
Verification_v3/analysis/ altına yazar. Eski dosyalara dokunmaz.

Kullanım (Verification_v3 dizininde):  python analyze_v3.py
"""
import os
import json
import numpy as np
import h5py
import openmc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FS = os.path.dirname(HERE)                       # First_Sim
OUT = os.path.join(HERE, "analysis")
TALLY = "LYSO Array Energy Deposition"
N, P = 24, 1.8
E_GAMMA = 511e3
RBINS = [0, 5, 10, 15, 20, 25, 30.6]   # son bin köşe kristali (29.27 mm) içerir

STATEPOINTS = {
    # eski koşular (salt okunur)
    "OLD_flood_100k_s1": "LYSO_Array/statepoint.10.h5",
    "OLD_flood_1M_s1": "LYSO_Array/statepoint.100.h5",
    "OLD_guard_1M_s1": "Source_Comparison/Guard_Ring_Test/statepoint.100.h5",
    "OLD_point_1M_s1": "Source_Comparison/Point_Source_511keV/1M/statepoint.100.h5",
    "OLD_point_10M_s1": "Source_Comparison/Point_Source_511keV/10M/statepoint.1000.h5",
    # yeni v3 koşuları
    "flood_1M_s1": "Verification_v3/runs/flood_1M_s1/statepoint.100.h5",
    "guard_1M_s1": "Verification_v3/runs/guard_1M_s1/statepoint.100.h5",
    "point_1M_s1": "Verification_v3/runs/point_1M_s1/statepoint.100.h5",
    "flood_100k_s3": "Verification_v3/runs/flood_100k_s3/statepoint.10.h5",
    "flood_1M_s2": "Verification_v3/runs/flood_1M_s2/statepoint.100.h5",
    "guard_1M_s2": "Verification_v3/runs/guard_1M_s2/statepoint.100.h5",
    "point_1M_s2": "Verification_v3/runs/point_1M_s2/statepoint.100.h5",
}

c = (np.arange(N) - (N - 1) / 2) * P
X, Y = np.meshgrid(c, c)
X, Y = X.ravel(), Y.ravel()
R = np.hypot(X, Y)
ROW, COL = np.repeat(np.arange(N), N), np.tile(np.arange(N), N)


def load(path):
    with h5py.File(path) as h:
        seed = int(h["seed"][()])
        nb, npart = int(h["n_batches"][()]), int(h["n_particles"][()])
        lk = h["global_tallies"][()][3]          # leakage: (_, sum, sum_sq)
    sp = openmc.StatePoint(path)
    t = sp.get_tally(name=TALLY)
    m, s = t.mean.ravel().copy(), t.std_dev.ravel().copy()
    sp.close()
    lk_mean = lk[1] / nb
    lk_sd = np.sqrt(max(lk[2] / nb - lk_mean**2, 0) / (nb - 1))
    return dict(m=m, s=s, seed=seed, batches=nb, particles=npart,
                hist=nb * npart, leak=lk_mean, leak_sd=lk_sd)


def radial(m, s):
    out = []
    for a, b in zip(RBINS[:-1], RBINS[1:]):
        sel = (R >= a) & (R < b)
        out.append((a, b, int(sel.sum()), m[sel].mean(),
                    np.sqrt((s[sel] ** 2).sum()) / sel.sum()))
    return out


def inner_outer(m, s):
    """İç (r<10) ve dış (r>=20) bölge normalize ortalamaları ve fark (yp)."""
    mu = m.mean()
    i, o = R < 10, R >= 20
    diff = 100 * (m[i].mean() - m[o].mean()) / mu
    # Ortalamanın belirsizliği küçük; yaklaşık σ (bağımsız hücre varsayımı)
    sd = 100 * np.sqrt((s[i] ** 2).sum() / i.sum() ** 2 +
                       (s[o] ** 2).sum() / o.sum() ** 2) / mu
    return m[i].mean() / mu, m[o].mean() / mu, diff, sd


def summarize(name, d):
    m, s = d["m"], d["s"]
    rel = 100 * s / np.abs(m)
    sd = m.std(ddof=1)
    corr = np.sqrt(max(sd ** 2 - np.mean(s ** 2), 0))
    i_n, o_n, io, io_sd = inner_outer(m, s)
    return dict(case=name, seed=d["seed"], histories=d["hist"],
                total=m.sum(), total_sd=np.sqrt((s ** 2).sum()),
                mean=m.mean(), min=m.min(), max=m.max(), spatial_sd=sd,
                cv=100 * sd / m.mean(), cv_corr=100 * corr / m.mean(),
                relu_mean=rel.mean(), relu_median=np.median(rel),
                relu_min=rel.min(), relu_max=rel.max(), mean_std=s.mean(),
                f_E=100 * m.sum() / E_GAMMA, leak=d["leak"],
                leak_sd=d["leak_sd"], inner_norm=i_n, outer_norm=o_n,
                inner_outer_pp=io, inner_outer_pp_sd=io_sd)


def compare_independent(a, b, A, B):
    """Bağımsız seed'li iki koşu: Z testi geçerli."""
    d = B["m"] - A["m"]
    sig = np.hypot(A["s"], B["s"])
    z = d / sig
    return dict(pair=f"{a} -> {b}", type="BAĞIMSIZ",
                dtotal_pct=100 * (B["m"].sum() - A["m"].sum()) / A["m"].sum(),
                dtotal_z=(B["m"].sum() - A["m"].sum()) /
                np.hypot(np.sqrt((A["s"] ** 2).sum()),
                         np.sqrt((B["s"] ** 2).sum())),
                mean_abs=np.abs(d).mean(), rms=np.sqrt((d ** 2).mean()),
                z_mean=z.mean(), z_std=z.std(ddof=1),
                chi2_dof=(z ** 2).mean(),
                n_gt2=int((np.abs(z) > 2).sum()),
                n_gt3=int((np.abs(z) > 3).sum()),
                exp_gt2=0.0455 * N * N, exp_gt3=0.0027 * N * N)


def compare_paired(a, b, A, B):
    """Aynı seed: korelasyonlu; yalnız fark büyüklükleri, Z testi yok."""
    pc = 100 * (B["m"] - A["m"]) / A["m"]
    return dict(pair=f"{a} -> {b}", type="EŞLEŞİK (aynı seed)",
                dtotal_pct=100 * (B["m"].sum() - A["m"].sum()) / A["m"].sum(),
                cell_mean_signed_pct=pc.mean(),
                cell_mean_abs_pct=np.abs(pc).mean(),
                cell_max_pct=pc.max(), cell_min_pct=pc.min(),
                identical_cells=int((np.abs(B["m"] - A["m"]) <= 1e-12 * np.abs(A["m"])).sum()))


def write_csv(name, d):
    m, s = d["m"], d["s"]
    arr = np.column_stack([ROW, COL, X, Y, R, m, s, 100 * s / np.abs(m),
                           m / m.mean()])
    np.savetxt(os.path.join(OUT, "csv", f"{name}.csv"), arr, delimiter=",",
               header="row,col,x_mm,y_mm,r_mm,heating_eV_per_source,"
               "std_dev_eV_per_source,relative_uncertainty_percent,"
               "normalized_to_own_mean", comments="",
               fmt=["%d", "%d"] + ["%.10g"] * 7)


def plot_maps(name, d):
    ext = [-N * P / 2, N * P / 2, -N * P / 2, N * P / 2]
    for arr, lab, tag in [(d["m"], "Energy deposition (eV/source particle)",
                           "energy"),
                          (100 * d["s"] / d["m"], "Relative uncertainty (%)",
                           "reluncert")]:
        fig, ax = plt.subplots(figsize=(8, 6.6))
        im = ax.imshow(arr.reshape(N, N), origin="lower", extent=ext,
                       interpolation="nearest")
        fig.colorbar(im, label=lab)
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
        ax.set_title(f"{name} — {d['hist']:,} histories, seed={d['seed']}")
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "plots", f"{name}_{tag}.png"), dpi=150)
        plt.close(fig)


def plot_radial(data, names, fname, title):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for k in names:
        rp = radial(data[k]["m"], data[k]["s"])
        mu = data[k]["m"].mean()
        xc = [(a + min(b, 30)) / 2 for a, b, *_ in rp]
        ax.errorbar(xc, [v / mu for *_, v, _ in rp],
                    yerr=[e / mu for *_, e in rp], marker="o", capsize=3,
                    label=k)
    ax.set_xlabel("r (mm)"); ax.set_ylabel("Bin mean / own map mean")
    ax.set_title(title); ax.grid(alpha=.3); ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "plots", fname), dpi=150)
    plt.close(fig)


def main():
    for sub in ("csv", "plots"):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)
    data = {k: load(os.path.join(FS, v)) for k, v in STATEPOINTS.items()}
    lines = []
    pr = lambda s="": (print(s), lines.append(s))  # noqa: E731

    # 1) Yeniden üretim kontrolü
    pr("=" * 78); pr("1) YENİDEN ÜRETİM (seed=1, v3 kodu ↔ eski statepoint)")
    pr("=" * 78)
    repro = {}
    for new, old in [("flood_1M_s1", "OLD_flood_1M_s1"),
                     ("guard_1M_s1", "OLD_guard_1M_s1"),
                     ("point_1M_s1", "OLD_point_1M_s1")]:
        rd = np.max(np.abs(data[new]["m"] - data[old]["m"]) /
                    np.abs(data[old]["m"]))
        ok = rd < 1e-9
        repro[new] = dict(old=old, max_rel_diff=float(rd), reproduced=ok)
        pr(f"  {new:13s} vs {old:18s} maks. bağıl fark = {rd:.2e}  "
           f"{'✓ AYNI' if ok else '✗ FARKLI'}")
    # ilk 100k = 1M'in ilk 10 batch'i mi? (doğrudan kanıt yok; seed eşitliği)
    pr(f"  Not: OLD_flood_100k_s1 ve OLD_flood_1M_s1 aynı seed ({data['OLD_flood_100k_s1']['seed']}) "
       "→ 100k, 1M'in alt kümesidir; bağımsız değildir.")

    # 2) Koşu özetleri
    pr(); pr("=" * 78); pr("2) KOŞU ÖZETLERİ (eV/source particle)"); pr("=" * 78)
    summ = {k: summarize(k, d) for k, d in data.items()}
    hdr = (f"{'koşu':19s}{'seed':>5s}{'geçmiş':>11s}{'ortalama':>10s}"
           f"{'min':>9s}{'max':>9s}{'SD':>8s}{'CV%':>7s}{'CVdüz%':>7s}"
           f"{'R̄%':>7s}{'leakage':>18s}")
    pr(hdr)
    for k, s in summ.items():
        pr(f"{k:19s}{s['seed']:>5d}{s['histories']:>11,}{s['mean']:>10.4f}"
           f"{s['min']:>9.3f}{s['max']:>9.3f}{s['spatial_sd']:>8.3f}"
           f"{s['cv']:>7.3f}{s['cv_corr']:>7.3f}{s['relu_mean']:>7.3f}"
           f"{s['leak']:>11.5f}±{s['leak_sd']:.5f}")

    # 3) Radyal profiller
    pr(); pr("=" * 78); pr("3) RADYAL PROFİL (kendi ortalamasına normalize, ±1σ)")
    pr("=" * 78)
    keys = ["OLD_flood_1M_s1", "flood_1M_s2", "guard_1M_s1", "guard_1M_s2",
            "OLD_point_10M_s1", "point_1M_s2"]
    pr(f"{'r (mm)':9s}{'n':>4s}" + "".join(f"{k[:16]:>19s}" for k in keys))
    rps = {k: radial(data[k]["m"], data[k]["s"]) for k in keys}
    for j in range(len(RBINS) - 1):
        a, b, n = rps[keys[0]][j][:3]
        row = f"{a:>2.0f}–{min(b, 30):<4.0f}  {n:>4d}"
        for k in keys:
            mu = data[k]["m"].mean()
            row += f"   {rps[k][j][3]/mu:.4f}±{rps[k][j][4]/mu:.4f}"
        pr(row)
    pr(); pr("  İç (r<10) − dış (r≥20) fark, yüzde puan (±1σ, yaklaşık):")
    for k in ["OLD_flood_1M_s1", "flood_1M_s2", "guard_1M_s1", "guard_1M_s2",
              "OLD_point_10M_s1", "point_1M_s2"]:
        s = summ[k]
        pr(f"   {k:19s} {s['inner_outer_pp']:6.2f} ± {s['inner_outer_pp_sd']:.2f}")

    # 4) Karşılaştırmalar
    pr(); pr("=" * 78); pr("4) KARŞILAŞTIRMALAR"); pr("=" * 78)
    pr("  a) BAĞIMSIZ seed'ler — Z = Δ/√(σ₁²+σ₂²) geçerli. Aynı fizik için "
       "beklenen: z_std≈1, χ²/dof≈1, >2σ≈26, >3σ≈1.6")
    ind = [("OLD_flood_1M_s1", "flood_1M_s2"),
           ("flood_100k_s3", "OLD_flood_1M_s1"),
           ("OLD_flood_1M_s1", "guard_1M_s2"),
           ("flood_1M_s2", "guard_1M_s1"),
           ("point_1M_s2", "OLD_point_10M_s1")]
    comps = []
    for a, b in ind:
        r = compare_independent(a, b, data[a], data[b]); comps.append(r)
        pr(f"   {r['pair']:38s} ΔT={r['dtotal_pct']:+.3f}% (z={r['dtotal_z']:+.2f})"
           f"  z_std={r['z_std']:.3f}  χ²/dof={r['chi2_dof']:.3f}"
           f"  >2σ={r['n_gt2']:3d}  >3σ={r['n_gt3']:2d}")
    pr(); pr("  b) EŞLEŞİK (aynı seed, ortak rastgele sayılar) — Z testi YOK, "
       "yalnız fark büyüklüğü; iki seed'in tutarlılığı gürültüyü gösterir")
    for a, b in [("OLD_flood_1M_s1", "guard_1M_s1"),
                 ("flood_1M_s2", "guard_1M_s2"),
                 ("OLD_point_1M_s1", "OLD_point_10M_s1")]:
        r = compare_paired(a, b, data[a], data[b]); comps.append(r)
        pr(f"   {r['pair']:38s} ΔT={r['dtotal_pct']:+.4f}%  hücre ort={r['cell_mean_signed_pct']:+.4f}%"
           f"  |ort|={r['cell_mean_abs_pct']:.4f}%  maks=+{r['cell_max_pct']:.3f}/"
           f"{r['cell_min_pct']:.3f}%  aynı hücre(<1e-12)={r['identical_cells']}")
    pr()
    pr("  Guard-ring iç-dış farkındaki değişim (yp), iki bağımsız eşleşik çift:")
    for a, b in [("OLD_flood_1M_s1", "guard_1M_s1"), ("flood_1M_s2", "guard_1M_s2")]:
        pr(f"   seed={data[a]['seed']}: {summ[a]['inner_outer_pp']:.2f} → "
           f"{summ[b]['inner_outer_pp']:.2f}  (Δ={summ[b]['inner_outer_pp']-summ[a]['inner_outer_pp']:+.2f})")

    # 5) Dosyalar
    for k, d in data.items():
        write_csv(k, d); plot_maps(k, d)
    plot_radial(data, ["OLD_flood_1M_s1", "flood_1M_s2", "guard_1M_s1",
                       "guard_1M_s2"], "radial_flood_vs_guard.png",
                "Flood-field vs guard ring (511 keV, 1M)")
    plot_radial(data, ["OLD_flood_1M_s1", "OLD_point_10M_s1", "point_1M_s2"],
                "radial_flood_vs_point.png", "Flood-field vs point source")
    with open(os.path.join(OUT, "summary_v3.json"), "w") as f:
        json.dump({"reproduction": repro, "runs": summ, "comparisons": comps},
                  f, indent=2, ensure_ascii=False, default=float)
    with open(os.path.join(OUT, "report_v3.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"\nÇıktılar: {OUT}")


if __name__ == "__main__":
    main()
