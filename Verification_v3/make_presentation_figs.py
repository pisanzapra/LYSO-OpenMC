"""
Sunum grafikleri (Türkçe etiketli). Çıktı: analysis/presentation/
Kullanım (Verification_v3 dizininde): python make_presentation_figs.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import analyze_v3 as A

OUT = os.path.join(A.OUT, "presentation")
GROUPS = {
    "Paralel ışın, 24×24 dizi\n(kaynak ±21.6 mm)": (
        ["OLD_flood_1M_s1", "flood_1M_s2"], "#1f77b4", "o"),
    "Guard ring, 28×28 dizi\n(kaynak ±21.6 mm)": (
        ["OLD_guard_1M_s1", "guard_1M_s2"], "#2ca02c", "s"),
    "Guard ring, 28×28 dizi\n(kaynak ±25.2 mm)": (
        ["guardwide_1M_s1", "guardwide_1M_s2"], "#d62728", "^"),
}
PATHS = dict(A.STATEPOINTS,
             guardwide_1M_s1="Verification_v3/runs/guardwide_1M_s1/statepoint.100.h5",
             guardwide_1M_s2="Verification_v3/runs/guardwide_1M_s2/statepoint.100.h5")


def main():
    os.makedirs(OUT, exist_ok=True)
    plt.rcParams.update({"font.size": 15})
    fig, ax = plt.subplots(figsize=(10, 5.6))
    for lab, (keys, col, mk) in GROUPS.items():
        profs = []
        for k in keys:
            d = A.load(os.path.join(A.FS, PATHS[k]))
            mu = d["m"].mean()
            profs.append([(r[3] / mu, r[4] / mu) for r in A.radial(d["m"], d["s"])])
        profs = np.array(profs)                       # (seed, bin, 2)
        y = profs[:, :, 0].mean(0)
        e = np.sqrt((profs[:, :, 1] ** 2).sum(0)) / len(keys)
        xc = [(a + min(b, 30)) / 2 for a, b in zip(A.RBINS[:-1], A.RBINS[1:])]
        ax.errorbar(xc, y, yerr=e, color=col, marker=mk, ms=9, lw=2.2,
                    capsize=4, label=lab)
    ax.axhline(1, color="0.6", lw=1, ls=":")
    ax.set_xlabel("Dizi merkezinden uzaklık r (mm)")
    ax.set_ylabel("Kristal enerjisi / harita ortalaması")
    ax.set_title("Merkezdeki 24×24 kristal, 511 keV, 1M geçmiş (seed 1 ve 2 ortalaması)",
                 fontsize=14)
    ax.grid(alpha=.3)
    ax.legend(fontsize=12, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "guardring_radial_tr.png"), dpi=160)
    plt.close(fig)
    print("Kaydedildi:", OUT)


if __name__ == "__main__":
    main()
