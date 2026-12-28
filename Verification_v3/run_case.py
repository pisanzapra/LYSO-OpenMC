"""
Tek bir koşuyu kendi klasöründe çalıştırır: runs/<koşu_adı>/
Klasörde statepoint zaten varsa ÇALIŞTIRMAZ (eski sonuç üzerine yazılmaz).

Kullanım (Verification_v3 dizininde):
    python run_case.py --list
    python run_case.py flood_1M_s1
"""
import os
import sys
import json
import glob

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lyso_model import build_model  # noqa: E402

# ad: (kaynak, n_geom, batches, particles, seed, amaç)
CASES = {
    # --- Yeniden üretim (seed=1): eski statepoint'lerle bit düzeyinde aynı olmalı
    "flood_1M_s1": ("flood", 24, 100, 10000, 1,
                    "Yeniden üretim: LYSO_Array/statepoint.100.h5"),
    "guard_1M_s1": ("flood", 28, 100, 10000, 1,
                    "Yeniden üretim: Guard_Ring_Test/statepoint.100.h5"),
    "point_1M_s1": ("point", 24, 100, 10000, 1,
                    "Yeniden üretim: Point_Source_511keV/1M/statepoint.100.h5 "
                    "(eksik 1M betiğinin yerine)"),
    # --- Bağımsız seed'li koşular: σ tabanlı karşılaştırmalar için
    "flood_100k_s3": ("flood", 24, 10, 10000, 3,
                      "100k ↔ 1M yakınsamasını bağımsız örneklemle tekrarlar"),
    "flood_1M_s2": ("flood", 24, 100, 10000, 2,
                    "Bağımsız flood kopyası: std_dev tahminini doğrular"),
    "guard_1M_s2": ("flood", 28, 100, 10000, 2,
                    "Guard ring, referans flood_1M_s1'den bağımsız"),
    "point_1M_s2": ("point", 24, 100, 10000, 2,
                    "Point 1M, 10M (seed=1) koşusundan bağımsız"),
    # --- Guard-ring şekil testi: kaynak 28x28 alanını aydınlatır (±2.52 cm)
    "guardwide_1M_s1": ("flood", 28, 100, 10000, 1,
                        "Guard ring + genişletilmiş kaynak (±2.52 cm); "
                        "yalnız normalize şekil karşılaştırması için"),
    "guardwide_1M_s2": ("flood", 28, 100, 10000, 2,
                        "Guard ring + genişletilmiş kaynak (±2.52 cm); "
                        "yalnız normalize şekil karşılaştırması için"),
}

# Kaynak yarı genişliği (cm) varsayılandan farklı olan koşular
SOURCE_HALF_WIDTH = {"guardwide_1M_s1": 2.52, "guardwide_1M_s2": 2.52}


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    if sys.argv[1] == "--list":
        for k, v in CASES.items():
            print(f"{k:15s} {v[0]:6s} {v[1]}x{v[1]} {v[2]*v[3]:>10,} geçmiş  "
                  f"seed={v[4]}  — {v[5]}")
        return
    name = sys.argv[1]
    if name not in CASES:
        sys.exit(f"Bilinmeyen koşu: {name}. Liste için: --list")
    src, n_geom, batches, particles, seed, purpose = CASES[name]

    run_dir = os.path.join(HERE, "runs", name)
    if glob.glob(os.path.join(run_dir, "statepoint.*.h5")):
        sys.exit(f"DURDU: {run_dir} içinde statepoint zaten var; "
                 "üzerine yazılmadı.")
    os.makedirs(run_dir, exist_ok=True)
    os.chdir(run_dir)

    model = build_model(src, n_geom=n_geom, n_tally=24, batches=batches,
                        particles=particles, seed=seed,
                        source_half_width=SOURCE_HALF_WIDTH.get(name))
    with open("run_info.json", "w") as f:
        json.dump({"case": name, "source": src, "n_geom": n_geom,
                   "source_half_width_cm": SOURCE_HALF_WIDTH.get(name),
                   "n_tally": 24, "batches": batches, "particles": particles,
                   "histories": batches * particles, "seed": seed,
                   "purpose": purpose}, f, indent=2, ensure_ascii=False)
    model.plot_geometry()
    model.run()
    print(f"\nTamamlandı: {run_dir}")


if __name__ == "__main__":
    main()
