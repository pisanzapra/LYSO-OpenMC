import openmc
import numpy as np
import matplotlib.pyplot as plt

# 1. Sonuç dosyasını oku
sp = openmc.StatePoint("statepoint.10.h5")
tally = sp.get_tally(name="LYSO Array Energy Deposition")

# 2. 576 kristalin enerji birikimini al
energy = tally.mean.flatten()
uncertainty = tally.std_dev.flatten()

if len(energy) != 576:
    raise ValueError(f"576 kristal bekleniyordu, {len(energy)} değer bulundu.")

energy_map = energy.reshape((24, 24))
uncertainty_map = uncertainty.reshape((24, 24))

# 3. Sayısal sonuçları yazdır
print("\n===== LYSO ARRAY RESULTS =====")
print("Crystal count:", len(energy))
print("Total energy deposition:", energy.sum(), "eV/source particle")
print("Mean per crystal:", energy.mean(), "eV/source particle")
print("Minimum:", energy.min(), "eV/source particle")
print("Maximum:", energy.max(), "eV/source particle")

# 4. CSV dosyalarını kaydet
np.savetxt("energy_map.csv", energy_map, delimiter=",")
np.savetxt("uncertainty_map.csv", uncertainty_map, delimiter=",")

# 5. Enerji haritasını oluştur
plt.figure(figsize=(10, 8))
plt.imshow(
    energy_map,
    origin="lower",
    extent=[-21.6, 21.6, -21.6, 21.6],
    interpolation="nearest",
    aspect="equal"
)

plt.colorbar(label="Energy deposition (eV/source particle)")
plt.xlabel("X position (mm)")
plt.ylabel("Y position (mm)")
plt.title("LYSO 24x24 Array - Energy Deposition (511 keV)")
plt.tight_layout()
plt.savefig("energy_heatmap.png", dpi=300)
plt.show()

# 6. Belirsizlik haritası
plt.figure(figsize=(10, 8))
plt.imshow(
    uncertainty_map,
    origin="lower",
    extent=[-21.6, 21.6, -21.6, 21.6],
    interpolation="nearest",
    aspect="equal"
)

plt.colorbar(label="Statistical uncertainty (eV/source particle)")
plt.xlabel("X position (mm)")
plt.ylabel("Y position (mm)")
plt.title("LYSO 24x24 Array - Statistical Uncertainty")
plt.tight_layout()
plt.savefig("uncertainty_heatmap.png", dpi=300)
plt.show()

sp.close()
print("\nAnalysis completed.")
