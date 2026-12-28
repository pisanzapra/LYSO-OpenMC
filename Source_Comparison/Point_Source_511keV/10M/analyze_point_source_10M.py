import openmc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# --------------------------------------------------
# 1. SIMULATION PARAMETERS
# --------------------------------------------------

N = 24
PIXEL_SIZE_MM = 1.8
TOTAL_CRYSTALS = N * N

STATEPOINT_FILE = "statepoint.1000.h5"
TALLY_NAME = "LYSO Array Energy Deposition"

# --------------------------------------------------
# 2. READ STATEPOINT
# --------------------------------------------------

print("Reading statepoint file...")

with openmc.StatePoint(STATEPOINT_FILE) as sp:

    tally = sp.get_tally(name=TALLY_NAME)

    energy = tally.mean.ravel()
    uncertainty = tally.std_dev.ravel()

    batches = sp.n_batches
    particles = sp.n_particles
    histories = batches * particles

print(f"Total histories: {histories:,}")
print(f"Number of crystals: {len(energy)}")

if len(energy) != TOTAL_CRYSTALS:
    raise ValueError(
        f"Expected {TOTAL_CRYSTALS} crystals, "
        f"but found {len(energy)} tally bins."
    )

# --------------------------------------------------
# 3. CALCULATE UNCERTAINTIES
# --------------------------------------------------

relative_uncertainty = np.divide(
    uncertainty,
    np.abs(energy),
    out=np.full_like(uncertainty, np.nan),
    where=energy != 0
) * 100

# --------------------------------------------------
# 4. CREATE POSITION COORDINATES
# --------------------------------------------------

coordinates = (
    np.arange(N) - (N - 1) / 2
) * PIXEL_SIZE_MM

x, y = np.meshgrid(coordinates, coordinates)

x_flat = x.ravel()
y_flat = y.ravel()

radius = np.sqrt(x_flat**2 + y_flat**2)

# --------------------------------------------------
# 5. CALCULATE SUMMARY STATISTICS
# --------------------------------------------------

mean_energy = np.mean(energy)
total_energy = np.sum(energy)
min_energy = np.min(energy)
max_energy = np.max(energy)

spatial_std = np.std(energy, ddof=1)
cv = 100 * spatial_std / mean_energy

mean_relative_uncertainty = np.nanmean(relative_uncertainty)

print("\n========== 10M POINT SOURCE RESULTS ==========")
print(f"Mean energy       : {mean_energy:.4f} eV/source")
print(f"Total energy      : {total_energy:.4f} eV/source")
print(f"Minimum energy    : {min_energy:.4f} eV/source")
print(f"Maximum energy    : {max_energy:.4f} eV/source")
print(f"Spatial std. dev. : {spatial_std:.4f} eV/source")
print(f"Coefficient of variation: {cv:.4f} %")
print(f"Mean relative uncertainty: {mean_relative_uncertainty:.4f} %")

# --------------------------------------------------
# 6. EXPORT CSV
# --------------------------------------------------

df = pd.DataFrame({
    "row": np.repeat(np.arange(N), N),
    "column": np.tile(np.arange(N), N),
    "x_mm": x_flat,
    "y_mm": y_flat,
    "radius_mm": radius,
    "energy_deposition_eV_per_source": energy,
    "statistical_uncertainty_eV": uncertainty,
    "relative_uncertainty_percent": relative_uncertainty
})

csv_file = "point_source_511keV_10M_results.csv"
df.to_csv(csv_file, index=False)

print(f"\nCSV saved: {csv_file}")

# --------------------------------------------------
# 7. ENERGY DEPOSITION MAP
# --------------------------------------------------

energy_map = energy.reshape(N, N)

plt.figure(figsize=(9, 7))

plt.imshow(
    energy_map,
    origin="lower",
    extent=[
        -N * PIXEL_SIZE_MM / 2,
         N * PIXEL_SIZE_MM / 2,
        -N * PIXEL_SIZE_MM / 2,
         N * PIXEL_SIZE_MM / 2
    ],
    aspect="equal",
    interpolation="nearest"
)

plt.colorbar(label="Energy deposition (eV/source particle)")
plt.xlabel("X position (mm)")
plt.ylabel("Y position (mm)")
plt.title("Point Source - 511 keV - 10M Histories")
plt.tight_layout()

plt.savefig(
    "point_source_energy_deposition_10M.png",
    dpi=300
)

plt.close()

# --------------------------------------------------
# 8. RELATIVE UNCERTAINTY MAP
# --------------------------------------------------

uncertainty_map = relative_uncertainty.reshape(N, N)

plt.figure(figsize=(9, 7))

plt.imshow(
    uncertainty_map,
    origin="lower",
    extent=[
        -N * PIXEL_SIZE_MM / 2,
         N * PIXEL_SIZE_MM / 2,
        -N * PIXEL_SIZE_MM / 2,
         N * PIXEL_SIZE_MM / 2
    ],
    aspect="equal",
    interpolation="nearest"
)

plt.colorbar(label="Relative uncertainty (%)")
plt.xlabel("X position (mm)")
plt.ylabel("Y position (mm)")
plt.title("Relative Statistical Uncertainty - 10M Histories")
plt.tight_layout()

plt.savefig(
    "point_source_relative_uncertainty_10M.png",
    dpi=300
)

plt.close()

print("\nEnergy map saved.")
print("Uncertainty map saved.")
print("\nAnalysis completed successfully.")
