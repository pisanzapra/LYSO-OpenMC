import openmc
import numpy as np
import csv

# ==========================================
# 1. MATERIAL
# ==========================================

lyso = openmc.Material(name="LYSO")
lyso.add_element("Lu", 0.7144, percent_type="wo")
lyso.add_element("Y", 0.0403, percent_type="wo")
lyso.add_element("Si", 0.0637, percent_type="wo")
lyso.add_element("O", 0.1816, percent_type="wo")
lyso.set_density("g/cm3", 7.1)

materials = openmc.Materials([lyso])

# ==========================================
# 2. GEOMETRY
# ==========================================

half_width = 2.16
height = 0.60

x1 = openmc.XPlane(x0=-half_width)
x2 = openmc.XPlane(x0=half_width)
y1 = openmc.YPlane(y0=-half_width)
y2 = openmc.YPlane(y0=half_width)
z1 = openmc.ZPlane(z0=0.0)
z2 = openmc.ZPlane(z0=height)

lyso_region = (
    +x1 & -x2 &
    +y1 & -y2 &
    +z1 & -z2
)

lyso_cell = openmc.Cell(
    name="LYSO_Detector",
    fill=lyso,
    region=lyso_region
)

# World
wx1 = openmc.XPlane(x0=-10, boundary_type="vacuum")
wx2 = openmc.XPlane(x0=10, boundary_type="vacuum")
wy1 = openmc.YPlane(y0=-10, boundary_type="vacuum")
wy2 = openmc.YPlane(y0=10, boundary_type="vacuum")
wz1 = openmc.ZPlane(z0=-10, boundary_type="vacuum")
wz2 = openmc.ZPlane(z0=10, boundary_type="vacuum")

world_region = (
    +wx1 & -wx2 &
    +wy1 & -wy2 &
    +wz1 & -wz2
)

world_cell = openmc.Cell(
    name="World",
    fill=None,
    region=world_region & ~lyso_region
)

geometry = openmc.Geometry([lyso_cell, world_cell])

# ==========================================
# 3. SOURCE: Na-22
# ==========================================

source = openmc.IndependentSource(
    space=openmc.stats.Box(
        lower_left=(-2.16, -2.16, -5.001),
        upper_right=(2.16, 2.16, -4.999)
    ),
    angle=openmc.stats.Monodirectional((0, 0, 1)),
    energy=openmc.stats.Discrete([511000.0, 1274537.0], [1.798, 0.9994]),
    particle="photon"
)

# ==========================================
# 4. SETTINGS
# ==========================================

settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.batches = 100
settings.particles = 10000
settings.photon_transport = True
settings.source = source

# ==========================================
# 5. PULSE HEIGHT TALLY
# ==========================================

energy_bins = np.linspace(0.0, 1400000.0, 1401)

tally = openmc.Tally(name="Na22 Pulse Height")
tally.filters = [
    openmc.CellFilter([lyso_cell]),
    openmc.EnergyFilter(energy_bins)
]
tally.scores = ["pulse-height"]

tallies = openmc.Tallies([tally])

# ==========================================
# 6. MODEL
# ==========================================

model = openmc.Model(
    geometry=geometry,
    materials=materials,
    settings=settings,
    tallies=tallies
)

print("Na-22 pulse-height test")
print("OpenMC:", openmc.__version__)
print("Source energies: 511 keV (x1.798), 1274.537 keV (x0.9994)")
print("Histories:", settings.batches * settings.particles)
print("Energy bins:", len(energy_bins) - 1)

model.run()

# ==========================================
# 7. EXPORT CSV
# ==========================================

with openmc.StatePoint("statepoint.100.h5") as sp:

    result = sp.get_tally(name="Na22 Pulse Height")

    mean = result.mean.ravel()
    std_dev = result.std_dev.ravel()

centers_keV = (energy_bins[:-1] + energy_bins[1:]) / 2 / 1000

with open("na22_pulse_height_1M.csv", "w", newline="") as f:

    writer = csv.writer(f)

    writer.writerow([
        "Energy_keV",
        "Probability_per_source_particle",
        "Standard_Deviation"
    ])

    for e, m, s in zip(centers_keV, mean, std_dev):
        writer.writerow([e, m, s])

print("CSV exported: na22_pulse_height_1M.csv")
print("Total tally:", np.sum(mean))
print("Maximum bin:", centers_keV[np.argmax(mean)], "keV")
print("Simulation completed.")
