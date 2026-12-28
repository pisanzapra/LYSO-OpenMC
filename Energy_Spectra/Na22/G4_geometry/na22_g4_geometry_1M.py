"""Na-22 pulse-height spectrum in the same setup as the Geant4 SiPM_FastTest run.

Geometry/source copied from ~/Projects/G4/Newest/ITU/SiPM_FastTest_copy:
  - 8x8 LYSO array, crystals 2.8 x 2.8 x 21 mm, pitch 3 mm (0.2 mm gaps)
  - array centred at z = 10 cm (front face 8.95 cm, back face 11.05 cm)
  - LYSO: Lu 71 %, Y 4 %, Si 7 %, O 18 % (wt), 7.1 g/cm3
  - point source at the origin, isotropic inside a 15 deg cone around +z
    (GPS mintheta 165 / maxtheta 180 deg)
  - 511 keV and 1275 keV with equal intensity, one photon per history
The 64 crystals are one OpenMC cell (union of 64 boxes), so the
pulse-height tally gives the total energy deposited in the array per photon,
the same quantity the Geant4 analysis sums per event.
Light guide and SiPMs behind the crystals are not modelled.
"""
import csv
import numpy as np
import openmc

# ---------------- material ----------------
lyso = openmc.Material(name="LYSO")
lyso.add_element("Lu", 0.71, percent_type="wo")
lyso.add_element("Y", 0.04, percent_type="wo")
lyso.add_element("Si", 0.07, percent_type="wo")
lyso.add_element("O", 0.18, percent_type="wo")
lyso.set_density("g/cm3", 7.1)
materials = openmc.Materials([lyso])

# ---------------- geometry ----------------
pitch, half = 0.30, 0.14
z_front, z_back = 10.0 - 1.05, 10.0 + 1.05
offset = (8 - 1) * pitch / 2
zf, zb = openmc.ZPlane(z0=z_front), openmc.ZPlane(z0=z_back)

crystal_regions = []
for i in range(8):
    for j in range(8):
        x, y = i * pitch - offset, j * pitch - offset
        crystal_regions.append(
            +openmc.XPlane(x - half) & -openmc.XPlane(x + half) &
            +openmc.YPlane(y - half) & -openmc.YPlane(y + half) &
            +zf & -zb)
array_region = openmc.Union(crystal_regions)

lyso_cell = openmc.Cell(name="LYSO_Array", fill=lyso, region=array_region)

world_box = (+openmc.XPlane(-50, boundary_type="vacuum") & -openmc.XPlane(50, boundary_type="vacuum") &
             +openmc.YPlane(-50, boundary_type="vacuum") & -openmc.YPlane(50, boundary_type="vacuum") &
             +openmc.ZPlane(-75, boundary_type="vacuum") & -openmc.ZPlane(75, boundary_type="vacuum"))
world_cell = openmc.Cell(name="World", region=world_box & ~array_region)

geometry = openmc.Geometry([lyso_cell, world_cell])

# ---------------- source ----------------
cos15 = np.cos(np.radians(15.0))
source = openmc.IndependentSource(
    space=openmc.stats.Point((0.0, 0.0, 0.0)),
    angle=openmc.stats.PolarAzimuthal(
        mu=openmc.stats.Uniform(cos15, 1.0),
        phi=openmc.stats.Uniform(0.0, 2 * np.pi),
        reference_uvw=(0.0, 0.0, 1.0)),
    energy=openmc.stats.Discrete([511000.0, 1275000.0], [0.5, 0.5]),
    particle="photon",
)

# ---------------- settings ----------------
settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.batches = 100
settings.particles = 10000
settings.photon_transport = True
settings.source = source

# ---------------- tally ----------------
energy_bins = np.linspace(0.0, 1500000.0, 1501)   # 1 keV bins
tally = openmc.Tally(name="Na22 Pulse Height G4")
tally.filters = [openmc.CellFilter([lyso_cell]), openmc.EnergyFilter(energy_bins)]
tally.scores = ["pulse-height"]

model = openmc.Model(geometry=geometry, materials=materials,
                     settings=settings, tallies=openmc.Tallies([tally]))
sp_path = model.run()

with openmc.StatePoint(sp_path) as sp:
    t = sp.get_tally(name="Na22 Pulse Height G4")
    mean, std = t.mean.ravel(), t.std_dev.ravel()

centers = (energy_bins[:-1] + energy_bins[1:]) / 2 / 1000
with open("na22_g4_geometry_1M.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Energy_keV", "Probability_per_source_particle", "Standard_Deviation"])
    w.writerows(zip(centers, mean, std))

hist = settings.batches * settings.particles
print("Histories:", hist)
print("Photons depositing energy:", (1 - mean[0]) * hist)
print("CSV exported: na22_g4_geometry_1M.csv")
