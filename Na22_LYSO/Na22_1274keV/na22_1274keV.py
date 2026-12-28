import openmc

# -----------------------------
# 1. MATERIAL
# -----------------------------

lyso = openmc.Material(name="LYSO")

lyso.add_element("Lu", 0.7144, percent_type="wo")
lyso.add_element("Y", 0.0403, percent_type="wo")
lyso.add_element("Si", 0.0637, percent_type="wo")
lyso.add_element("O", 0.1816, percent_type="wo")

lyso.set_density("g/cm3", 7.1)

materials = openmc.Materials([lyso])

# -----------------------------
# 2. GEOMETRY
# -----------------------------

# LYSO crystal: radius 1.5 cm, length 2 cm
cylinder = openmc.ZCylinder(r=1.5)
z_bottom = openmc.ZPlane(z0=0.0)
z_top = openmc.ZPlane(z0=2.0)

lyso_region = -cylinder & +z_bottom & -z_top

lyso_cell = openmc.Cell(
    name="LYSO Detector",
    fill=lyso,
    region=lyso_region
)

# Vacuum boundaries around the detector
x_min = openmc.XPlane(x0=-10, boundary_type="vacuum")
x_max = openmc.XPlane(x0=10, boundary_type="vacuum")
y_min = openmc.YPlane(y0=-10, boundary_type="vacuum")
y_max = openmc.YPlane(y0=10, boundary_type="vacuum")
z_min = openmc.ZPlane(z0=-10, boundary_type="vacuum")
z_max = openmc.ZPlane(z0=10, boundary_type="vacuum")

world_region = (
    +x_min & -x_max &
    +y_min & -y_max &
    +z_min & -z_max
)

world_cell = openmc.Cell(
    name="Vacuum World",
    fill=None,
    region=world_region & ~lyso_region
)

geometry = openmc.Geometry([lyso_cell, world_cell])

# -----------------------------
# 3. GAMMA SOURCE
# -----------------------------

source = openmc.IndependentSource(
    space=openmc.stats.Point((0, 0, -5)),
    angle=openmc.stats.Monodirectional((0, 0, 1)),
    energy=openmc.stats.Discrete([1274.5e3], [1.0]),
    particle="photon"
)

# -----------------------------
# 4. SIMULATION SETTINGS
# -----------------------------

settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.batches = 10
settings.particles = 10000
settings.photon_transport = True
settings.source = source

# -----------------------------
# 5. ENERGY DEPOSITION TALLY
# -----------------------------

tally = openmc.Tally(name="LYSO Energy Deposition")
tally.filters = [openmc.CellFilter(lyso_cell)]
tally.scores = ["heating"]

tallies = openmc.Tallies([tally])

# -----------------------------
# 6. RUN MODEL
# -----------------------------

model = openmc.Model(
    geometry=geometry,
    materials=materials,
    settings=settings,
    tallies=tallies
)

model.run()

print("Na-22 511 keV photon simulation completed!")
