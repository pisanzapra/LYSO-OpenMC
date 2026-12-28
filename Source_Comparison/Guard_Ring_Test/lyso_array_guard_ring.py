import openmc

# ==========================================
# 1. MATERIAL: LYSO
# ==========================================

lyso = openmc.Material(name="LYSO")
lyso.add_element("Lu", 0.7144, percent_type="wo")
lyso.add_element("Y", 0.0403, percent_type="wo")
lyso.add_element("Si", 0.0637, percent_type="wo")
lyso.add_element("O", 0.1816, percent_type="wo")
lyso.set_density("g/cm3", 7.1)

materials = openmc.Materials([lyso])

# ==========================================
# 2. GEOMETRY: 28 x 28 ARRAY, CENTRAL 24 x 24 TALLY
# ==========================================

N = 28                 # Total array: 28 x 28
N_tally = 24           # Central region: 24 x 24
guard = (N - N_tally) // 2  # Two-crystal guard ring on each side
pixel_size = 0.18       # cm (1.8 mm)
crystal_height = 0.60   # cm (6 mm)

array_width = N * pixel_size
half_width = array_width / 2

z_bottom = openmc.ZPlane(z0=0.0)
z_top = openmc.ZPlane(z0=crystal_height)

crystal_cells = []
crystal_regions = []

for row in range(N):
    for col in range(N):

        x0 = -half_width + col * pixel_size
        x1 = x0 + pixel_size

        y0 = -half_width + row * pixel_size
        y1 = y0 + pixel_size

        x_min = openmc.XPlane(x0=x0)
        x_max = openmc.XPlane(x0=x1)
        y_min = openmc.YPlane(y0=y0)
        y_max = openmc.YPlane(y0=y1)

        region = (
            +x_min & -x_max &
            +y_min & -y_max &
            +z_bottom & -z_top
        )

        cell = openmc.Cell(
            name=f"LYSO_Row{row}_Col{col}",
            fill=lyso,
            region=region
        )

        crystal_cells.append(cell)
        crystal_regions.append(region)

# Complete array envelope
array_region = (
    -openmc.XPlane(x0=half_width) &
    +openmc.XPlane(x0=-half_width) &
    -openmc.YPlane(y0=half_width) &
    +openmc.YPlane(y0=-half_width) &
    +z_bottom & -z_top
)

# ==========================================
# 3. WORLD
# ==========================================

x_min_world = openmc.XPlane(x0=-10, boundary_type="vacuum")
x_max_world = openmc.XPlane(x0=10, boundary_type="vacuum")
y_min_world = openmc.YPlane(y0=-10, boundary_type="vacuum")
y_max_world = openmc.YPlane(y0=10, boundary_type="vacuum")
z_min_world = openmc.ZPlane(z0=-10, boundary_type="vacuum")
z_max_world = openmc.ZPlane(z0=10, boundary_type="vacuum")

world_region = (
    +x_min_world & -x_max_world &
    +y_min_world & -y_max_world &
    +z_min_world & -z_max_world
)

world_cell = openmc.Cell(
    name="World",
    fill=None,
    region=world_region & ~array_region
)

geometry = openmc.Geometry(crystal_cells + [world_cell])

# ==========================================
# 4. SOURCE: UNIFORM PARALLEL BEAM
# ==========================================

source = openmc.IndependentSource(
    space=openmc.stats.Box(
        lower_left=(-2.16, -2.16, -5.001),
        upper_right=(2.16, 2.16, -4.999)
    ),
    angle=openmc.stats.Monodirectional((0, 0, 1)),
    energy=openmc.stats.Discrete([511e3], [1.0]),
    particle="photon"
)

# ==========================================
# 5. SETTINGS
# ==========================================

settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.batches = 100
settings.particles = 10000
settings.photon_transport = True
settings.source = source

# ==========================================
# 6. TALLY: EACH CRYSTAL SEPARATELY
# ==========================================

tally = openmc.Tally(name="LYSO Array Energy Deposition")
tally_cells = [
    crystal_cells[row * N + col]
    for row in range(guard, guard + N_tally)
    for col in range(guard, guard + N_tally)
]
tally.filters = [openmc.CellFilter(tally_cells)]
tally.scores = ["heating"]

tallies = openmc.Tallies([tally])

# ==========================================
# 7. MODEL
# ==========================================

model = openmc.Model(
    geometry=geometry,
    materials=materials,
    settings=settings,
    tallies=tallies
)

# ==========================================
# 8. GEOMETRY PLOTS
# ==========================================

plot_xy = openmc.Plot()
plot_xy.filename = "array_xy"
plot_xy.basis = "xy"
plot_xy.origin = (0, 0, 0.3)
plot_xy.width = (5.5, 5.5)
plot_xy.pixels = (1200, 1200)
plot_xy.color_by = "cell"

plot_xz = openmc.Plot()
plot_xz.filename = "array_xz"
plot_xz.basis = "xz"
plot_xz.origin = (0, 0, 0.3)
plot_xz.width = (5.5, 2)
plot_xz.pixels = (1200, 500)
plot_xz.color_by = "cell"

model.plots = openmc.Plots([plot_xy, plot_xz])

# ==========================================
# 9. RUN
# ==========================================

print("Number of LYSO crystals:", len(crystal_cells))
print("Array dimensions:", array_width, "x", array_width, "cm")
print("Crystal dimensions:", pixel_size, "x", pixel_size,
      "x", crystal_height, "cm")

model.plot_geometry()
model.run()

print("LYSO 28x28 guard-ring simulation completed!")
