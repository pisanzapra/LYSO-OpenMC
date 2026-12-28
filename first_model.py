import openmc

# Material definition
water = openmc.Material(name="Water")

water.add_element("H", 2)
water.add_element("O", 1)

water.set_density("g/cm3", 1.0)

materials = openmc.Materials([water])

# Geometry definition
sphere = openmc.Sphere(
    r=1.0,
    boundary_type="vacuum"
)

cell = openmc.Cell(
    name="Water Detector",
    fill=water,
    region=-sphere
)

geometry = openmc.Geometry([cell])

# Export model to XML
materials.export_to_xml()
geometry.export_to_xml()

# Geometry visualization
plot = openmc.Plot()

plot.filename = "detector_geometry"
plot.basis = "xy"
plot.origin = (0.0, 0.0, 0.0)
plot.width = (3.0, 3.0)
plot.pixels = (600, 600)

geometry.export_to_xml()

plots = openmc.Plots([plot])
plots.export_to_xml()

print("OpenMC model successfully created!")

