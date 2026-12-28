import openmc

# Mevcut birleşik model.xml dosyasını yükle
model = openmc.Model.from_model_xml("model.xml")

# Üstten görünüş: XY düzlemi, z = 1 cm
plot_xy = openmc.Plot()
plot_xy.filename = "lyso_xy"
plot_xy.basis = "xy"
plot_xy.origin = (0, 0, 1)
plot_xy.width = (5, 5)
plot_xy.pixels = (1000, 1000)
plot_xy.color_by = "material"

# Yandan görünüş: XZ düzlemi, y = 0 cm
plot_xz = openmc.Plot()
plot_xz.filename = "lyso_xz"
plot_xz.basis = "xz"
plot_xz.origin = (0, 0, 0)
plot_xz.width = (5, 5)
plot_xz.pixels = (1000, 1000)
plot_xz.color_by = "material"

model.plots = openmc.Plots([plot_xy, plot_xz])

# Simülasyonu yeniden çalıştırmadan geometri görsellerini oluştur
model.plot_geometry()

print("Geometri görselleri oluşturuldu.")
