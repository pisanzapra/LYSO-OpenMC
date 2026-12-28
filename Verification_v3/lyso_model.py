"""
Ortak LYSO dizi modeli (v3).

Fizik, geometri, malzeme, kaynak ve tally tanımları eski betiklerle BİREBİR aynıdır:
  - LYSO_Array/lyso_array_511keV_1M.py                         (flood)
  - Source_Comparison/Point_Source_511keV/10M/lyso_array_point_source_511keV_10M.py (point)
  - Source_Comparison/Guard_Ring_Test/lyso_array_guard_ring.py (guard ring)

Tek fark: rastgele sayı tohumu (seed) artık açıkça ayarlanır ve kaydedilir.
seed=1 (OpenMC varsayılanı) ile eski statepoint sonuçları aynen yeniden üretilmelidir.
"""
import openmc

PIXEL_SIZE = 0.18       # cm (1.8 mm)
CRYSTAL_HEIGHT = 0.60   # cm (6 mm)
TALLY_NAME = "LYSO Array Energy Deposition"


def build_model(source_type, n_geom=24, n_tally=24, batches=100,
                particles=10000, seed=1, source_half_width=None):
    """source_type: 'flood' veya 'point'.
    source_half_width (cm): yalnız flood için; None ise eski davranış
    (ana 24x24 alanı, ±2.16 cm). Guard-ring şekil testi için 2.52 verilir."""
    # ---------------- Malzeme (değişmedi) ----------------
    lyso = openmc.Material(name="LYSO")
    lyso.add_element("Lu", 0.7144, percent_type="wo")
    lyso.add_element("Y", 0.0403, percent_type="wo")
    lyso.add_element("Si", 0.0637, percent_type="wo")
    lyso.add_element("O", 0.1816, percent_type="wo")
    lyso.set_density("g/cm3", 7.1)
    materials = openmc.Materials([lyso])

    # ---------------- Geometri (değişmedi) ----------------
    N = n_geom
    array_width = N * PIXEL_SIZE
    half_width = array_width / 2

    z_bottom = openmc.ZPlane(z0=0.0)
    z_top = openmc.ZPlane(z0=CRYSTAL_HEIGHT)

    crystal_cells = []
    for row in range(N):
        for col in range(N):
            x0 = -half_width + col * PIXEL_SIZE
            x1 = x0 + PIXEL_SIZE
            y0 = -half_width + row * PIXEL_SIZE
            y1 = y0 + PIXEL_SIZE
            region = (
                +openmc.XPlane(x0=x0) & -openmc.XPlane(x0=x1) &
                +openmc.YPlane(y0=y0) & -openmc.YPlane(y0=y1) &
                +z_bottom & -z_top
            )
            crystal_cells.append(openmc.Cell(
                name=f"LYSO_Row{row}_Col{col}", fill=lyso, region=region))

    array_region = (
        -openmc.XPlane(x0=half_width) & +openmc.XPlane(x0=-half_width) &
        -openmc.YPlane(y0=half_width) & +openmc.YPlane(y0=-half_width) &
        +z_bottom & -z_top
    )
    world_region = (
        +openmc.XPlane(x0=-10, boundary_type="vacuum") &
        -openmc.XPlane(x0=10, boundary_type="vacuum") &
        +openmc.YPlane(y0=-10, boundary_type="vacuum") &
        -openmc.YPlane(y0=10, boundary_type="vacuum") &
        +openmc.ZPlane(z0=-10, boundary_type="vacuum") &
        -openmc.ZPlane(z0=10, boundary_type="vacuum")
    )
    world_cell = openmc.Cell(name="World", fill=None,
                             region=world_region & ~array_region)
    geometry = openmc.Geometry(crystal_cells + [world_cell])

    # ---------------- Kaynak (değişmedi) ----------------
    energy = openmc.stats.Discrete([511e3], [1.0])
    if source_type == "flood":
        # Kaynak alanı her zaman ana 24x24 alanıdır.
        # 24x24 betiği half_width (=24*0.18/2) kullanıyordu, guard-ring betiği
        # sabit 2.16 yazıyordu; eski sonuçları bit düzeyinde yeniden üretmek
        # için ikisi aynen korunur.
        hw = half_width if N == 24 else 2.16
        if source_half_width is not None:
            hw = source_half_width
        space = openmc.stats.Box(lower_left=(-hw, -hw, -5.001),
                                 upper_right=(hw, hw, -4.999))
        angle = openmc.stats.Monodirectional((0, 0, 1))
    elif source_type == "point":
        space = openmc.stats.Point((0.0, 0.0, -5.0))
        angle = openmc.stats.Isotropic()
    else:
        raise ValueError(source_type)
    source = openmc.IndependentSource(space=space, angle=angle,
                                      energy=energy, particle="photon")

    # ---------------- Ayarlar ----------------
    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.batches = batches
    settings.particles = particles
    settings.photon_transport = True
    settings.source = source
    settings.seed = seed          # YENİ: açık ve kayıtlı seed

    # ---------------- Tally (değişmedi) ----------------
    guard = (N - n_tally) // 2
    tally_cells = [crystal_cells[row * N + col]
                   for row in range(guard, guard + n_tally)
                   for col in range(guard, guard + n_tally)]
    tally = openmc.Tally(name=TALLY_NAME)
    tally.filters = [openmc.CellFilter(tally_cells)]
    tally.scores = ["heating"]

    model = openmc.Model(geometry=geometry, materials=materials,
                         settings=settings, tallies=openmc.Tallies([tally]))

    # ---------------- Geometri kesitleri ----------------
    w = 5.5 if N > 24 else 5.0
    pxy = openmc.Plot(); pxy.filename = "array_xy"; pxy.basis = "xy"
    pxy.origin = (0, 0, 0.3); pxy.width = (w, w); pxy.pixels = (1200, 1200)
    pxy.color_by = "cell"
    pxz = openmc.Plot(); pxz.filename = "array_xz"; pxz.basis = "xz"
    pxz.origin = (0, 0, 0.3); pxz.width = (w, 2); pxz.pixels = (1200, 500)
    pxz.color_by = "cell"
    model.plots = openmc.Plots([pxy, pxz])
    return model
