import openmc

# LYSO material
lyso = openmc.Material(name="LYSO")

lyso.add_element("Lu", 0.71, percent_type="wo")
lyso.add_element("Y", 0.04, percent_type="wo")
lyso.add_element("Si", 0.07, percent_type="wo")
lyso.add_element("O", 0.18, percent_type="wo")

lyso.set_density("g/cm3", 7.1)

materials = openmc.Materials([lyso])
materials.export_to_xml()

print("LYSO material successfully created!")
