# Gamma-ray energy deposition in a LYSO array (OpenMC)

Monte Carlo study of how 511 keV gamma rays deposit energy in a pixelated LYSO scintillator array, using [OpenMC](https://openmc.org) in fixed-source photon transport mode. A second part calculates Na-22 and Cs-137 energy spectra and compares Na-22 with a Geant4 simulation.

![Energy deposition maps for flood and point sources](Reports/build/fig/maps.png)

## Models

| | Main model | Spectrum model |
|---|---|---|
| Array | 24 × 24 | 8 × 8 |
| Crystal | 1.8 × 1.8 × 6 mm³ | 2.8 × 2.8 × 21 mm³ |
| Pitch | 1.8 mm (no gaps) | 3 mm (0.2 mm gaps) |
| Source | 511 keV, parallel flood or isotropic point | Na-22 or Cs-137 gammas, point source in a 15° cone |
| Tally | `heating` (energy per crystal) | `pulse-height` (spectrum) |

A 28 × 28 variant of the main model adds a two-crystal guard ring. LYSO is modeled at 7.1 g/cm³ with a nominal composition.

## Results

**The source geometry controls the map.** Center (r < 10 mm) minus edge (r ≥ 20 mm) is about 5 percentage points of the array mean for the flood source and about 21 for the point source.

**The flood edge drop comes from the edge of the beam, not of the array.** Adding guard crystals alone changes almost nothing; illuminating them too removes most of the drop.

| Case | Edge / mean | Center − edge (pp) |
|---|---:|---:|
| 24 × 24 array | 0.940 | 5.2 ± 0.4 |
| Guard ring, same beam | 0.942 | 5.1 ± 0.4 |
| Guard ring, wider beam | 0.989 | 0.9 ± 0.4 |

<img src="Reports/build/fig/guard.png" width="560" alt="Radial profiles for the guard-ring test">

**OpenMC and Geant4 agree within about 3% for Na-22.** Both use 1 million photons.

| Counts | OpenMC | Geant4 | Ratio |
|---|---:|---:|---:|
| All events | 172,549 | 174,748 | 0.987 |
| 511 keV peak | 71,238 | 72,350 | 0.985 |
| 1275 keV peak | 24,609 | 23,818 | 1.033 |

<img src="Reports/build/fig/g4.png" width="560" alt="Na-22 spectrum in OpenMC and Geant4">

The OpenMC broadening was taken from Geant4, so the matching peak widths are not a validation.

## Limitations

- No optical photons, reflector, SiPM or electronic noise in OpenMC
- No Lu-176 background
- Photons are emitted one at a time, not in coincidence as in real Na-22
- No comparison with measured data yet

## Repository layout

| Path | Contents |
|---|---|
| `Verification_v3/` | **Start here.** Shared model, seeded runs and analysis for the main results |
| `Energy_Spectra/` | Na-22 and Cs-137 spectra, and ROOT macros |
| `Source_Comparison/`, `LYSO_Array/`, `Na22_LYSO/` | Earlier runs, kept for the record |
| `Reports/` | Modeling plan and final presentation (PDF) |
| `OpenMC_LYSO_Ana_Proje_Defteri_v3.md` | Detailed project notebook (Turkish); v2 is the older version |

Some older file names are misleading; `Verification_v3/README.md` (Turkish) lists them.

## Running

The results were produced with OpenMC 0.16.0. The Python scripts also need NumPy, Matplotlib and h5py, and OpenMC needs [cross-section data](https://openmc.org/data/) that includes photon data.

```bash
export OPENMC_CROSS_SECTIONS=/path/to/cross_sections.xml

cd Verification_v3
python run_case.py --list        # show the available cases
python run_case.py flood_1M_s1   # run one case
python analyze_v3.py             # rebuild the report and plots in analysis/
python analyze_guardwide.py      # guard-ring test
```

`run_case.py` does not overwrite results. The finished runs are included here, so to repeat one, first move its folder out of `runs/`.

For the spectrum used in the Geant4 comparison (this overwrites the included CSV):

```bash
cd Energy_Spectra/Na22/G4_geometry
python na22_g4_geometry_1M.py
```

The ROOT macro `na22_g4_compare.C` also needs the Geant4 output file, which is not included.

## License

[MIT](LICENSE)
