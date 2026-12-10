# Molar-volume references for unary C and Fe–C

## What `mf-volume.tdb` cites

| Entries in [`mf-volume.tdb`](../librecalphad_databases/mf-volume.tdb) | Reference and scope |
|---|---|
| BCC and FCC `FE:VA` | [`05LUA`](https://doi.org/10.1016/j.calphad.2005.05.001) for `V0`/`VA`; [`05LUB`](https://doi.org/10.1016/j.calphad.2005.04.001) for `VC`/`VK`. These are Fe endpoints. Lu's atmospheric assessment also cites Fe–C lattice data for extrapolating to pure Fe. |
| HCP `FE:VA` and liquid `FE` | [`05LUB`](https://doi.org/10.1016/j.calphad.2005.04.001) for all four terms. See the [transfer guide](molar-volume.md) for differences from the published BCC and liquid expressions. |
| Cementite `V0(CEMENTITE_D011,*:VA;0) = 5.847E-6` and Hägg carbide `V0(M5C2,FE:C;0) = 5.70E-6` | [`07SCH`: Schneider and Inden (2007), *Carbon diffusion in cementite (Fe₃C) and Hägg carbide (Fe₅C₂)*, Calphad 31, 141–147](https://doi.org/10.1016/j.calphad.2006.07.008), [Table 3, p. 146](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Schneider2007-carbides.md#molar-volumes). Both numbers match after converting cm³ to m³; the basis is **per mole of atoms**. The paper derives them from Pearson crystal data and gives no volume temperature or pressure. |
| `V0(DIAMOND_A4,SI;0)` | [`07HAL`: Hallstedt (2007), *Molar volumes of Al, Li, Mg and Si*](https://doi.org/10.1016/j.calphad.2006.10.006). `SI` is silicon in the diamond-cubic structure. |

There is no explicit volume record for unary graphite, diamond carbon
or liquid carbon, and no composition-dependent Fe–C volume term for
the BCC, FCC or liquid solutions. `ZEROVOLUME_SPECIES` lists C as an
interstitial modeling assumption. Keep that separate from measured
partial molar volumes and from the finite volume of unary carbon.

The cementite row is a wildcard on the metal sublattice paired with
`VA` on the second sublattice; it is not an explicit `FE:C` record.
For ordered `FE:C` endmembers with site ratios 3:1 and 5:2,
pycalphad expects `V0` per mole of formula units and returns `VM` per
mole of atoms. A constant-volume representation of Table 3 would
therefore use \(2.3388\times10^{-5}\) and \(3.990\times10^{-5}\)
\(\mathrm{m^3/mol\ formula}\), respectively. This conversion applies
to the declared occupied endmembers; the legacy wildcard and
`ZEROVOLUME_SPECIES` behavior still require separate verification.
Isolated zero-`VK` pycalphad models with these ratios reproduced the
archived `VM` values and \(\partial GM/\partial P\).
Table 3 provides no `VA`, `VC` or `VK`; the 500 °C kinetic test and
the TDB's 298.15 K interval start do not date the Pearson lattice data.

## Unary carbon sources

| Phase or property | Source to use |
|---|---|
| Graphite thermal expansion | [Nelson and Riley (1945), Part I](https://doi.org/10.1088/0959-5309/57/6/303): primary powder diffraction of both hexagonal lattice axes. Retain both axes when deriving the volume. |
| Graphite compressibility | [Hanfland, Beister and Syassen (1989)](https://doi.org/10.1103/PhysRevB.39.12598): primary room-temperature compression and equation of state. |
| Diamond thermal expansion | [Stoupin and Shvyd'ko (2011)](https://doi.org/10.1103/PhysRevB.83.104102) ([manuscript PDF](https://link.aps.org/accepted/10.1103/PhysRevB.83.104102)): primary low-temperature X-ray diffraction. |
| Graphite and diamond reference volumes, expansion and compression | [Day (2012)](https://doi.org/10.2138/am.2011.3763) ([supplement PDF](http://www.minsocam.org/msa/ammin/toc/2012/Jan12_Data/Day_p52_12_Figs.pdf)), Tables A4–A5 and Figs. A6–A11: evaluated comparison and index to the primary studies. [Okamoto's lattice values](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Okamoto1992-C-Fe.md#structure-lattice-parameters-and-magnetism) are already archived as secondary data. |
| Hot graphite and liquid carbon | [Ivanov, Kondratyev and Rakhel (2026)](https://doi.org/10.1103/d8sv-tnt5): primary volume evidence near melting at elevated pressure. Reuse the [existing ESPEI-datasets audit and records](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Ivanov2026-carbon.md); its volume points lack pointwise temperatures and do not give an ambient liquid-carbon endpoint. |

## Fe–C sources beyond the TDB entries

| Phase or property | Source to use |
|---|---|
| Ferrite and austenite lattice parameters | [Onink et al. (1993)](https://doi.org/10.1016/0956-716X(93)90169-S) ([TU Delft PDF](https://repository.tudelft.nl/file/File_db665a12-2873-43a6-a2a4-5e81763ae3b9)): in-situ neutron diffraction across the two-phase region; distinguish bulk sample assays from phase compositions. |
| Austenite volume and carbon dependence | [Ridley and Stuart (1970)](https://doi.org/10.1179/msc.1970.4.1.219): primary high-temperature lattices and derived partial molar volumes. The [Okamoto audit](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/Okamoto1992-C-Fe.md#structure-lattice-parameters-and-magnetism) traces the reused data. [Seki and Nagata (2005)](https://doi.org/10.2355/isijinternational.45.1789) ([PDF](https://www.jstage.jst.go.jp/article/isijinternational/45/12/45_12_1789/_pdf)): independent high-temperature diffraction; distinguish supersaturated austenite from equilibrium states. |
| Cementite lattice volume and thermal expansion | [Wood et al. (2004)](https://doi.org/10.1107/S0021889803024695) ([UCL PDF](https://discovery.ucl.ac.uk/id/eprint/8923/1/8923.pdf)): primary neutron diffraction including the magnetic transition. |
| Hägg carbide lattice volume | [du Plessis et al. (2011)](https://doi.org/10.1107/S0909049510048958) ([repository PDF](https://repository.up.ac.za/bitstreams/0d0b9cc7-7d6e-4677-930f-f152e0dded23/download)): synchrotron diffraction; verify the refined cell setting and formula units per cell. |
| Liquid Fe–C density | [Jimbo and Cramb (1993)](https://doi.org/10.1007/BF02657866): primary sessile-drop density versus temperature and composition. [Lacaze, Sertucha and de la Torre (2023)](https://hal.science/hal-03810669/document) cross-check this series with Lucas (1964) and Olsson (1981); trace those originals rather than using the fitted comparisons as additional observations. |
| High-pressure phase equilibria | [Fei and Brosh (2014)](https://doi.org/10.1016/j.epsl.2014.09.044): Fe–C phase-boundary experiments and a pressure-dependent assessment. Separate the measured equilibria from modeled volumes and phase boundaries. |

Source follow-up is tracked in the
[C](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/C.md)
and [C–Fe](https://github.com/mfrichtl/ESPEI-datasets/blob/master/source-data/future-sources/C-Fe.md)
checklists. Schneider and Inden's Table 3 volumes are archived as
disabled comparisons. No database parameters were changed.
