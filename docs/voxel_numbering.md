# Voxel numbering and the voxel ID

Every gas voxel of the Mantle and of the two endcaps has a unique 11-digit **voxel ID**. The
simulation writes it in `myfile_info.txt` (one line per detected neutron) and in both lookup
tables; the ROOT analysis finds a voxel's centre by it, and `detections.csv` lists it (column `voxel_id`). This
page defines the ID and where each of its numberings starts.

## The ID

`D T SE C P STR WI`: seven fields of fixed width, each padded with leading zeros, written
together as one number. For example, `94014100312` is detector 9, type 4, sector 01,
cassette 4, plane 1, strip 003, wire 12.

| Field | Digits | Mantle | Frontal endcap | Rear endcap |
|---|---|---|---|---|
| D — detector | 1 | 7 | 8 | 9 |
| T — type | 1 | 0 | SUMO module type 1–5 | SUMO module type 1–5 |
| SE — sector | 2 | 00–28 | 00–23 | 00–23 |
| C — cassette | 1 | 0–7 | 0 … cassettes − 1 [^cassettes] | 0 … cassettes − 1 [^cassettes] |
| P — plane | 1 | 0–1 | 0–1 | 0–1 |
| STR — strip | 3 | 000–191 | 000–015 | 000–015 |
| WI — wire | 2 | 00–15 | 00–15 | 00–15 |

[^cassettes]: SUMO modules of types 1–5 have 2, 3, 4, 6 and 8 cassettes.

Every field starts at 0, except the type: 0 marks the Mantle, and the SUMO module types keep
the numbers 1–5 of the CDT design documents. The ID is computed by
`PowtexDetectorIds::VoxelId()` in `include/PowtexShared.hh`, the header that the Geant4 code
and the ROOT macros share. The ranges above are for the full detector (`no_modulesM = 29`,
`n_sectors = 24`); the sector numbers stay the same when only part of the ring is built.

**What the type means.** The Mantle is a ring of 29 identical Mantle modules, so all of them
have type 0. Each endcap sector holds five SUMO modules of different shapes and sizes, SUMO1 to
SUMO5, and these are the SUMO module types 1–5. A type therefore names a design, not one placed
detector part: every sector of an endcap holds one SUMO module of each type, and the detector
and sector fields tell these copies apart. The endcap code keeps the word for
the per-type quantities (`SumoTypeConfig`, `SumoConfig::types[5]`, `sumoT`, and the `T` of the
volume names).

Older names of the same quantities: the Mantle **sector** is the *module*, the Mantle
**cassette** the *segment*, and the **plane** of both detectors the *counter* (cathode side,
the `_P` field of the volume name).

## Coordinates and viewpoint

All angles are in the Geant4 frame of the simulation: z along the beam (the frontal endcap
at z > 0, the rear at z < 0, the sample at the origin), and the azimuth φ measured in the x–y
plane from +x towards +y. "Seen from +z" means looking from the frontal endcap back towards
the sample; then φ increases counter-clockwise. The polar angle 2θ is measured from +z.

The positions below were measured from the voxel centres in the lookup tables of a
full-ring build.

## Mantle (detector 7)

![Mantle sectors, cassettes and planes](walkthrough/figs/mantle-sector-numbering.svg)

- **Sector** (module): 29 modules around the beam. Sector 0 is centred at φ = −49.8°; the
  number increases counter-clockwise seen from +z, by 10.08° per sector, up to sector 28 at
  φ = −127.5°. Between sectors 28 and 0 the ring is open (78° between their centres, around
  φ = −90°).
- **Cassette** (segment): 8 per sector, numbered 0–7 counter-clockwise seen from +z, like the
  sectors: cassette 7 of sector *i* is next to cassette 0 of sector *i* + 1.
- **Plane** (counter): the two gas sections on either side of the cathode. Plane 1 is the top
  gas section (volume name `_P1`), on the counter-clockwise side, towards the next cassette; plane 0
  is the bottom gas section (`_P0`).
- **Strip**: 192 strips along the beam, each covering the same angle seen from the sample.
  Strip 0 is at the backward end (z < 0, 2θ = 135°), strip 191 at the forward end (z > 0,
  2θ = 45°); strips 95 and 96 meet at z = 0 (2θ = 90°).
- **Wire**: wire 0 is nearest the sample, wire 15 farthest away (depth).

![Strips and wires of a Mantle segment](walkthrough/figs/jalousie-voxel-grid.svg)

## Endcaps (detectors 8 and 9)

![Endcap sectors](walkthrough/figs/endcap-sector-tiling.svg)

- **Sector**: 24 sectors, 12° apart. Frontal sector 0 is centred at φ = −131.3° and the
  number increases clockwise seen from +z; rear sector 0 is centred at φ = −48.7° and the
  number increases counter-clockwise seen from +z. The two endcaps are mirror images through
  the x = 0 plane, so **seen from the sample** both count counter-clockwise. Between sectors
  23 and 0 the ring is open (84° between their centres, around φ = −90°).
- **Type**: the type 1–5 of the SUMO module inside a sector, from inner to outer: the voxel
  centres lie at 2θ ≈ 11°, 17.5°, 24°, 31° and 38° on the frontal endcap, and at 180° minus these
  on the rear.
- **Cassette**: 0 … cassettes − 1 inside a SUMO module. Cassettes run in the opposite direction
  to the sector numbers: seen from the sample, clockwise.
- **Plane**: the two gas sides of the cathode in a cassette. Plane 1 is on the side of the
  next cassette. In the endcap geometry code and its documents, cassette *K* holds the anode
  planes 2*K* and 2*K* + 1 of its SUMO module; the plane of the ID is the anode plane within the
  cassette, so the anode plane number is 2 · cassette + plane.
- **Strip**: depth, away from the sample (CDT workbook: *vorne* → *hinten*, front → back).
  Strip 0 is at the front, nearest the sample, strip 15 at the back.
- **Wire**: across the SUMO module, from inner to outer (CDT workbook: *innen* → *außen*); wire 0
  has the smallest 2θ.

![SUMO modules, cassettes and planes](walkthrough/figs/endcap-type-numbering.svg)

![One endcap cassette: strips and the two cathode sides](walkthrough/figs/endcap-cassette-layers.svg)

**Strip and wire mean different things on the two detectors.** On the Mantle the strip
measures the scattering angle 2θ and the wire the depth; on the endcaps the strip measures
the depth and the wire the scattering angle. Both follow the CDT naming of the real
detectors.

## Where the numbers come from

| Field | Mantle | Endcaps |
|---|---|---|
| detector | `_MA_` in the volume name | `_EF_` / `_ER_` in the volume name |
| type | always 0 | `_T<N>` |
| sector | (`YY` − 1) / (`nM` + 1) + window start, integer division | `YY` − 1 + window start |
| cassette | (`YY` − 1) mod (`nM` + 1) − 1 | `_C<cc>` |
| plane, strip, wire | `_P<p>`, `_S<s>`, `_W<w>` | `_P<p>`, `_S<s>`, `_W<w>` |

`YY` is the imprint number in the physical volume name `av_XX_impr_YY_<logical name>_pv_ZZ`
that `G4AssemblyVolume::MakeImprint()` gives every placed voxel; it starts at 1. On the
endcaps each cassette is one assembly, imprinted once per sector, so `YY` counts the sectors.
On the Mantle one module imprint advances `YY` `nM` + 1 times (`nM` = 8 segments per module,
`MantleConfig`): once for the module, then once for each nested segment assembly, since
`MakeImprint` advances the counter of the parent assembly. The window start is the first
sector built (`module_first` on the Mantle, `sector_first_frontal` / `sector_first_rear` on the
endcaps): `YY` restarts at 1 in every build, however few sectors it covers.

`EventAction::WriteDetection` (`src/tracking/EventAction.cc`) decodes a detection;
`MantleDetectorBuilder` and `EndcapDetectorBuilder` fill the lookup tables from the same
numbers they place the volumes with.
