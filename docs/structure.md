# structure — the insertion point in the deposited CaV1.3 structures

Manuscript: §2.3 (Structural context), §5.12, Figure 2 and its legend, Supplementary S4.6, Table 9 (PDB row).

## Inputs (`data/structure/`)

| file | content |
| :-- | :-- |
| `7UHF.cif.gz`, `7UHG.cif.gz`, `8E59.cif.gz`, `8E5A.cif.gz` | RCSB PDB mmCIF files as retrieved on 2026-09-01 (gzip of the unmodified files; md5 of the uncompressed files in `SOURCES.tsv`) |
| `SOURCES.tsv` | title, method, resolution, latest revision date, md5, role of each entry |
| `uniprot_Q01668_tm.tsv` | the 24 transmembrane segments of UniProt Q01668 (CACNA1D), with the sign used to orient the membrane normal in Figure 2 |

The RCSB search for human CaV1.3 returned five entries (7UHF, 7UHG, 8E59, 8E5A, 8E5B); four were retrieved and are
the ones analyzed. No coordinates are built, refined or moved anywhere in this area. Residue numbers are the
deposited author numbering, which matches UniProt Q01668 (anchors LKVIAFKPK = 1254–1262, GYFSDAW = 1263–1269).

## Scripts (`scripts/structure/`, run all with `bash scripts/structure/run.sh`)

| script | output | what it does |
| :-- | :-- | :-- |
| `secondary_structure.py` | `secondary_structure.tsv`, `dssp/*.dssp`, `dssp_7UHF_A.json` | DSSP (mkdssp 4.2.2) on each entry; also the deposited `_struct_conf` annotation and PyMOL `dss`, for comparison, over 1225–1290 of chain A |
| `sasa.py` | `sasa.tsv` | per-residue SASA of 1252–1272 in the context of all protein chains; numpy Shrake–Rupley and PyMOL `get_area` (probe 1.4 Å) |
| `membrane_side.py` | `membrane_side.tsv` | membrane normal and midplane from the 24 UniProt TM segments; signed distance of the TM ends, K1262 (CA, NZ), G1263 and the connector 1260–1267 ("exposed to the cytoplasm", §2.3, §5.12) |
| `graft_offset.py` | `graft_offset.tsv` | idealized 26-residue segment (upstream anchor + ten residues + downstream anchor) superposed on the deposited upstream anchor; CA displacement of the downstream anchor; four backbones × two builders (numpy NeRF, PyMOL `fab`) |
| `make_fig2.py` | `Figure2_insertion_point.pdf/.png`, `fig2_[abc].png` | Figure 2 drawn from 7UHF by script (PyMOL); cartoon secondary structure from the stored DSSP assignment; camera computed from the membrane normal and the S2/S3 axes, not set by hand |
| `check_values.py` | — | checks every structure number printed in the manuscript (standard library only) |

`mkdssp` and `pymol-open-source` are optional. Without them the stored DSSP files and PyMOL rows are used,
Figure 2 is not re-rendered, and `run.sh` says so. With them, the DSSP assignment is regenerated and compared with
the stored one, and Figure 2 is re-rendered and compared by md5 (PyMOL version recorded in `fig2_pymol_version.txt`;
a different PyMOL version is expected to change the bytes, not the picture).

## Results (7UHF unless stated)

- All four entries have every residue of 1240–1288 in chain A.
- SASA: K1262 190.6 Å² (PyMOL) / 190.6 Å² (numpy); G1263 24.7 / 24.4 Å². K1262 has the largest SASA in 1252–1272
  in all four entries with both implementations.
- Secondary structure, 1225–1290:

| entry | DSSP | PyMOL dss | deposited annotation |
| :-- | :-- | :-- | :-- |
| 7UHF | H 1231–1259; 1260–1267 bend/turn; H 1268–1282 | H 1231–1259, **1261–1266**, 1268–1282 | H 1230–1260; 1261–1266 not helix; H 1267–1283 |
| 7UHG | H 1231–1259; **H 1261–1264**; H 1268–1287 | H 1231–1259, 1264–1266, 1268–1287 | H 1230–1265, 1267–1288 |
| 8E59 | H 1231–1259; **3₁₀ 1264–1266**; H 1268–1286 | H 1231–1259, 1261–1266, 1268–1287 | H 1230–1260, 1263–1287 |
| 8E5A | H 1231–1256; **H 1261–1264**; H 1268–1283 | H 1231–1259, 1261–1266, 1268–1286 | H 1230–1257, 1260–1265, 1267–1287 |

  The S2–S3 connector is resolved and ordered in all four entries. Its secondary structure is **not assigned in
  the manuscript**: the three sources disagree in both directions across the four entries (the deposited annotations
  are more helical than DSSP in three of them), and at 3.0–3.3 Å a six-residue helix call reflects the refinement as
  much as the map. The DSSP spans are used only to draw the Figure 2 cartoon, and the legend says so.

- Membrane side (`membrane_side.tsv`): in all four entries the connector lies 12.4–17.5 Å on the cytoplasmic side of
  the midplane, beyond the mean cytoplasmic end of the TM segments (11.1–11.2 Å); K1262 CA −15.2 to −16.5 Å. This agrees
  with the UniProt topology (IV-S2 runs extracellular → cytoplasm, IV-S3 cytoplasm → extracellular).

- Graft trials (`graft_offset.tsv`, downstream anchor CA displacement, min–max over 1263–1269, 7UHF):

| backbone | PyMOL fab | numpy NeRF |
| :-- | :-- | :-- |
| α-helix | 16.7–35.8 Å | 17.0–36.4 Å |
| antiparallel β | 42.9–65.4 Å | 45.3–73.3 Å |
| parallel β | 40.8–64.0 Å | 42.3–69.3 Å |
| flat | 44.4–65.2 Å | 47.9–77.0 Å |

  Over all four entries: α 16.5–36.8 Å, other backbones 40.8–77.3 Å; the two builders, with the same φ/ψ, differ by up to
  ~12 Å for extended backbones; the upstream-anchor superposition itself has RMSD 2.7–6.0 Å. The value first circulated
  (43–65 Å) is the PyMOL `fab` antiparallel-β row. **No graft distance is quoted in the manuscript**: the number depends
  on an arbitrary backbone and is dominated by the misfit of the idealized segment to the real anchor, and it supported
  only a negative statement (no model was built). The trials are kept here as the record.

## Status

All structure statements of the manuscript as corrected on 2026-09-29 are checked by `check_values.py` (no pending
items): SASA, missing residues, K1262 the most exposed residue, the DSSP spans drawn in Figure 2, the UniProt spans named
in its legend, the cytoplasmic face, and the fact that the connector's secondary structure is not assigned.
