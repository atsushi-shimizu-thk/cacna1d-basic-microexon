# retrieval — where the shipped inputs came from

Nothing in `reproduce/run_offline.sh` downloads anything: every number is computed from the files under `data/`.
`scripts/retrieval/fetch_public_data.sh <out_dir> [genomes|junctions|structures|all]` re-downloads the same public
records from their sources, for anyone who wants to rebuild the inputs rather than use the shipped ones.

| input | source | as shipped |
| :-- | :-- | :-- |
| genome assemblies (51) and one cDNA | NCBI (accessions and retrieval dates in `data/ledger/table_s1_source.tsv` = Table S1); GCA_/GCF_ through NCBI `datasets`; three WGS projects (`JAMYXN01`, `CACTIF01`, `JADDYA01`) by hand | per-taxon locus slices in `data/anchors/`, `data/paralogs/`, `data/neutral/` (whole genomes are not shipped) |
| splice junctions | recount3/Snaptron: `gtexv2` and `srav3h` (`regions=CACNA1D`, accessed 2026-09-04), `srav1m` (`regions=Cacna1d`, accessed 2026-09-01); GTEx sample table `gtexv2/samples?all=1` | `data/junctions/` (md5 of the original downloads in `MANIFEST.tsv`) |
| chromosome sequence | UCSC hg38 chr3, mm39 chr14 | locus slices in `data/junctions/` (`make_slices.py verify` checks them against the full chromosomes) |
| structures | RCSB PDB 7UHF, 7UHG, 8E59, 8E5A (retrieved 2026-09-01) | `data/structure/*.cif.gz` (md5 in `SOURCES.tsv`) |

**Public records change.** A second download of the *Monodelphis domestica* MonDom5 assembly (GCF_000002295.2) on
2026-09-29 returned a compressed file of 1,149,821,677 bytes, against 1,116,944,477 bytes on 2026-09-04; the
mMonDom1.pri file (1,126,461,971 bytes) was used in both cases and is the assembly analyzed. Snaptron compilations
and PDB entries can likewise be re-released. A fresh download should be compared with the shipped inputs by sequence
and by the md5 of the original files listed in the manifests, not expected to be byte-identical.
