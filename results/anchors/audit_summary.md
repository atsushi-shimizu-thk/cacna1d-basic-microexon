# Local audit - which exon did the downstream anchor land on

Re-read from the miniprot GFFs and the genome slices by `audit_downstream_anchor.py`. Calls, null tests and
cassette sequences are not recomputed; this only re-reads and lists.

## 1. Result

- taxa audited **42** / not read **1** (section 4)
- downstream-anchor type of the first locus: **G-type 34** / **H-type 8**
- **comparison with the interval length recorded by T7: 0 mismatches** (all match)

**Downstream anchor of the locus used for the species call** = G-type **26** / H-type **8**

**Taxa whose species-call locus has an H-type anchor (the A-C interval contains the G-type exon: the search range widens, never narrows)**

| taxon | downstream anchor (8 aa) | T7 call | cassette |
| :-- | :-- | :-- | :-- |
| *Danio rerio* | `HYFTDAWN` | present | ICVQKKDRML |
| *Electrophorus electricus* | `HYFTDAWN` | present | LFVKKKDRKL |
| *Ictalurus punctatus* | `HYFTDAWN` | present | LFVPKKERVL |
| *Leucoraja erinacea* | `HYFADAWN` | present | VCVKKKERWL |
| *Mesocricetus auratus* | `HYFCDAWN` | absent? | - |
| *Oncorhynchus mykiss* | `HYFTDAWN` | present | LCVEKKDRDP |
| *Paramormyrops kingsleyae* | `HYFTDAWN` | present | LFVPKKERTL |
| *Polyodon spathula* | `HYFTDAWN` | present | LCVEKKKRVL |

### Where the cassette lies in intervals with an H-type anchor (`locate_cassette.py`)

| taxon | interval | cassette | offset from exon A end | other anchor-like exon in the interval | reading |
| :-- | --: | :-- | --: | :-- | :-- |
| *Danio rerio* | 5,714 | ICVQKKDRML | 2,274 | `GYFGDAWN` @5,397 | cassette upstream of the inner anchor (microexon position) |
| *Electrophorus electricus* | 1,413 | LFVKKKDRKL | 276 | none | no other anchor in the interval |
| *Ictalurus punctatus* | 2,333 | LFVPKKERVL | 138 | none | no other anchor in the interval |
| *Leucoraja erinacea* | 10,934 | VCVKKKERWL | 8,482 | none | no other anchor in the interval |
| *Mesocricetus auratus* | 14,198 | - | 10,176 | none | no other anchor in the interval |
| *Oncorhynchus mykiss* | 1,642 | LCVEKKDRDP | 302 | `GYFGDAWN` @965 | cassette upstream of the inner anchor (microexon position) |
| *Paramormyrops kingsleyae* | 1,371 | LFVPKKERTL | 244 | none | no other anchor in the interval |
| *Polyodon spathula* | 2,263 | LCVEKKKRVL | 639 | none | no other anchor in the interval |

## 2. All loci

| taxon | locus | type | downstream anchor (8 aa) | audit interval | T7 record | T7 call | comparison |
| :-- | --: | :-- | :-- | --: | --: | :-- | :-- |
| *Acipenser ruthenus* | 1 | H | `HYFTDAWN` | 2,288 | - | - | - |
| *Acipenser ruthenus* | 2 | H | `HYFTDAWN` | 2,201 | - | - | - |
| *Acipenser ruthenus* | 3 | H | `HYFMDAWN` | 406 | - | - | - |
| *Acipenser ruthenus* | 4 | H | `HYFCDAWN` | 10,026 | - | - | - |
| *Acipenser ruthenus* | 5 | H | `HYFCDAWN` | 11,905 | - | - | - |
| *Acipenser ruthenus* | 6 | G | `GYFGDPWN` | 291 | - | - | - |
| *Acipenser ruthenus* | 7 | G | `GYFGDPWN` | 281 | - | - | - |
| *Ambystoma mexicanum* | 1 | G | `GYFSDAWN` | 35,494 | - | - | - |
| *Balaenoptera musculus* | 1 | G | `GYFSDAWN` | 8,217 | 8,217 | present | match |
| *Balaenoptera ricei* | 1 | G | `GYFSDAWN` | 8,222 | 8,222 | present | match |
| *Balaenoptera ricei* | 2 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Bos taurus* | 1 | G | `GYFSDAWN` | 9,705 | 9,705 | present | match |
| *Bos taurus* | 2 | H | `HYFCDAWN` | 7,987 | 7,987 | absent | match |
| *Choloepus didactylus* | 1 | G | `GYFSDAWN` | 22,105 | 22,105 | present | match |
| *Choloepus didactylus* | 2 | H | `HYFCDAWN` | 22,258 | 22,258 | absent | match |
| *Choloepus didactylus* | 3 | H | `HYFTDAWN` | 252 | 252 | absent | match |
| *Cricetulus griseus* | 1 | G | `GYFSDAWN` | 5,599 | 5,599 | absent | match |
| *Cricetulus griseus* | 2 | H | `HYFADAWN` | 249 | 249 | absent | match |
| *Cricetulus griseus* | 3 | H | `HYFCDAWN` | 14,127 | 14,127 | absent | match |
| *Danio rerio* | 1 | H | `HYFTDAWN` | 5,714 | 5,714 | present | match |
| *Danio rerio* | 2 | H | `HYFADAWN` | 2,852 | 2,852 | absent | match |
| *Danio rerio* | 3 | H | `HYFVDAWN` | 1,574 | 1,574 | absent | match |
| *Danio rerio* | 4 | H | `HYFVDAWN` | 131 | 131 | absent | match |
| *Danio rerio* | 5 | H | `HYFIDAWN` | 130 | 130 | absent | match |
| *Dasypus novemcinctus* | 1 | G | `GYFSDAWN` | 8,572 | 8,572 | present | match |
| *Electrophorus electricus* | 1 | H | `HYFADAWN` | 1,174 | 1,174 | absent | match |
| *Electrophorus electricus* | 2 | H | `HYFVDAWN` | 3,656 | 3,656 | absent | match |
| *Electrophorus electricus* | 3 | H | `HYFMDAWN` | 132 | 132 | absent | match |
| *Electrophorus electricus* | 4 | H | `HYFTDAWN` | 1,413 | 1,413 | present | match |
| *Electrophorus electricus* | 5 | H | `HYFIDAWN` | 272 | 272 | absent | match |
| *Eubalaena glacialis* | 1 | G | `GYFSDAWN` | 8,324 | 8,324 | present | match |
| *Eubalaena glacialis* | 2 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Eubalaena glacialis* | 3 | H | `HYFCDAWN` | 13,254 | 13,254 | absent | match |
| *Heterocephalus glaber* | 1 | G | `GYFSDAWN` | 11,541 | 11,541 | present | match |
| *Hippopotamus amphibius* | 1 | G | `GYFSDAWN` | 9,255 | 9,255 | present | match |
| *Hippopotamus amphibius* | 2 | H | `HYFTDAWN` | 228 | 228 | absent | match |
| *Ictalurus punctatus* | 1 | H | `HYFTDAWN` | 1,727 | 1,727 | absent | match |
| *Ictalurus punctatus* | 2 | H | `HYFTDAWN` | 2,333 | 2,333 | present | match |
| *Ictalurus punctatus* | 3 | G | `GYFSDPWN` | 15,482 | 15,482 | absent | match |
| *Ictalurus punctatus* | 4 | H | `HYFTDAWN` | 135 | 135 | absent | match |
| *Ictalurus punctatus* | 5 | H | `HYFIDAWN` | 116 | 116 | absent | match |
| *Kogia breviceps* | 1 | G | `GYFSDAWN` | 8,538 | 8,538 | present | match |
| *Kogia breviceps* | 2 | H | `HYFTDAWN` | 231 | 231 | absent | match |
| *Lagenorhynchus albirostris* | 1 | G | `GYFSDAWN` | 8,987 | 8,987 | present | match |
| *Lagenorhynchus albirostris* | 2 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Latimeria chalumnae* | 1 | G | `GYFSDAWN` | 11,077 | 11,077 | present | match |
| *Latimeria chalumnae* | 2 | H | `HYFCDAWN` | 45,073 | 45,073 | absent | match |
| *Latimeria chalumnae* | 3 | H | `HYFCDAWN` | 629 | 629 | absent | match |
| *Latimeria chalumnae* | 4 | G | `GYFSDPWN` | 2,055 | 2,055 | absent | match |
| *Leucoraja erinacea* | 1 | H | `HYFADAWN` | 10,934 | 10,934 | present | match |
| *Leucoraja erinacea* | 2 | H | `HYFCDAWN` | 11,002 | 11,002 | absent | match |
| *Leucoraja erinacea* | 3 | G | `GYFGDPWN` | 6,443 | 6,443 | absent | match |
| *Loxodonta africana* | 1 | G | `GYFSDAWN` | 8,182 | 8,182 | present | match |
| *Loxodonta africana* | 2 | H | `HYFCDAWN` | 24,848 | 24,848 | absent | match |
| *Mesocricetus auratus* | 1 | G | `GRRGRAWV` | 2,622 | 2,622 | absent | match |
| *Mesocricetus auratus* | 2 | H | `HYFADAWN` | 245 | 245 | absent | match |
| *Mesocricetus auratus* | 3 | H | `HYFCDAWN` | 14,198 | 14,198 | absent? | match |
| *Mesoplodon densirostris* | 1 | G | `GYFSDAWN` | 8,449 | 8,449 | present | match |
| *Mesoplodon densirostris* | 2 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Monodelphis domestica* | 1 | G | `GYFSDAWN` | 13,095 | - | - | - |
| *Monodelphis domestica* | 2 | H | `HYFCDAWN` | 284 | - | - | - |
| *Monodelphis domestica* | 3 | H | `HYFCDAWN` | 28,413 | - | - | - |
| *Mus musculus* | 1 | G | `GYFSDAWN` | 5,413 | 5,413 | absent | match |
| *Mus musculus* | 2 | H | `HYFCDAWN` | 14,135 | 14,135 | absent | match |
| *Oncorhynchus mykiss* | 1 | H | `HYFADAWN` | 863 | 863 | absent | match |
| *Oncorhynchus mykiss* | 2 | H | `HYFADAWN` | 1,336 | 1,336 | absent | match |
| *Oncorhynchus mykiss* | 3 | H | `HYFTDAWN` | 1,642 | 1,642 | present | match |
| *Oncorhynchus mykiss* | 4 | H | `HYFTDAWN` | 1,685 | 1,685 | absent | match |
| *Oncorhynchus mykiss* | 5 | H | `HYFVDAWN` | 10,227 | 10,227 | absent | match |
| *Oncorhynchus mykiss* | 6 | H | `HYFIDAWN` | 229 | 229 | absent | match |
| *Oncorhynchus mykiss* | 7 | H | `HYFVDAWN` | 8,534 | 8,534 | absent | match |
| *Ornithorhynchus anatinus* | 1 | G | `GYFSDAWN` | 6,230 | 6,230 | present | match |
| *Ornithorhynchus anatinus* | 2 | G | `DYFSDPWN` | 5,278 | 5,278 | absent | match |
| *Ornithorhynchus anatinus* | 3 | H | `HYFCDAWN` | 288 | 288 | absent | match |
| *Paramormyrops kingsleyae* | 1 | H | `HYFADAWN` | 4,342 | 4,342 | absent | match |
| *Paramormyrops kingsleyae* | 2 | H | `HYFVDAWN` | 4,500 | 4,500 | absent | match |
| *Paramormyrops kingsleyae* | 3 | H | `HYFTDAWN` | 204 | 204 | absent | match |
| *Paramormyrops kingsleyae* | 4 | H | `HYFTDAWN` | 1,371 | 1,371 | present | match |
| *Paramormyrops kingsleyae* | 5 | H | `HYFMDAWN` | 160 | 160 | absent | match |
| *Peponocephala electra* | 1 | G | `GYFSDAWN` | 8,456 | 8,456 | present | match |
| *Peponocephala electra* | 2 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Peromyscus leucopus* | 1 | G | `GYFSDAWN` | 6,280 | 6,280 | absent | match |
| *Peromyscus leucopus* | 2 | H | `HYFADAWN` | 241 | 241 | absent | match |
| *Phocoena sinus* | 1 | G | `GYFSDAWN` | 8,423 | 8,423 | present | match |
| *Phocoena sinus* | 2 | H | `HYFTDAWN` | 231 | 231 | absent | match |
| *Physeter macrocephalus* | 1 | G | `GYFSDAWN` | 8,483 | 8,483 | present | match |
| *Physeter macrocephalus* | 2 | H | `HYFTDAWN` | 234 | 234 | absent | match |
| *Polyodon spathula* | 1 | H | `HYFTDAWN` | 2,263 | 2,263 | present | match |
| *Polyodon spathula* | 2 | G | `GYVEDAWN` | 1,693 | 1,693 | absent | match |
| *Polyodon spathula* | 3 | H | `HYFCDAWN` | 12,287 | 12,287 | absent | match |
| *Polyodon spathula* | 4 | H | `HYFMDAWN` | 849 | 849 | absent | match |
| *Polyodon spathula* | 5 | H | `HYFCDAWN` | 8,212 | 8,212 | absent | match |
| *Polyodon spathula* | 6 | G | `GYFGDPWN` | 239 | 239 | absent | match |
| *Polyodon spathula* | 7 | G | `GYFGDPWN` | 239 | 239 | absent | match |
| *Pseudorca crassidens* | 1 | G | `GYFSDAWN` | 8,449 | 8,449 | present | match |
| *Pseudorca crassidens* | 2 | H | `HYFCDAWN` | 13,653 | 13,653 | absent | match |
| *Pseudorca crassidens* | 3 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Rattus norvegicus* | 1 | G | `GYFSDAWN` | 4,879 | 4,879 | absent | match |
| *Rattus norvegicus* | 2 | H | `HYFCDAWN` | 13,852 | 13,852 | absent | match |
| *Sarcophilus harrisii* | 1 | G | `GYFSDAWN` | 15,403 | - | - | - |
| *Sarcophilus harrisii* | 2 | G | `GYFSDPWN` | 29,444 | - | - | - |
| *Sarcophilus harrisii* | 3 | tie | `NYFCDAWN` | 318 | - | - | - |
| *Sminthopsis crassicaudata* | 1 | G | `GYFSDAWN` | 13,872 | - | - | - |
| *Sminthopsis crassicaudata* | 2 | G | `GYFSDPWN` | 32,557 | - | - | - |
| *Sminthopsis crassicaudata* | 3 | tie | `NYFYDAWN` | 321 | - | - | - |
| *Sotalia guianensis* | 1 | G | `GYFSDAWN` | 8,661 | 8,661 | present | match |
| *Sotalia guianensis* | 2 | H | `HYFCDAWN` | 13,691 | 13,691 | absent | match |
| *Sus scrofa* | 1 | G | `GYFSDAWN` | 8,307 | 8,307 | present | match |
| *Tachyglossus aculeatus* | 1 | G | `GYFSDAWN` | 6,244 | 6,244 | present | match |
| *Tachyglossus aculeatus* | 2 | H | `HYFCDAWN` | 280 | 280 | absent | match |
| *Tachyglossus aculeatus* | 3 | G | `DYFSDPWN` | 5,455 | 5,455 | absent | match |
| *Tursiops truncatus* | 1 | G | `GYFSDAWN` | 8,458 | 8,458 | present | match |
| *Tursiops truncatus* | 2 | H | `HYFCDAWN` | 13,673 | 13,673 | absent | match |
| *Tursiops truncatus* | 3 | H | `HYFTDAWN` | 229 | 229 | absent | match |
| *Vombatus ursinus* | 1 | G | `GYFSDAWN` | 14,560 | - | - | - |
| *Vombatus ursinus* | 2 | H | `HYFCDAWN` | 33,726 | - | - | - |
| *Vombatus ursinus* | 3 | H | `HYFCDAWN` | 318 | - | - | - |
| *Xenopus laevis* | 1 | G | `GYFSDAWN` | 2,568 | - | - | - |
| *Xenopus laevis* | 2 | G | `GYFSDAWN` | 2,719 | - | - | - |
| *Xenopus laevis* | 3 | H | `HYFCDAWN` | 23,022 | - | - | - |
| *Xenopus laevis* | 4 | H | `HYFCDAWN` | 19,416 | - | - | - |
| *Xenopus laevis* | 5 | H | `HYFCDAWN` | 280 | - | - | - |
| *Xenopus tropicalis* | 1 | G | `GYFSDAWN` | 3,038 | - | - | - |
| *Xenopus tropicalis* | 2 | H | `HYFCDAWN` | 25,059 | - | - | - |
| *Xenopus tropicalis* | 3 | H | `HYFCDAWN` | 904 | - | - | - |

## 3. How to read

The downstream anchor is not searched with a regular expression: it is the exon on which miniprot placed human
query residue 1263 onward, so whether it is G- or H-type depends on which member resembles the query more in
that taxon. An H-type hit makes the A-C interval contain the G-type exon, i.e. the interval widens; the cassette
lies right below exon A, so widening cannot hide it (only narrowing could).

## 4. Not read ("cannot read" is not "absent")

| taxon | reason |
| :-- | :-- |
| *Oryzias latipes* | no-bracket |
