# Third-party data shipped with craftgrn: motif matrices

The packages ship position frequency matrices from two public motif collections (`shared/motifs/<genome>.jaspar`
and the `motif.jaspar` files inside model archives). Statements below were read on 2026-12-10 from the
official pages; this note is not legal advice.

## HOCOMOCO v13

- Terms: "HOCOMOCO motif collection is distributed under WTFPL." The same section adds: "If you prefer more
  standard licenses, feel free to treat WTFPL as CC-BY."
  Source: https://hocomoco14.autosome.org/downloads_v13 ("License:" section; the old address
  https://hocomoco13.autosome.org/ redirects there). WTFPL text: http://www.wtfpl.net/
- Redistribution: allowed without conditions under WTFPL (or under CC BY with attribution, if that reading is chosen).
- Citation the site lists (not stated as a requirement): Vorontsov IE, Kulakovskiy IV, et al. HOCOMOCO in 2024:
  a rebuild of the curated collection of binding models for human and mouse transcription factors.
  Nucleic Acids Res. (gkad1077, published 2023-11-16). https://doi.org/10.1093/nar/gkad1077
- Note: the page marks v13 as outdated (v14 is current); the full v13 release is archived at
  https://zenodo.org/records/14883878 (its own licence field not checked).

## JASPAR 2024

- Terms: the JASPAR site "is licensed under the Creative Commons Attribution 4.0 International License"
  (http://creativecommons.org/licenses/by/4.0/); the About page also says the data "can be used with no
  restrictions (open source)". Source: https://jaspar.elixir.no/about/ (https://jaspar.genereg.net/about/
  redirects there). No separate licence for the matrix files is stated.
- Redistribution: allowed under CC BY 4.0 with attribution (credit, licence link, indication of changes).
- Citation for the release we ship (from https://jaspar.elixir.no/faq/): Rauluseviciute I, et al. JASPAR 2024:
  20th anniversary of the open-access database of transcription factor binding profiles. Nucleic Acids Res.
  2024;52(D1):D174-D182. https://doi.org/10.1093/nar/gkad1059 (the site now presents JASPAR 2026 as current).

## What the packages need to do (proposal for the user)

1. Keep this attribution in the packages: an `inst/COPYRIGHTS` (R) / a section in the Python package README
   and sdist, naming both collections, their licences and the two citations above.
2. R DESCRIPTION: keep the package licence for the code and add `Copyright: see inst/COPYRIGHTS`; CC BY 4.0
   and WTFPL are both compatible with MIT / GPL code distribution (data files keep their own licence).
3. State in the documentation (`?predict_tfbs`, Python docs) that motif scores use HOCOMOCO v13 primary
   matrices where available, otherwise JASPAR 2024, and some H3K27ac models use JASPAR 2024 matrices they
   were trained on (recorded per model in the registry columns `motif_A` / `motif_K`).
