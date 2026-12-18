# Binary datasets from the SGTE collection

We thank Bengt Hallstedt and SGTE for compiling and openly publishing the SGTE collection of binary
datasets, which made the systematic evaluation of binary liquid descriptions in OpenLMPD possible.

**Reference:** B. Hallstedt, The SGTE collection of binary datasets, Calphad 89 (2025) 102833.
Paper: https://doi.org/10.1016/j.calphad.2025.102833
Complete collection (2773 datasets for 1238 binary systems): supplementary data of the article,
available from the article page linked above.

**Files in this folder:** the 172 datasets evaluated in the OpenLMPD paper (Supplementary Table S3),
redistributed unchanged. `binary_assessments_evaluated.csv` lists them with the original reference
from the file header, the DOI and the results of the evaluation. For other binary systems, download
the complete collection and place the `.tdb` files in this folder; `openlmpd.api.load_tdb()` finds a
file by its name without `.tdb` (e.g. `AlCu-04Wit`).

**License:** Creative Commons Attribution 4.0 International (CC BY 4.0), as published with the
article. https://creativecommons.org/licenses/by/4.0/
**Changes:** none.

If you use a dataset, please cite the original assessment (given in the header of each file) and
the collection.
