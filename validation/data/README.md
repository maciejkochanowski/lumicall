# kemis_elisa_od.csv

Optical densities of 627 negative and 347 positive reference sera measured with two
SARS-CoV-2 spike IgG ELISAs: the in-house KEMRI-Wellcome Trust Research Programme assay
(`kwtrp_od`) and the InBios SCoV-2 Detect IgG ELISA (`inbios_od`). Used by
`validation/kemis.py` to check false-positive control on real negative distributions.

Source: Kutima B, Kagucia W, Mwai K, Kimani M, Sigilai A, Mugo D, Karani A, Akech D,
Toroitich M, Karia B, Tuju J, Ziraba AK, Bigogo G, Ochieng C, Onyango C, Lidechi S,
Munywoki PK, Uyoga S, Adetifa IMO, Ochola-Oyier LI, Bejon P, Scott JAG, Agweyu A,
Warimwe GM, Nyagwange J. Replication Data for: Comparative performance of the InBios
SCoV-2 Detect IgG ELISA and the in-house KWTRP ELISA in detecting SARS-CoV-2 spike IgG
antibodies in Kenyan populations. Harvard Dataverse, version 2 (2024),
doi:10.7910/DVN/FOYVMT. Licence: CC BY 4.0.

Derived from `InBios_KWTRP_true_cat_230523_anon.csv` (SHA-256
2e9fc8c8204e7b37a51990adbb8dcbdb5f0e724b1f8bf95a1fff6b3519725d36) inside `datasets.zip`
(Dataverse file 7289724, MD5 663afdd82fee8062947dadf4e9d3d388), keeping these columns:

| column | source column |
| --- | --- |
| sample_id | newSampleID |
| status | first word of category ("negative gold standard samples", "positive gold standard samples") |
| cohort | Sampletype |
| kwtrp_od | Spike_OD |
| inbios_od | InBios_OD |

No values were changed. SHA-256 of this file:
ebcf9b1eece2aa4e6fc14a969678113c4f78b9c05de8661a5b0aeab6ccd9235d.
