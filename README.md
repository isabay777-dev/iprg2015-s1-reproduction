# Reproduce Supplementary Table S1

Download iPRG2015_targeted_only.mzTab.gz from [PRIDE PXD010981](https://www.ebi.ac.uk/pride/archive/projects/PXD010981). Run `python3 replay_iprg2015.py /path/to/iPRG2015_targeted_only.mzTab.gz`. The script uses the Python standard library and verifies the original compressed-file checksum. It compares all four groups of estimates against the delivered supplementary table.

The parameters are transcribed by machine from the manuscript and the frozen interval-calibration record. No model fitting is performed. The included identifier list is a dated snapshot of the [UniProt yeast reference proteome](https://www.uniprot.org/proteomes/UP000002311).

## Release scope

This archive reproduces Supplementary Table S1 for the OpenMS iPRG2015 analysis. The raw source and trained model are not bundled. The PRIDE file is retrieved from its original repository. Source attributions and the external inputs are documented in Supplementary_sources.md.
