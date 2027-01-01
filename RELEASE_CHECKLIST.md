# Release and manuscript checklist

## Verified for the v1.1.0 documentation review

- [x] Compare the GitHub tag at `5a623d79698d5bccb01f437a789227902bdc954c` with the pre-review main snapshot at `8e522a8908420aea3bbef9745c9b7426be02a764`. Only the root README differed.
- [x] Check 10 main figures, seven supplementary figures, local links and script paths in the revised README.
- [x] Check the 39 risk manifest entries and 3,000 primary held-out predictions across ten repeats.
- [x] Compare the four primary method means with the saved replicate metrics and run the R audit on all five risk analyses. This checks stored outputs without refitting the original DE methods.
- [x] Check [DataCite registration](https://api.datacite.org/dois/10.5281/zenodo.25878420) for the 2027 software record. The registered creator is Md Tariqul Islam. The metadata records v1.1.0, CC BY 4.0 and the pre-rename GitHub tag URL. This describes the deposit and does not assign new rights to third-party inputs.

## Before submission

- [ ] Download the [Zenodo deposit](https://zenodo.org/records/25878420) and check its file inventory, sizes and repository-provided checksums. Compare the extracted relative paths and file bytes against the tagged GitHub tree after removing the outer directory. Record differences, including any export exclusions.
- [ ] Obtain coauthor approval for the manuscript author list, order, affiliations, contributions and disclosures. Keep the original course credits separate from the registered software creator.
- [ ] Check the target journal’s reference, data availability, anonymization and figure requirements. Use the renamed repository and version-specific DOI in the submission.
- [ ] If claiming independent end-to-end reproduction, regenerate the simulations and original model checkpoints and rerun the full benchmark in a separate environment.

## Repeat the local checks

From a clean main checkout, run the [repository checks](README.md#repository-checks). Preserve the JSON and R audit output with the tested commit. The scripts do not verify external archives or approve authorship.
