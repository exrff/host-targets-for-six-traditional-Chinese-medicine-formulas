# Matched-background transcriptional profiling of 145 Chinese medicinal materials

Analysis and figure code for the secondary analysis of a targeted expression screen in differentiated human THP-1 cells. The analysis compares Gene Ontology readouts of tissue repair, inflammation and other immune regulation and examines how the measured gene range affects their interpretation.

## Reproduction

Use Python 3.11. Run the commands from this directory.

```sh
python -m pip install -r requirements.txt
python scripts/reproduce_analysis.py primary
python scripts/reproduce_analysis.py processes
python scripts/plot_fig_layout.py
```

Before running these commands, extract the article's Online Resource 1 (`ESM_1.zip`) into this directory so that `Supplementary_Tables/` is present. The analysis commands also require `inputs/` from Online Resource 4 (`ESM_4.zip`). To keep the analysis inputs elsewhere, set `RESPONSE_MAP_INPUTS` to their `inputs/` directory. The figure command reads the frozen result tables in Online Resource 1 and writes to `figures/`. Scores and audit outputs from the analysis commands are written to `analysis/`.

The original expression screen is available through the [Molecular Compendium of Materia Medica](https://mcmm.capitalbio.com/). The independent expression series are available through [Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/) under GSE97615, GSE97616, GSE208041, GSE193336, GSE199947 and GSE148986. The published cytokine measurements are from [Shin et al. (2010)](https://doi.org/10.38212/2224-6614.2227). Input identities and processing are described in the article's supplementary materials.

The treatment-label and matched-gene cutoff flags count strict exceedances. Differences within an absolute tolerance of `1e-12` plus `1e-12` times the absolute cutoff are ties. The archived scores and the plotting configuration use the same rule.
