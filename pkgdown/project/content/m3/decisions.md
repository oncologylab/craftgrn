*   PANC1 and AsPC1 main results use unweighted edges (every retained edge = 1) with a 40,000-iteration EM limit.
*   K is chosen by the fixed screen + one-SE rule, with the screen shown on the K-selection page (option C).
*   T cells: in vivo only for now; in vivo and in vitro are never mixed in one consensus.
*   T cells in vivo: Modules 1-2 centred within cell type, graphs r .5/.3/.3, 40,000 iterations.
*   Report expression for PANC1 / AsPC1 = DESeq2 median-of-ratios within each cell line, from raw counts.
*   The HTML lets users choose footprint normalization (original, median-of-ratios, quantile) and sum vs mean per edge.
*   Pathways follow the HPAFII local-enrichly setup; T cells use the seven libraries plus ImmuneSigDB.
*   "binary" stays in file names for unweighted edges.
*   Results live on Box in a flat layout (README per folder, archive/ for older results), with a local server copy that excludes archives.
