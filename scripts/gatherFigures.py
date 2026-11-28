import sys
import os
import shutil
import re
import pandas as pd

#This script tidys up outputs used in our figures and makes them look a bit nicer

inPDF = sys.argv[1]
inCSV = sys.argv[2]
inTree = sys.argv[3]

outPDF = sys.argv[4]
outCSV = sys.argv[5]
outTree = sys.argv[6]

os.makedirs('figures',exist_ok=True)

#Fig2: just copy over the file into figures directory
shutil.copy(inPDF, outPDF)

#Fig4-csv: reorder the rows according to the tree and the columns according to the pathway order
colOrder = ["GAPDH","PGK","ENO1_2_3","pfkA","adhE","GPI","PK","FBA","TPI","glk"]
rowOrder = """GCA_002847685.2, Dermabacter hominis
GCA_002847825.1, Kytococcus schroeteri
GCA_019890915.1, Micrococcus luteus
GCA_002847765.1, Alloscardovia omnicolens
GCA_002861965.1, Gardnerella vaginalis
GCA_002871635.1, Gardnerella leopoldii
GCA_002871815.1, Bifidobacterium breve
GCA_030218925.1, Bifidobacterium dentium
GCA_002861815.1, Lactobacillus crispatus
GCA_007785995.1, Lactobacillus gasseri
GCA_008727025.1, Lactobacillus jensenii
GCA_008728115.1, Lactobacillus mulieris
GCA_030218525.1, Lactobacillus paragasseri
GCA_030226495.1, Lactobacillus iners
GCA_030226535.1, Lactobacillus delbrueckii
GCA_002940945.1, Limosilactobacillus pontis
GCA_002884585.1, Streptococcus agalactiae
GCA_008727075.1, Streptococcus anginosus
GCA_030218565.1, Streptococcus oralis
GCA_030218815.1, Streptococcus mitis
GCA_002884955.3, Aerococcus loyolae
GCA_003286645.3, Aerococcus tenax
GCA_003286795.2, Aerococcus urinae
GCA_008726885.1, Aerococcus mictus
GCA_030222485.2, Globicatella sanguinis
GCA_030230945.1, Enterococcus faecalis
GCA_030225245.1, Staphylococcus warneri
GCA_030225265.1, Staphylococcus epidermidis
GCA_002884815.1, Gardnerella piotii""".split("\n")

ptmTable = pd.read_csv(inCSV, header=[0,1], index_col=0, dtype=str)

# Rows are labelled "UMB####, Species, GCA_#########.#" and species names in
# index_umb_taxa_gca.tsv can change, so match rows on the assembly accession
# (stable) and keep the poster's row order. Labels use the current species name.
accession = re.compile(r"GC[AF]_[0-9]+\.[0-9]+")
dataRows = {}
for label in ptmTable.index:
    m = accession.search(str(label))
    if m:
        species = [p for p in str(label).split(", ") if p != m.group() and not p.startswith("UMB")]
        dataRows[m.group()] = (label, ", ".join(species))
orderAccessions = [accession.search(r).group() for r in rowOrder]
missing = [a for a in orderAccessions if a not in dataRows]
if missing:
    print("WARNING: assemblies in the figure order but not in the PTM table:", missing, file=sys.stderr)
extra = sorted(set(dataRows) - set(orderAccessions))
if extra:
    print("Note: assemblies not in the original figure were left out:", extra, file=sys.stderr)
keep = [a for a in orderAccessions if a in dataRows]
ptmTable = ptmTable.loc[[dataRows[a][0] for a in keep]]
ptmTable.index = [f"{a}, {dataRows[a][1]}" for a in keep]
# proteins with no sites passing the min_ptms_freq cutoff are absent from the table
presentProteins = set(ptmTable.columns.get_level_values(0))
droppedProteins = [c for c in colOrder if c not in presentProteins]
if droppedProteins:
    print("Note: proteins with no sites passing the PTM frequency cutoff were left out:", droppedProteins, file=sys.stderr)
ptmTable = ptmTable[[c for c in colOrder if c in presentProteins]]
ptmTable.to_csv(outCSV)

#Fig4-tree/pdf: copy over
shutil.copy(inTree, outTree)
