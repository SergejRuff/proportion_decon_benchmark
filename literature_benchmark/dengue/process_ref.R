library(Seurat)


# ----- #
# Paths #
# ----- #

path_sc = "G:/tiergenomik/AG_bioinf/research/Ruff_Sergej/08_datacollection/dengue/sc/sc_2/dengue_blood.rds"


den_sc = readRDS(path_sc)

print(unique(den_sc$cell_type))

print(unique(den_sc$disease_subtype))
