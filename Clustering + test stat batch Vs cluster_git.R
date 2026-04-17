############################################################
# Analyse PCA + HCPC sur données non corrigées, LOESS et ComBat
# Objectif :
# 1. Charger les jeux de données
# 2. Vérifier la cohérence des variables communes
# 3. Exporter les bases harmonisées
# 4. Réaliser une PCA suivie d’une HCPC
# 5. Exporter les résultats de clustering
# 6. Tester l’association entre batch et cluster
############################################################

############################
# 1. Définition du répertoire de travail
############################

setwd("")

############################
# 2. Chargement des librairies
############################

library(readxl)
library(FactoMineR)
library(Factoshiny)
library(rcompanion)
############################
# 3. Chargement des bases de données
############################

# Données sans correction
Without_Correction <- read_excel(
  "Without_Correction_true.xlsx",
  sheet = "Data_P3"
)

# Données corrigées par LOESS
LOESS_Correction <- read_excel(
  "LOESS_Correction_f.xlsx",
  sheet = "LOESS_Correction"
)

# Données corrigées par ComBat
Combat_Correction <- read_excel(
  "Combat_Correction.xlsx",
  sheet = "Combat_Correction"
)

############################
# 4. Vérification de la cohérence des variables
#    et sélection des variables communes
############################

# Identifier les variables communes entre les jeux de données
common_vars <- Reduce(
  intersect,
  list(
    colnames(Without_Correction),
    colnames(LOESS_Correction),
    colnames(Combat_Correction)
  )
)

# Nombre de variables communes
length(common_vars)

# Restriction des trois bases aux variables communes
Without_Correction_true <- Without_Correction[, common_vars]
LOESS_Correction_true   <- LOESS_Correction[, common_vars]
Combat_Correction_true  <- Combat_Correction[, common_vars]

############################
# 5. Export des bases harmonisées
############################

write.csv2(Without_Correction_true, "Without_Correction_true.csv", row.names = FALSE)
write.csv2(LOESS_Correction_true,   "LOESS_Correction_true.csv", row.names = FALSE)
write.csv2(Combat_Correction_true,  "Combat_Correction_true.csv", row.names = FALSE)

############################
# 6. Analyse PCA + HCPC : données sans correction
############################

# Interface exploratoire optionnelle
Factoshiny(Without_Correction_true)

# PCA
res.PCA_WC <- PCA(
  Without_Correction_true,
  quali.sup = c(1, 2, 4),
  quanti.sup = c(3),
  graph = FALSE
)

# HCPC
res.HCPC_WC <- HCPC(
  res.PCA_WC,
  nb.clust = 6,
  consol = FALSE,
  graph = FALSE
)

# Visualisation
plot.HCPC(res.HCPC_WC, choice = "tree", title = "Arbre hiérarchique - Sans correction")
plot.HCPC(res.HCPC_WC, choice = "map", draw.tree = FALSE, title = "Plan factoriel - Sans correction")
plot.HCPC(
  res.HCPC_WC,
  choice = "3D.map",
  ind.names = FALSE,
  centers.plot = FALSE,
  angle = 60,
  title = "Projection 3D - Sans correction"
)

# Données clusterisées
Without_Correction_clust <- res.HCPC_WC$data.clust

############################
# 7. Analyse PCA + HCPC : données corrigées par LOESS
############################

# Interface exploratoire optionnelle
Factoshiny(LOESS_Correction_true)

# PCA
res.PCA_LOESS <- PCA(
  LOESS_Correction_true,
  quali.sup = c(1, 2, 4),
  quanti.sup = c(3),
  graph = FALSE
)

# HCPC
res.HCPC_LOESS <- HCPC(
  res.PCA_LOESS,
  nb.clust = 3,
  consol = FALSE,
  graph = FALSE
)

# Visualisation
plot.HCPC(res.HCPC_LOESS, choice = "tree", title = "Arbre hiérarchique - LOESS")
plot.HCPC(res.HCPC_LOESS, choice = "map", draw.tree = FALSE, title = "Plan factoriel - LOESS")
plot.HCPC(
  res.HCPC_LOESS,
  choice = "3D.map",
  ind.names = FALSE,
  centers.plot = FALSE,
  angle = 60,
  title = "Projection 3D - LOESS"
)

# Données clusterisées
LOESS_Correction_clust <- res.HCPC_LOESS$data.clust

############################
# 8. Analyse PCA + HCPC : données corrigées par ComBat
############################

# Interface exploratoire optionnelle
Factoshiny(Combat_Correction_true)

# PCA
res.PCA_ComBat <- PCA(
  Combat_Correction_true,
  quali.sup = c(1, 2, 4),
  quanti.sup = c(3),
  graph = FALSE
)

# HCPC
res.HCPC_ComBat <- HCPC(
  res.PCA_ComBat,
  nb.clust = 3,
  consol = FALSE,
  graph = FALSE
)

# Visualisation
plot.HCPC(res.HCPC_ComBat, choice = "tree", title = "Arbre hiérarchique - ComBat")
plot.HCPC(res.HCPC_ComBat, choice = "map", draw.tree = FALSE, title = "Plan factoriel - ComBat")
plot.HCPC(
  res.HCPC_ComBat,
  choice = "3D.map",
  ind.names = FALSE,
  centers.plot = FALSE,
  angle = 60,
  title = "Projection 3D - ComBat"
)

# Données clusterisées
Combat_Correction_clust <- res.HCPC_ComBat$data.clust

############################
# 9. Export des résultats de clustering
############################

write.csv2(Without_Correction_clust, "Without_Correction_clust.csv", row.names = FALSE)
write.csv2(LOESS_Correction_clust,   "LOESS_Correction_clust.csv", row.names = FALSE)
write.csv2(Combat_Correction_clust,  "Combat_Correction_clust.csv", row.names = FALSE)

############################
# 10. Test du lien entre batch et cluster
#     + taille d'effet avec le V de Cramér
############################

# Conversion en data.frame
Without_Correction_clust <- as.data.frame(Without_Correction_clust)
LOESS_Correction_clust   <- as.data.frame(LOESS_Correction_clust)
Combat_Correction_clust  <- as.data.frame(Combat_Correction_clust)

### Sans correction
tab_WC <- table(Without_Correction_clust$batch, Without_Correction_clust$clust)
chisq_WC <- chisq.test(tab_WC)
cramer_WC <- cramerV(tab_WC)

### Correction LOESS
tab_LOESS <- table(LOESS_Correction_clust$batch, LOESS_Correction_clust$clust)
chisq_LOESS <- chisq.test(tab_LOESS)
cramer_LOESS <- cramerV(tab_LOESS)

### Correction ComBat
tab_ComBat <- table(Combat_Correction_clust$batch, Combat_Correction_clust$clust)
chisq_ComBat <- chisq.test(tab_ComBat)
cramer_ComBat <- cramerV(tab_ComBat)

# Affichage des résultats
chisq_WC
cramer_WC

chisq_LOESS
cramer_LOESS

chisq_ComBat
cramer_ComBat