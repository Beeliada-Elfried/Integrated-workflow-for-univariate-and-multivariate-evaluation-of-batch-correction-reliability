############################################################
# Tests statistiques sur les isotopes
# Objectif :
# Comparer les distributions observées (without, loess, combat)
# à la distribution théorique à l’aide du test de Wilcoxon apparié
############################################################

############################
# 1. Chargement des librairies
############################

# (Aucune librairie externe requise pour wilcox.test)

############################
# 2. Chargement des données
############################

# Adapter le chemin si nécessaire (idéalement relatif pour Git)
IR <- read.csv2("IR_data.csv")

############################
# 3. Vérification des données
############################

# Vérifier la présence des colonnes nécessaires
required_cols <- c("without", "loess", "combat", "theoretical")

if (!all(required_cols %in% colnames(IR))) {
  stop("Les colonnes requises sont manquantes dans le dataset.")
}

############################
# 4. Tests de Wilcoxon appariés
############################

# Sans correction vs théorique
wilcox_without <- wilcox.test(
  IR$without,
  IR$theoretical,
  paired = TRUE
)

# Correction LOESS vs théorique
wilcox_loess <- wilcox.test(
  IR$loess,
  IR$theoretical,
  paired = TRUE
)

# Correction ComBat vs théorique
wilcox_combat <- wilcox.test(
  IR$combat,
  IR$theoretical,
  paired = TRUE
)

############################
# 5. Résultats
############################

wilcox_without
wilcox_loess
wilcox_combat

############################
# 6. Interprétation (optionnelle)
############################

# Extraction des p-values
pvals <- c(
  without = wilcox_without$p.value,
  loess   = wilcox_loess$p.value,
  combat  = wilcox_combat$p.value
)

pvals

# Seuil classique
alpha <- 0.05

significance <- pvals < alpha
significance