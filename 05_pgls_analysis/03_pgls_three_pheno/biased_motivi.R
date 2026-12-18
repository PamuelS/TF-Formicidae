# Questo script consente di analizzare i file dei motivi al termine della analisi pgls e valutare se tale motivo possa essere considerato "biased dimorfico/polimorfico"
#
#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Motivi "biased" per dimorfismo e polimorfismo, con i criteri di
# Ploessl & Jones (2026, Genome Biol Evol):
#   - coppia motivo-OG "correlata"  : P < 0.001  e  R2 aggiustato > 0.25
#   - motivo POSITIVO-biased        : (OG con coeff. > 0) - (OG con coeff. < 0) >= 10
#   - motivo NEGATIVO-biased        : (OG con coeff. > 0) - (OG con coeff. < 0) <= -10
# Coefficiente > 0 = piu' siti rispetto alle monomorfiche (equivale a "social-biased"
# del paper); coefficiente < 0 = meno siti (equivale a "solitary-biased").
# I due contrasti (dimorphic, polymorphic) sono valutati separatamente.
#
# Uso:  Rscript bias_motivi.R [cartella_risultati] [cartella_output]
#   cartella_risultati: contiene le cartelle MA*/ ciascuna con pgls5_castes.csv
# ------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
dir_risultati <- if (length(args) >= 1) args[1] else "."
out_dir       <- if (length(args) >= 2) args[2] else "bias_motivi"

# ---------- PARAMETRI ----------
p_thr    <- 0.001   # soglia P del paper
r2_thr   <- 0.25    # soglia R2 aggiustato del paper
fdr_thr  <- 0.05    # per i criteri con FDR (BH, per motivo e per contrasto)
bias_min <- 10      # differenza minima tra OG positivi e negativi
# --------------------------------

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- Sys.glob(file.path(dir_risultati, "MA*", "pgls5_castes.csv"))
if (length(files) == 0) stop("Nessun file MA*/pgls5_castes.csv in: ", dir_risultati)
cat("File trovati:", length(files), "\n")

colonne <- c("Status", "Contrast", "P_value", "Regression_Coefficient", "R_squared_adj")

conta_motivo <- function(f) {
  motivo <- basename(dirname(f))
  d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0 || !all(colonne %in% names(d))) {
    message("Saltato (vuoto o colonne mancanti): ", motivo)
    return(NULL)
  }
  d <- d[d$Status == "success" & !is.na(d$Contrast) & !is.na(d$P_value), ]
  if (nrow(d) == 0) return(NULL)
  d$Contrast <- sub("^pgls5_castes", "", d$Contrast)
  
  # FDR (Benjamini-Hochberg) per contrasto dentro il motivo
  d$FDR <- ave(d$P_value, d$Contrast, FUN = function(p) p.adjust(p, method = "BH"))
  
  criteri <- list(
    paper  = d$P_value < p_thr & d$R_squared_adj > r2_thr,   # criterio del paper
    solo_P = d$P_value < p_thr,                               # senza filtro su R2
    FDR    = d$FDR < fdr_thr,                                 # solo FDR
    FDR_R2 = d$FDR < fdr_thr & d$R_squared_adj > r2_thr       # FDR + R2
  )
  
  # "firma" per riconoscere i motivi con tabelle identiche (copie)
  firma <- paste(nrow(d), signif(sum(d$P_value), 10),
                 signif(sum(d$Regression_Coefficient), 10))
  
  righe <- list()
  for (cn in unique(d$Contrast)) {
    in_c <- d$Contrast == cn
    for (cr in names(criteri)) {
      s <- (criteri[[cr]] & in_c) %in% TRUE
      righe[[length(righe) + 1]] <- data.frame(
        motivo    = motivo,
        contrasto = cn,
        criterio  = cr,
        test      = sum(in_c),
        n_pos     = sum(s & d$Regression_Coefficient > 0, na.rm = TRUE),
        n_neg     = sum(s & d$Regression_Coefficient < 0, na.rm = TRUE),
        firma     = firma,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, righe)
}

res <- vector("list", length(files))
for (i in seq_along(files)) {
  res[[i]] <- conta_motivo(files[i])
  if (i %% 50 == 0) cat("  letti", i, "/", length(files), "\n")
}
all <- do.call(rbind, res)

# ---- bias per motivo ----
all$diff <- all$n_pos - all$n_neg
all$bias <- ifelse(all$diff >= bias_min, "positivo",
                   ifelse(all$diff <= -bias_min, "negativo", "nessuno"))

# ---- motivi copia (tabelle identiche): il primo e' l'originale, gli altri "copia" ----
firme <- unique(all[, c("motivo", "firma")])
firme$gruppo_copie <- match(firme$firma, unique(firme$firma))
firme$copia <- duplicated(firme$firma)
all <- merge(all, firme, by = c("motivo", "firma"))
all$firma <- NULL
all <- all[order(all$criterio, all$contrasto, -all$diff, all$motivo), ]

# ---- riepilogo per criterio e contrasto ----
riass <- do.call(rbind, lapply(split(all, list(all$criterio, all$contrasto), drop = TRUE),
                               function(x) data.frame(
                                 criterio = x$criterio[1], contrasto = x$contrasto[1],
                                 motivi_testati = nrow(x),
                                 positivi = sum(x$bias == "positivo"),
                                 negativi = sum(x$bias == "negativo"),
                                 positivi_senza_copie = sum(x$bias == "positivo" & !x$copia),
                                 negativi_senza_copie = sum(x$bias == "negativo" & !x$copia),
                                 OG_pos_totali = sum(x$n_pos), OG_neg_totali = sum(x$n_neg),
                                 diff_massima = max(x$diff), diff_minima = min(x$diff),
                                 stringsAsFactors = FALSE)))
rownames(riass) <- NULL

write.csv(all,   file.path(out_dir, "bias_tutti_i_motivi.csv"), row.names = FALSE)
write.csv(riass, file.path(out_dir, "bias_riepilogo.csv"),      row.names = FALSE)
write.csv(all[all$bias != "nessuno", ], file.path(out_dir, "bias_motivi_biased.csv"), row.names = FALSE)

# ---- stampa a schermo ----
cat("\n=== RIEPILOGO (criterio, contrasto) ===\n")
print(riass, row.names = FALSE)

mostra <- function(crit) {
  cat("\n=== Criterio '", crit, "' ===\n", sep = "")
  for (cn in sort(unique(all$contrasto))) {
    x <- all[all$criterio == crit & all$contrasto == cn, ]
    b <- x[x$bias != "nessuno", c("motivo", "n_pos", "n_neg", "diff", "bias", "gruppo_copie", "copia")]
    cat("\n-- Contrasto:", cn, "--\n")
    if (nrow(b) == 0) {
      cat("Nessun motivo supera la soglia di bias (>= ", bias_min, "). Primi 5 per differenza:\n", sep = "")
      print(head(x[, c("motivo", "n_pos", "n_neg", "diff")], 5), row.names = FALSE)
    } else {
      print(b, row.names = FALSE)
    }
  }
}
mostra("paper")

cat("\nFile scritti in:", normalizePath(out_dir), "\n")
cat("Altri criteri (solo_P, FDR, FDR_R2) sono nel riepilogo e in bias_tutti_i_motivi.csv\n")