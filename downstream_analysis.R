# downstream_analysis
#
# Absolute paths and participant-specific identifiers were removed.

library(dplyr)
library(tidyr)
library(ggplot2)
library(corrplot)
library(patchwork)
library(readxl)
library(writexl)

# Step 1. Load community feature tables ---------------------------------------

species.community <- read.csv("community_species_features.tsv", sep = "\t", header = TRUE)
pathway.module <- read.csv("community_pathway_features.tsv", sep = "\t", header = TRUE)

# Generic sample ID harmonization without retaining participant-specific values
clean_sample_id <- function(x) {
  gsub("[^A-Za-z0-9]", "", as.character(x))
}

species.community$X <- clean_sample_id(species.community$X)
pathway.module$X <- clean_sample_id(pathway.module$X)

# Step 2. Prepare covariates ---------------------------------------------------

age <- GE$age_child
age <- substr(age, 1, 2) %>% as.numeric(.)

Covariates <- cbind(GE$record_id, age, GE$sexe_bb, Income[, -1], Parents_edu, FFQ_group, GE$bmi_child, GE$antibio_pharma)
names(Covariates)[c(1, 3, 10, 11)] <- c("ID", "sex", "bmi", "antibio_1year")
Covariates <- as.data.frame(Covariates)
Covariates$ID <- clean_sample_id(Covariates$ID)

# Step 3. Process stool metals -------------------------------------------------

Metals_stool <- GE[, c(1, grep("stool_8y$", names(GE)))]
Metals_stool <- filter(Metals_stool, !is.na(na_stool_8y))
Metals_stool <- Metals_stool %>% select(-ag_stool_8y, -sb_stool_8y, -tl_stool_8y, -ti_stool_8y)
Metals_stool$record_id <- clean_sample_id(Metals_stool$record_id)

# Impute values below quantification limit using study-defined replacement values
Metals_stool$b_stool_8y[Metals_stool$b_stool_8y == "n.q."] <- "0.6505382"
Metals_stool$al_stool_8y[Metals_stool$al_stool_8y == "n.q."] <- "0.913582"
Metals_stool$as_stool_8y[Metals_stool$as_stool_8y == "n.q."] <- "0.05515433"
Metals_stool$pb_stool_8y[Metals_stool$pb_stool_8y == "n.q."] <- "0.005656854"

Metals_stool[, c(2:ncol(Metals_stool))] <-
  apply(Metals_stool[, c(2:ncol(Metals_stool))], 2, function(x) { as.numeric(x) })

Metals_stool <- na.omit(Metals_stool)
summary(Metals_stool)

# Step 4. Visualize metal distributions and correlations -----------------------

long <- Metals_stool[, 2:ncol(Metals_stool)] %>%
  pivot_longer(cols = everything(), names_to = "metal", values_to = "conc") %>%
  filter(!is.na(conc))

p_hist <- ggplot(long, aes(x = conc)) +
  geom_histogram(bins = 30) +
  facet_wrap(~ metal, scales = "free", ncol = 4) +
  labs(x = "Concentration", y = "Count") +
  theme_bw() +
  theme(strip.text = element_text(size = 9))

print(p_hist)

cor_mat <- cor(Metals_stool[, 2:ncol(Metals_stool)], use = "pairwise.complete.obs", method = "spearman")

corrplot(cor_mat, method = "color", type = "upper",
         tl.cex = 0.8, tl.srt = 45,
         addCoef.col = NA, diag = FALSE)

# Step 5. Log-transform and winsorize metal concentrations ---------------------

Metals_stool[, 2:ncol(Metals_stool)] <- apply(Metals_stool[, 2:ncol(Metals_stool)], 2, function(x) { log10(x) })

for (i in 2:ncol(Metals_stool)) {
  temp <- Metals_stool[, i]

  mean <- mean(temp, na.rm = TRUE)
  std <- sd(temp, na.rm = TRUE)
  ul <- mean + 3 * std
  ll <- mean - 3 * std

  Metals_stool[, i][which(Metals_stool[, i] > ul)] <- ul
  Metals_stool[, i][which(Metals_stool[, i] < ll)] <- ll
}

summary(Metals_stool)

# Step 6. Merge sequencing depth information ----------------------------------

metaG_sep_depth <- readxl::read_xlsx("MetaG_seq_depth.xlsx")
metaT_sep_depth <- readxl::read_xlsx("MetaT_seq_depth.xlsx")

metaG_sep_depth$ID <- clean_sample_id(metaG_sep_depth$ID)
metaT_sep_depth$ID <- clean_sample_id(metaT_sep_depth$ID)

Covariates <- merge(Covariates, metaG_sep_depth, by = "ID", all.x = TRUE)
names(Covariates)[12] <- c("metaG_sep_depth")

Covariates <- merge(Covariates, metaT_sep_depth, by = "ID", all.x = TRUE)
names(Covariates)[13] <- c("metaT_sep_depth")

# Step 7. Define regression function ------------------------------------------

adjustmodel <- function(datan, outcomes, exposures, covariates = NULL) {
  out_list <- list()
  k <- 1

  for (y in outcomes) {
    for (x in exposures) {

      rhs <- c(x, covariates)
      form <- as.formula(paste(y, "~", paste(rhs, collapse = " + ")))

      dat_sub <- datan[, unique(c(y, x, covariates)), drop = FALSE]
      dat_sub <- dat_sub[complete.cases(dat_sub), , drop = FALSE]

      warn_msgs <- character(0)

      fit <- tryCatch(
        withCallingHandlers(
          {
            model <- lm(form, data = dat_sub)

            sm <- summary(model)$coefficients
            if (!(x %in% rownames(sm))) {
              return(list(skip = TRUE))
            }

            ci <- confint(model)

            list(
              skip = FALSE,
              model = model,
              sm = sm,
              ci = ci
            )
          },
          warning = function(w) {
            warn_msgs <<- c(warn_msgs, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        ),
        error = function(e) {
          return(list(error = conditionMessage(e)))
        }
      )

      if (!is.null(fit$error)) {
        out_list[[k]] <- data.frame(
          X = x, Y = y,
          estimate = NA_real_,
          conf.low = NA_real_,
          conf.high = NA_real_,
          p = NA_real_,
          n = nrow(dat_sub),
          total = NA_character_,
          warning_msg = paste(unique(warn_msgs), collapse = " | "),
          error_msg = fit$error,
          stringsAsFactors = FALSE
        )
        k <- k + 1
        next
      }

      if (isTRUE(fit$skip)) next

      sm <- fit$sm
      ci <- fit$ci

      est <- sm[x, "Estimate"]
      pval <- sm[x, "Pr(>|t|)"]
      ci_low <- ci[x, 1]
      ci_high <- ci[x, 2]

      out_list[[k]] <- data.frame(
        X = x,
        Y = y,
        estimate = est,
        conf.low = ci_low,
        conf.high = ci_high,
        p = pval,
        n = nrow(dat_sub),
        total = sprintf("%.2f (%.2f, %.2f)", est, ci_low, ci_high),
        warning_msg = paste(unique(warn_msgs), collapse = " | "),
        error_msg = NA_character_,
        stringsAsFactors = FALSE
      )
      k <- k + 1
    }
  }

  res <- do.call(rbind, out_list)
  if (is.null(res)) return(data.frame())

  res$rown2 <- paste0(res$X, "_", res$Y)
  return(res)
}

# Step 8. Metal ~ species community analysis ----------------------------------

Metal.speices.community <- merge(Metals_stool, species.community, by.x = "record_id", by.y = "X", all.x = TRUE)
Metal.speices.community <- merge(Metal.speices.community, Covariates, by.x = "record_id", by.y = "ID", all.x = TRUE)

exposure <- names(Metal.speices.community)[2:20]
outcome1 <- names(Metal.speices.community)[21:30]
covarites <- c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group", "metaG_sep_depth")
Metals.spcommunity.results <- adjustmodel(Metal.speices.community, outcome1, exposure, covarites)

order_vec <- c("na_stool_8y", "mg_stool_8y", "k_stool_8y", "ca_stool_8y",
               "v_stool_8y", "cr_stool_8y", "mn_stool_8y", "fe_stool_8y", "co_stool_8y",
               "ni_stool_8y", "cu_stool_8y", "zn_stool_8y", "mo_stool_8y",
               "b_stool_8y", "al_stool_8y", "as_stool_8y", "ba_stool_8y", "cd_stool_8y", "pb_stool_8y")

Metals.spcommunity.results <- Metals.spcommunity.results %>%
  mutate(X = factor(X, levels = order_vec)) %>%
  arrange(X)

Metals.spcommunity.results$padj <- p.adjust(Metals.spcommunity.results$p, "fdr")
write.csv(Metals.spcommunity.results, "Metal_spcommunity.csv", row.names = FALSE)

# Step 9. Metal ~ pathway community analysis ----------------------------------

Metal.pathway.module <- merge(Metals_stool, pathway.module, by.x = "record_id", by.y = "X", all.x = TRUE)
Metal.pathway.module <- merge(Metal.pathway.module, Covariates, by.x = "record_id", by.y = "ID", all.x = TRUE)

exposure <- names(Metal.pathway.module)[2:20]
outcome1 <- names(Metal.pathway.module)[21:36]
covarites <- c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group", "metaT_sep_depth")
Metal.pathcommunity.results <- adjustmodel(Metal.pathway.module, outcome1, exposure, covarites)

Metal.pathcommunity.results <- Metal.pathcommunity.results %>%
  mutate(X = factor(X, levels = order_vec)) %>%
  arrange(X)

Metal.pathcommunity.results$padj <- p.adjust(Metal.pathcommunity.results$p, "fdr")
write.csv(Metal.pathcommunity.results, "Metal_pacommunity.csv", row.names = FALSE)

# Step 10. Load neurobehavioral and imaging outcomes ---------------------------

Neuro <- cbind(VAS, CPT[, -1], WISC[, -1], BASC[, -1], NEPSY)
Neuro[, 2:91] <- lapply(Neuro[, 2:91], as.numeric)

MRI <- read_xlsx("GESTE_IntraNetworkFC.xlsx")
MRI <- MRI[, c("record_id", "mean_FD", "# Outliers", "DMN FC", "Salient FC",
               "Dorsal Attention FC", "Fronto Parietal FC")]
MRI$record_id <- clean_sample_id(MRI$record_id)

Neuro <- merge(Neuro, MRI, by = "record_id", all.x = TRUE)
Neuro$record_id <- clean_sample_id(Neuro$record_id)

# Step 11. Species community ~ neuro analysis ---------------------------------

Neuro.species.community <- merge(species.community, Neuro, by.x = "X", by.y = "record_id", all.x = TRUE)
Neuro.species.community <- merge(Neuro.species.community, Covariates, by.x = "X", by.y = "ID", all.x = TRUE)

names(Neuro.species.community)[110:113] <- c("DMN_FC", "Salient_FC", "Dorsal_Attention_FC", "Fronto_Parietal_FC")
Neuro.species.community[which(Neuro.species.community$Parents_edu == 6), ]$Parents_edu <- 5

exposure <- names(Neuro.species.community)[2:11]
outcome1 <- c("Inatt_Dx", "HI_Dx", "ADHD_SX")
outcome2 <- c("basc3_ap_t", "basc3_ha_t", "basc3_adi_t")
outcome3 <- c("detectability_cpt", "omission_cpt", "commission_cpt", "perseverations_cpt", "hrt_cpt", "hrtsd_cpt",
              "variability_cpt", "hrtblockchange_cpt", "hrtisichange_cpt")
outcome4 <- c("wisc5_egqi_ss", "wisc5_iag_ss", "wisc5_icv_ss",
              "wisc5_bl_ss", "wisc5_irf_ss", "wisc5_sc_ss", "wisc5_cd_ss")
outcome5 <- c("pv_composite", "pv_err_raw", "pv_cr_raw")
covarites <- c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group", "metaG_sep_depth")

Neuro.sp.community.re1 <- adjustmodel(Neuro.species.community, outcome1, exposure, covarites)
Neuro.sp.community.re2 <- adjustmodel(Neuro.species.community, outcome2, exposure, covarites)
Neuro.sp.community.re3 <- adjustmodel(Neuro.species.community, outcome3, exposure, covarites)
Neuro.sp.community.re4 <- adjustmodel(Neuro.species.community, outcome4, exposure, covarites)
Neuro.sp.community.re5 <- adjustmodel(Neuro.species.community, outcome5, exposure, covarites)

outcome6 <- c("DMN_FC", "Salient_FC", "Dorsal_Attention_FC", "Fronto_Parietal_FC")
covarites <- c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group", "mean_FD", "metaG_sep_depth")
Neuro.sp.community.re6 <- adjustmodel(Neuro.species.community, exposure, outcome6, covarites)

Neuro.sp.community.re1$padj <- p.adjust(Neuro.sp.community.re1$p, "fdr")
Neuro.sp.community.re2$padj <- p.adjust(Neuro.sp.community.re2$p, "fdr")
Neuro.sp.community.re3$padj <- p.adjust(Neuro.sp.community.re3$p, "fdr")
Neuro.sp.community.re4$padj <- p.adjust(Neuro.sp.community.re4$p, "fdr")
Neuro.sp.community.re5$padj <- p.adjust(Neuro.sp.community.re5$p, "fdr")
Neuro.sp.community.re6$padj <- p.adjust(Neuro.sp.community.re6$p, "fdr")

results.list <- list(
  "Sheet1" = Neuro.sp.community.re1,
  "Sheet2" = Neuro.sp.community.re2,
  "Sheet3" = Neuro.sp.community.re3,
  "Sheet4" = Neuro.sp.community.re4,
  "Sheet5" = Neuro.sp.community.re5,
  "Sheet6" = Neuro.sp.community.re6
)

write_xlsx(results.list, "Neuro_spcommunity.xlsx")

# Step 12. Pathway module ~ neuro analysis ---------------------------------

Neuro.pathway.module <- merge(pathway.module, Neuro, by.x = "X", by.y = "record_id", all.x = TRUE)
Neuro.pathway.module <- merge(Neuro.pathway.module, Covariates, by.x = "X", by.y = "ID", all.x = TRUE)

names(Neuro.pathway.module)[116:119] <- c("DMN_FC", "Salient_FC", "Dorsal_Attention_FC", "Fronto_Parietal_FC")
Neuro.pathway.module[which(Neuro.pathway.module$Parents_edu == 6), ]$Parents_edu <- 5

exposure <- names(Neuro.pathway.module)[2:17]
outcome1 <- c("Inatt_Dx", "HI_Dx", "ADHD_SX")
outcome2 <- c("basc3_ap_t", "basc3_ha_t", "basc3_adi_t")
outcome3 <- c("detectability_cpt", "omission_cpt", "commission_cpt", "perseverations_cpt", "hrt_cpt", "hrtsd_cpt",
              "variability_cpt", "hrtblockchange_cpt", "hrtisichange_cpt")
outcome5 <- c("pv_composite", "pv_err_raw", "pv_cr_raw")
covarites <- c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group", "metaT_sep_depth")

Neuro.pa.community.re1 <- adjustmodel(Neuro.pathway.module, outcome1, exposure, covarites)
Neuro.pa.community.re2 <- adjustmodel(Neuro.pathway.module, outcome2, exposure, covarites)
Neuro.pa.community.re3 <- adjustmodel(Neuro.pathway.module, outcome3, exposure, covarites)
Neuro.pa.community.re4 <- adjustmodel(Neuro.pathway.module, outcome4, exposure, covarites)
Neuro.pa.community.re5 <- adjustmodel(Neuro.pathway.module, outcome5, exposure, covarites)

outcome6 <- c("DMN_FC", "Salient_FC", "Dorsal_Attention_FC", "Fronto_Parietal_FC")
covarites <- c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group", "mean_FD", "metaT_sep_depth")
Neuro.pa.community.re6 <- adjustmodel(Neuro.pathway.module, exposure, outcome6, covarites)

Neuro.pa.community.re1$padj <- p.adjust(Neuro.pa.community.re1$p, "fdr")
Neuro.pa.community.re2$padj <- p.adjust(Neuro.pa.community.re2$p, "fdr")
Neuro.pa.community.re3$padj <- p.adjust(Neuro.pa.community.re3$p, "fdr")
Neuro.pa.community.re4$padj <- p.adjust(Neuro.pa.community.re4$p, "fdr")
Neuro.pa.community.re5$padj <- p.adjust(Neuro.pa.community.re5$p, "fdr")
Neuro.pa.community.re6$padj <- p.adjust(Neuro.pa.community.re6$p, "fdr")

results.list <- list(
  "Sheet1" = Neuro.pa.community.re1,
  "Sheet2" = Neuro.pa.community.re2,
  "Sheet3" = Neuro.pa.community.re3,
  "Sheet4" = Neuro.pa.community.re4,
  "Sheet5" = Neuro.pa.community.re5,
  "Sheet6" = Neuro.pa.community.re6
)

write_xlsx(results.list, "Neuro_pacommunity.xlsx")

# Step 13. Metal ~ species ~ pathway mediation ---------------------------------

Metals_stool_z <- Metals_stool
Metals_stool_z[,2:ncol(Metals_stool_z)]   <- scale(Metals_stool_z[,2:ncol(Metals_stool_z)])

pca_met <- prcomp(Metals_stool_z[,2:ncol(Metals_stool_z)], center = FALSE, scale. = FALSE)

# attach first K PCs to your analysis dataframe
K <- 5  # often 2–5; see variance explained below
metPC <- pca_met$x[, 1:K] %>% as.data.frame()
names(metPC)[1:K] <- paste0("metPC", 1:K)
metPC$record_id <- Metals_stool$record_id


common <- intersect(species.community$X, pathway.module$X)
species.community_sub <- species.community[which(species.community$X %in% common),]
pathway.module_sub <- pathway.module[which(pathway.module$X %in% common),]

rownames(species.community_sub) <- species.community_sub$X
species.community_sub <- species.community_sub[,-1]

rownames(pathway.module_sub) <- pathway.module_sub$X
pathway.module_sub <- pathway.module_sub[,-1]

rownames(Covariates) <- Covariates$ID
Covariates_m <- Covariates[common,c("ID","sex","Income_Y8_impute","Parents_edu","FFQ_group","metaG_sep_depth","metaT_sep_depth")]
Covariates_m <- merge(metPC, Covariates_m, metPC, by.x = "record_id",by.y = "ID", all.x = T)
rownames(Covariates_m) <- Covariates_m$record_id

rownames(species.community_sub) <- as.numeric(rownames(species.community_sub))
rownames(pathway.module_sub) <- as.numeric(rownames(pathway.module_sub) )
species.community_sub <- species.community_sub[as.character(Covariates_m$record_id),]
pathway.module_sub <- pathway.module_sub[as.character(Covariates_m$record_id),]

residualize_mat <- function(M, C) {
  Cmm <- model.matrix(~ ., data = as.data.frame(C)) 
  M <- M[rownames(Cmm),]
  q   <- qr(Cmm)
  fitted <- qr.fitted(q, as.matrix(M))
  resid  <- as.matrix(M) - fitted
  scale(resid, center = TRUE, scale = FALSE)                
}


species.community_r <- residualize_mat(species.community_sub, Covariates_m[,c(2:11)]) %>% as.data.frame(.)
pathway.module_r <- residualize_mat(pathway.module_sub, Covariates_m[,c(2:10,12)]) %>% as.data.frame(.)


cor_matrix <- matrix(NA, nrow = ncol(species.community_r), ncol = ncol(pathway.module_r),
                     dimnames = list(colnames(species.community_r), colnames(pathway.module_r)))

pval_matrix <- cor_matrix

for (i in colnames(species.community_r)) {
  for (j in colnames(pathway.module_r)) {
    test <- cor.test(species.community_r[[i]], pathway.module_r[[j]], method = "spearman")
    cor_matrix[i, j] <- test$estimate
    pval_matrix[i, j] <- test$p.value
  }
}

pvals_adj <- matrix(
  p.adjust(as.vector(pval_matrix), method = "fdr"),
  nrow = nrow(pval_matrix),
  dimnames = dimnames(pval_matrix)
)

stars <- matrix("", nrow = nrow(pvals_adj), ncol = ncol(pvals_adj),
                dimnames = dimnames(pvals_adj))
stars[!is.na(pvals_adj) & pvals_adj < 0.1]  <- "•"

library(showtext)
font_add_google("Noto Sans", "noto")
showtext_auto(TRUE)

species_pathway_r <- as.data.frame(cor_matrix) %>%
  tibble::rownames_to_column("row") %>%
  tidyr::pivot_longer(-row, names_to = "col", values_to = "r")

species_pathway_s <- as.data.frame(stars) %>%
  tibble::rownames_to_column("row") %>%
  tidyr::pivot_longer(-row, names_to = "col", values_to = "star")

row_order <- c("community_1_0.4","community_2_0.4","community_3_0.4","community_4_0.4",
               "community_5_0.5","community_6_0.4",  "community_7_0.4","community_8_0.4", 
               "community_9_0.4","community_10_0.6")
col_order <- c("community_1_0.9","community_2_0.9","community_3_0.9","community_4_0.6",
               "community_5_0.7","community_6_0.8","community_7_0.9","community_8_0.4",
               "community_9_0.5","community_10_0.6","community_11_0.6","community_12_0.8",
               "community_13_0.9","community_14_0.9", "community_15_0.9","community_16_0.9")

species_pathway <- dplyr::left_join(species_pathway_r, species_pathway_s, by = c("row","col")) %>%
  dplyr::mutate(
    star = dplyr::if_else(is.na(star), "", star),
    highlight = !is.na(r) & abs(r) >= 0.4,
    row = factor(row, levels = rev(row_order)),
    col = factor(col, levels = col_order)
  )

species_pathway$star <- gsub("•", "\u2022", species_pathway$star)
lim <- max(abs(species_pathway$r), na.rm = TRUE)


p <- ggplot(species_pathway, aes(x = col, y = row, fill = r)) +
  geom_tile(color = NA) +
  geom_tile(data = dplyr::filter(species_pathway, highlight),
            fill = NA, color = "black", size = 0.6) +
  geom_text(data = dplyr::filter(species_pathway, star != ""),
            aes(label = star), color = "black", size = 3.6) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       midpoint = 0, limits = c(-lim, lim),
                       na.value = "grey90", name = "Spearman r") +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(color = "black", angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(color = "black"),
    legend.position = "right"
  )
p

# Step 14. Metal ~ species ~ pathway mediation ---------------------------------

library(CMAverse)

met_sig <- Metals.spcommunity.results %>%
  filter(padj < 0.1) %>%
  transmute(exposure = X, sp = Y)

sp_pw_sig <- species_pathway %>%
  filter(star != "") %>%
  transmute(sp = row, pw = col)

#BUILD ONLY SERIAL PATHS THAT EXIST AS SIGNIFICANT EDGES
chains1 <- met_sig %>%
  inner_join(sp_pw_sig,  by = "sp") %>%
  distinct() %>%
  mutate(
    mediator = paste0("s_", sp),
    outcome = paste0("p_", pw))

#NOW GET CANDIDATE VECTORS, IF YOU STILL WANT THEM
exposure_m  <- unique(chains1$exposure)
mediator_m <- unique(chains1$mediator)
outcome_m   <- unique(chains1$outcome)

results_list <- list()
k <- 1

for (e in exposure_m) {
  for (m in mediator_m) {
    for (o in outcome_m) {
      
      data <- na.omit(Mediation1[, c("record_id","sex", "Income_Y8_impute", "Parents_edu", "FFQ_group",
                                     "metaG_sep_depth", "metaT_sep_depth",
                                     e,m,o)])
      
      names(data)[8:10] <- c("exposure","mediator", "outcome")
      
      #data[, 9:11] <- sapply(data[, 9:11], function(x) log(x + 1e-6))
      
      fit <- tryCatch({
        cmest(data = data, model = "rb", 
              outcome = "outcome", 
              exposure = "exposure", 
              mediator = "mediator", 
              EMint = FALSE,
              basec = c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group"),
              mreg = list("linear"), yreg = "linear", mval = list(0),
              estimation = "paramfunc", inference = "bootstrap")
      }, error = function(e) NULL)
      
      if (!is.null(fit)) {
        df <- data.frame(
          effect = names(fit$effect.pe),
          estimate = fit$effect.pe,
          se = fit$effect.se,
          pval = fit$effect.pval,
          ci.low = fit$effect.ci.low,
          ci.high = fit$effect.ci.high,
          exposures = e,
          mediators = m,
          outcomes = o
        )
        results_list[[k]] <- df
        k <- k + 1
      }
    }
  }
}


Metal.species.pathway.med <- do.call(rbind, results_list)

View(Metal.species.pathway.med)

Metal.species.pathway.med$path <- paste0(Metal.species.pathway.med$exposures,"_",
                                         Metal.species.pathway.med$mediators,"_",
                                         Metal.species.pathway.med$outcomes)
chains1$path <- paste0(chains1$exposure,"_",chains1$mediator,"_",chains1$outcome)
Metal.species.pathway.med <- Metal.species.pathway.med[which(Metal.species.pathway.med$path %in% chains1$path),]

Metal.species.pathway.med.wide <- Metal.species.pathway.med %>%
  # keep only needed cols + make sure effect labels are clean
  transmute(
    exposure = exposures,
    mediator = mediators,
    outcome  = outcomes,
    effect   = as.character(effect),
    estimate, pval, ci.low, ci.high
  ) %>%
  # create formatted "beta (95% CI)" text
  mutate(
    beta_ci = sprintf("%.3f (%.3f, %.3f)", estimate, ci.low, ci.high),
    p = ifelse(is.na(pval), NA_character_, sprintf("%.3f", pval))
  ) %>%
  # if there are accidental duplicates per path+effect, keep the first (or change rule)
  distinct(exposure, mediator, outcome, effect, .keep_all = TRUE) %>%
  # pivot to one row per path
  pivot_wider(
    id_cols = c(exposure, mediator, outcome),
    names_from = effect,
    values_from = c(beta_ci, p),
    names_glue = "{effect}_{.value}"
  ) %>%
  arrange(exposure, mediator, outcome)

View(Metal.species.pathway.med.wide)

Metal.species.pathway.med.wide$pnie_p_adj <- p.adjust(Metal.species.pathway.med.wide$pnie_p, "fdr")
Metal.species.pathway.med.wide$pm_p_adj <- p.adjust(Metal.species.pathway.med.wide$pm_p, "fdr")

Metal.species.pathway.med.plot <- Metal.species.pathway.med.wide %>%
  dplyr::select(exposure,mediator,outcome,pnie_beta_ci,pnie_p,pnie_p_adj) %>%
  dplyr::filter(pnie_p < 0.05 & pnie_p_adj < 0.1) %>%
  dplyr::mutate(pnie_beta = as.numeric(sub(" .*", "", pnie_beta_ci))) %>%
  dplyr::mutate(direction = ifelse(pnie_beta > 0, "Positive", "Negative")) %>%
  mutate(exposure = gsub("_stool_8y", "", exposure)) %>%
  mutate(mediator = gsub("s_community_", "SC ", mediator),
         outcome  = gsub("p_community_", "FM ", outcome))



p <-  ggplot(Metal.species.pathway.med.plot,
             aes(axis1 = exposure,
                 axis2 = mediator,
                 axis3 = outcome,
                 fill = direction)) +
  
  geom_alluvium(width = 0.25, alpha = 0.3) +
  geom_stratum(width = 0.25, color = "black") +
  geom_text(stat = "stratum",
            aes(label = after_stat(stratum)),
            size = 3) +
  
  scale_fill_manual(values = c(
    "Positive" = "#ED1C24",  
    "Negative" = "#00AEEF"   
  )) +
  
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank())

# Step 15. Metal ~ pathway ~ outcome mediation ---------------------------------

exposure_m <- unique(Metal.pathcommunity.results$X)
mediator_m <- intersect(unique(Metal.pathcommunity.results$Y),unique(plot.neuro.pacommunity.2$X))
mediator_m <- paste0("p_",mediator_m)
outcome_m <- unique(plot.neuro.pacommunity.2$Y)

names(Neuro.pathway.module)[2:17] <- paste0("p_",names(Neuro.pathway.module)[2:17])
Mediation2 <- merge(Metal.pathway.module, Neuro.pathway.module[,c(1,81,86,98)], 
                    by.x ="record_id",by.y ="X", all.x = T) 



#FILTER EDGES TO SIGNIFICANT ONLY
met_sig <- Metal.pathcommunity.results %>%
  filter(padj < 0.1) %>%
  transmute(exposure = X, pw = Y)

pw_out_sig <- plot.neuro.pacommunity.2 %>%
  filter(padj < 0.2) %>%
  transmute(pw = X, outcome = Y)

#BUILD ONLY SERIAL PATHS THAT EXIST AS SIGNIFICANT EDGES
chains2 <- met_sig %>%
  inner_join(pw_out_sig, by = "pw") %>%      # ... -> outcome
  distinct() %>%
  mutate(
    mediator = paste0("p_", pw)
  )

#NOW GET CANDIDATE VECTORS, IF YOU STILL WANT THEM
exposure_m  <- unique(chains2$exposure)
mediator_m <- unique(chains2$mediator)
outcome_m   <- unique(chains2$outcome)


results_list <- list()
k <- 1

for (e in exposure_m) {
  for (m in mediator_m) {
    for (o in outcome_m) {
      
      data <- na.omit(Mediation2[, c("record_id","sex", "Income_Y8_impute", "Parents_edu", "FFQ_group",
                                     "metaG_sep_depth", "metaT_sep_depth",
                                     e,m,o)])
      
      names(data)[8:10] <- c("exposure","mediator", "outcome")
      
      #data[, 9:11] <- sapply(data[, 9:11], function(x) log(x + 1e-6))
      
      fit <- tryCatch({
        cmest(data = data, model = "rb", 
              outcome = "outcome", 
              exposure = "exposure", 
              mediator = "mediator", 
              EMint = FALSE,
              basec = c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group"),
              mreg = list("linear"), yreg = "linear", mval = list(0),
              estimation = "paramfunc", inference = "bootstrap")
      }, error = function(e) NULL)
      
      if (!is.null(fit)) {
        df <- data.frame(
          effect = names(fit$effect.pe),
          estimate = fit$effect.pe,
          se = fit$effect.se,
          pval = fit$effect.pval,
          ci.low = fit$effect.ci.low,
          ci.high = fit$effect.ci.high,
          exposures = e,
          mediators = m,
          outcomes = o
        )
        results_list[[k]] <- df
        k <- k + 1
      }
    }
  }
}


Metal.pathway.neuro.med <- do.call(rbind, results_list)

View(Metal.pathway.neuro.med)

Metal.pathway.neuro.med.wide <- Metal.pathway.neuro.med %>%
  # keep only needed cols + make sure effect labels are clean
  transmute(
    exposure = exposures,
    mediator = mediators,
    outcome  = outcomes,
    effect   = as.character(effect),
    estimate, pval, ci.low, ci.high
  ) %>%
  # create formatted "beta (95% CI)" text
  mutate(
    beta_ci = sprintf("%.3f (%.3f, %.3f)", estimate, ci.low, ci.high),
    p = ifelse(is.na(pval), NA_character_, sprintf("%.3f", pval))
  ) %>%
  # if there are accidental duplicates per path+effect, keep the first (or change rule)
  distinct(exposure, mediator, outcome, effect, .keep_all = TRUE) %>%
  # pivot to one row per path
  pivot_wider(
    id_cols = c(exposure, mediator, outcome),
    names_from = effect,
    values_from = c(beta_ci, p),
    names_glue = "{effect}_{.value}"
  ) %>%
  arrange(exposure, mediator, outcome)

View(Metal.pathway.neuro.med.wide)

# Step 16. Species ~ pathway ~ outcome mediation ---------------------------------

#FILTER EDGES TO SIGNIFICANT ONLY
sp_pw_sig <- species_pathway %>%
  filter(star != "") %>%
  transmute(sp = row, pw = col)

pw_out_sig <- plot.neuro.pacommunity.2 %>%
  filter(padj < 0.2) %>%
  transmute(pw = X, outcome = Y)

#BUILD ONLY SERIAL PATHS THAT EXIST AS SIGNIFICANT EDGES
chains3 <- sp_pw_sig %>% 
  inner_join(pw_out_sig, by = "pw") %>% 
  distinct() %>%
  mutate(exposure = paste0("s_", sp),
         mediator = paste0("p_", pw))

#NOW GET CANDIDATE VECTORS, IF YOU STILL WANT THEM
exposure_m  <- unique(chains3$exposure)
mediator_m <- unique(chains3$mediator)
outcome_m   <- unique(chains3$outcome)

Mediation3 <- merge(Metal.pathway.module, Neuro.pathway.module[,c(1,81,86,98)], 
                    by.x ="record_id",by.y ="X", all.x = T) 

results_list <- list()
k <- 1

for (e in exposure_m) {
  for (m in mediator_m) {
    for (o in outcome_m) {
      
      data <- na.omit(Mediation3[, c("X","sex", "Income_Y8_impute", "Parents_edu", "FFQ_group",
                                     "metaG_sep_depth", "metaT_sep_depth",
                                     e,m,o)])
      
      names(data)[8:10] <- c("exposure","mediator", "outcome")
      
      #data[, 9:11] <- sapply(data[, 9:11], function(x) log(x + 1e-6))
      
      fit <- tryCatch({
        cmest(data = data, model = "rb", 
              outcome = "outcome", 
              exposure = "exposure", 
              mediator = "mediator", 
              EMint = FALSE,
              basec = c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group"),
              mreg = list("linear"), yreg = "linear", mval = list(0),
              estimation = "paramfunc", inference = "bootstrap")
      }, error = function(e) NULL)
      
      if (!is.null(fit)) {
        df <- data.frame(
          effect = names(fit$effect.pe),
          estimate = fit$effect.pe,
          se = fit$effect.se,
          pval = fit$effect.pval,
          ci.low = fit$effect.ci.low,
          ci.high = fit$effect.ci.high,
          exposures = e,
          mediators = m,
          outcomes = o
        )
        results_list[[k]] <- df
        k <- k + 1
      }
    }
  }
}


Species.pathway.neuro.med <- do.call(rbind, results_list)

View(Species.pathway.neuro.med)

Species.pathway.neuro.med.wide <- Species.pathway.neuro.med %>%
  # keep only needed cols + make sure effect labels are clean
  transmute(
    exposure = exposures,
    mediator = mediators,
    outcome  = outcomes,
    effect   = as.character(effect),
    estimate, pval, ci.low, ci.high
  ) %>%
  # create formatted "beta (95% CI)" text
  mutate(
    beta_ci = sprintf("%.3f (%.3f, %.3f)", estimate, ci.low, ci.high),
    p = ifelse(is.na(pval), NA_character_, sprintf("%.3f", pval))
  ) %>%
  # if there are accidental duplicates per path+effect, keep the first (or change rule)
  distinct(exposure, mediator, outcome, effect, .keep_all = TRUE) %>%
  # pivot to one row per path
  pivot_wider(
    id_cols = c(exposure, mediator, outcome),
    names_from = effect,
    values_from = c(beta_ci, p),
    names_glue = "{effect}_{.value}"
  ) %>%
  arrange(exposure, mediator, outcome)

# Step 17. Metal ~ species ~ pathway ~ outcome mediation ---------------------------------

#FILTER EDGES TO SIGNIFICANT ONLY
met_sig <- Metals.spcommunity.results %>%
  filter(padj < 0.1) %>%
  transmute(exposure = X, sp = Y)

sp_pw_sig <- species_pathway %>%
  filter(star != "") %>%
  transmute(sp = row, pw = col)

pw_out_sig <- plot.neuro.pacommunity.2 %>%
  filter(padj < 0.2) %>%
  transmute(pw = X, outcome = Y)

#BUILD ONLY SERIAL PATHS THAT EXIST AS SIGNIFICANT EDGES
chains4 <- met_sig %>%
  inner_join(sp_pw_sig,  by = "sp") %>%      # exposure -> species -> pathway
  inner_join(pw_out_sig, by = "pw") %>%      # ... -> outcome
  distinct() %>%
  mutate(
    mediator1 = paste0("s_", sp),
    mediator2 = paste0("p_", pw)
  )

#NOW GET CANDIDATE VECTORS, IF YOU STILL WANT THEM
exposure_m  <- unique(chains4$exposure)
mediator1_m <- unique(chains4$mediator1)
mediator2_m <- unique(chains4$mediator2)
outcome_m   <- unique(chains4$outcome)


Mediation4 <- merge(Metal.speices.community, Metal.pathway.module[,c(1,21:36)], 
                    by ="record_id", all.x = T) 
Mediation4 <- merge(Mediation4, Neuro.pathway.module[,c(1,81,86,98)], 
                    by.x ="record_id",by.y ="X", all.x = T) 

results_list <- list()
k <- 1

for (e in exposure_m) {
  for (o in outcome_m) {
    data <- na.omit(Mediation4[, c("record_id","sex", "Income_Y8_impute", "Parents_edu", "FFQ_group",
                                   "metaG_sep_depth", "metaT_sep_depth","s_community_8_0.4",
                                   "p_community_16_0.9",e,o)])
    
    #data[, 9:11] <- sapply(data[, 9:11], function(x) log(x + 1e-6))
    
    fit <- tryCatch({cmest(
      data = data,                
      model = "rb",              
      estimation = "imputation",  
      inference = "bootstrap",    
      nboot = 1000,          
      outcome = o,
      exposure = e,
      mediator = c("s_community_8_0.4","p_community_16_0.9"),   
      basec = c("sex", "Income_Y8_impute", "Parents_edu", "FFQ_group"),       
      EMint = FALSE,              
      yreg = "linear",            
      mreg = list("linear","linear"),  
      mval = list(0, 0),
      astar = 0,
      a = 1)}, error = function(e) NULL)
    if (!is.null(fit)) {
      df <- data.frame(
        effect = names(fit$effect.pe),
        estimate = fit$effect.pe,
        se = fit$effect.se,
        pval = fit$effect.pval,
        ci.low = fit$effect.ci.low,
        ci.high = fit$effect.ci.high,
        exposures = e,
        mediators = "s_community_8_0.4 -> p_community_16_0.9",
        outcomes = o)
      results_list[[k]] <- df
      k <- k + 1
    }
  }
}

Metal.species.pathway.neuro.med <- do.call(rbind, results_list)


Metal.species.pathway.neuro.med.wide <- Metal.species.pathway.neuro.med %>%
  # keep only needed cols + make sure effect labels are clean
  transmute(
    exposure = exposures,
    mediator = mediators,
    outcome  = outcomes,
    effect   = as.character(effect),
    estimate, pval, ci.low, ci.high
  ) %>%
  # create formatted "beta (95% CI)" text
  mutate(
    beta_ci = sprintf("%.3f (%.3f, %.3f)", estimate, ci.low, ci.high),
    p = ifelse(is.na(pval), NA_character_, sprintf("%.3f", pval))
  ) %>%
  # if there are accidental duplicates per path+effect, keep the first (or change rule)
  distinct(exposure, mediator, outcome, effect, .keep_all = TRUE) %>%
  # pivot to one row per path
  pivot_wider(
    id_cols = c(exposure, mediator, outcome),
    names_from = effect,
    values_from = c(beta_ci, p),
    names_glue = "{effect}_{.value}"
  ) %>%
  arrange(exposure, mediator, outcome)
