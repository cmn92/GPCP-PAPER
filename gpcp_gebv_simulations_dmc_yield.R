# ================================================================
#      FAIR COMPARISON OF GEBV vs GPCP  –– “Fix B” IMPLEMENTED
#      -----------------------------------------------------------
#  • same parent-fraction kept (prop_keep) in both methods
#  • GPCP keeps the equivalent fraction of possible crosses
#  • each cycle starts the next generation with exactly nInd parents
#  • UC is always calculated on individual gv(for fair reporting)
#  • verbose progress printed with cat(sprintf(...))
# ================================================================

# ---- Install & load packages ----
if (!requireNamespace("AlphaSimR", quietly = TRUE)) install.packages("AlphaSimR")
if (!requireNamespace("sommer",   quietly = TRUE)) install.packages("sommer")
if (!requireNamespace("ggplot2",  quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("dplyr",    quietly = TRUE)) install.packages("dplyr")
if (!requireNamespace("AGHmatrix",quietly = TRUE)) install.packages("AGHmatrix")
Rcpp::sourceCpp("~/gpcp/src/CalcCrossMeans.cpp")

library(AlphaSimR)
library(sommer)
library(ggplot2)
library(dplyr)
library(AGHmatrix)

# ---- Parameters -------------------------------------------------
nInd_values         <- c(250, 500, 750, 1000)
n_gen_burnin        <- 10
n_gen_select        <- 50
nChr                <- 18
segSites            <- 5400
nSnpPerChr          <- 500
nQTL_per_chr        <- 100
dominance_degrees   <- c(0,0.5, 1, 2, 4)
heritabilities      <- c(0.6,0.3, 0.3, 0.3, 0.1)
trait_labels        <- c(
  "Trait 1: DMC (Dom: 0, h2: 0.6)",
  "Trait 2: Yield1 (Dom: 0.5, h2: 0.3)",
  "Trait 3: Yield2 (Dom: 1, h2: 0.3)",
  "Trait 4: Yield3 (Dom: 2, h2: 0.3)",
  "Trait 5: Yield4 (Dom: 4, h2: 0.1)"
)
userPloidy          <- 2               # diploid
prop_keep           <- 0.05            # *** parent fraction kept ***

# ---- Helpers ----------------------------------------------------
makeCrossPlan <- function(ids, probs = NULL, nProgeny) {
  nParents <- length(ids)
  if (is.null(probs)) probs <- rep(1 / nParents, nParents)
  parIdx  <- round(cumsum(2 * nProgeny * probs))
  counts  <- diff(c(0, parIdx))
  parVec  <- unlist(mapply(rep, ids, counts))
  matrix(sample(parVec), ncol = 2)
}

sel_intensity <- function(p) {         # i(p) for truncation
  z <- qnorm(1 - p)
  dnorm(z) / p
}

# ---- Storage ----------------------------------------------------
results        <- data.frame()
results_burnin <- data.frame()

# ================================================================
#                       MAIN  LOOP
# ================================================================
for (nInd in nInd_values) {
  for (trait_i in seq_along(trait_labels)) {
    cat("\n========================================\n")
    cat(sprintf("Population size = %d | %s\n", nInd, trait_labels[trait_i]))
    cat("========================================\n")
    
    ## 1  Founder pop & SimParam ----------------------------------
    founderPop <- runMacs(nInd = nInd, nChr = nChr,
                          segSites = segSites, ploidy = 2)
    SP <- SimParam$new(founderPop)
    if (dominance_degrees[trait_i] == 0) {
      SP$addTraitA(nQtlPerChr = nQTL_per_chr, mean = 0, var = 1)
    } else {
      SP$addTraitAD(nQtlPerChr = nQTL_per_chr, mean = 0, var = 1,
                    meanDD = dominance_degrees[trait_i], varDD = 0)
    }
    SP$addSnpChip(nSnpPerChr = nSnpPerChr)
    SP$setVarE(h2 = heritabilities[trait_i])
    
    pop <- newPop(founderPop, simParam = SP)
    
    ## 2  Burn-in --------------------------------------------------
    for (b in seq_len(n_gen_burnin)) {
      pop <- selectInd(pop, nInd = nInd, use = "pheno", simParam = SP)
      pop <- randCross(pop, nCrosses = nInd, nProgeny = 1, simParam = SP)
      
      mean_gv <- mean(gv(pop)); sd_gv <- sd(gv(pop))
      UC      <- mean_gv + sel_intensity(0.5) * sd_gv  # arbitrary burn-in log
      genoMat <- pullSnpGeno(pop)
      H       <- mean(rowSums(genoMat == 1) / ncol(genoMat))
      d_a     <- varD(pop) / varA(pop)
      
      gen_idx <- b - n_gen_burnin
      results_burnin <- bind_rows(
        results_burnin,
        data.frame(
          nInd        = nInd,
          generation  = gen_idx,
          trait       = trait_i,
          d_a         = d_a,
          method      = "Burnin",
          mean_GEBV   = mean_gv,
          sd_GEBV     = sd_gv,
          UC          = UC,
          H           = H,
          trait_label = trait_labels[trait_i],
          stringsAsFactors = FALSE
        )
      )
      
      cat(sprintf("Burnin | Gen %3d (%2d/%2d) → μ=%.4f σ=%.4f UC=%.4f H=%.4f\n",
                  gen_idx, b, n_gen_burnin, mean_gv, sd_gv, UC, H))
    }
    
    ## 3  Selection phase  ----------------------------------------
    for (method in c("GPCP", "GEBV")) {
      cat(sprintf("\n-- Starting method: %s --\n", method))
      parents <- pop
      
      for (gen in seq_len(n_gen_select)) {
        
        if (method == "GEBV") {
          # ---- 3a  GEBV -----------------------------------------
          offspring <- randCross(parents,
                                 nCrosses = 500, nProgeny = 2,
                                 simParam = SP)
          offspring <- setPheno(offspring, simParam = SP)
          
          genoMat <- pullSnpGeno(offspring)
          G       <- Matrix(A.mat(scale(genoMat)), sparse = T)
          pheno_df <- data.frame(ID = offspring@id,
                                 y  = offspring@pheno[, 1])
          
          fit <- mmes(y ~ 1,
                      random = ~ vsm(ism(ID), Gu = G),
                      data = pheno_df,
                      verbose = FALSE)
          
          BLUPs <- as.data.frame(fit$u)
          colnames(BLUPs) <- "gebv"
          BLUPs$ID <- rownames(BLUPs)
          
          n_keep_ind <- floor(prop_keep * nrow(BLUPs))
          keep <- BLUPs |>
            arrange(desc(gebv)) |>
            slice_head(n = n_keep_ind) |>
            pull(ID)
          
          crossPlan <- makeCrossPlan(keep, nProgeny = nInd)
          parents <- makeCross(offspring, crossPlan, simParam = SP)
          
          mean_gv <- mean(gv(parents)); sd_gv <- sd(gv(parents))
          i_ind   <- sel_intensity(prop_keep)
          UC      <- mean_gv + i_ind * sd_gv
          genoMat2 <- pullSnpGeno(parents)
          H        <- mean(rowSums(genoMat2 == 1) / ncol(genoMat2))
          
        } else {
          # ---- 3b  GPCP  (Fix B) --------------------------------
          trainingPop <- setPheno(parents, simParam = SP)
          G <- pullSnpGeno(trainingPop)
          A <- Matrix(A.mat(scale(G)),sparse = T)
          D <- Matrix(D.mat(scale(G)),sparse = T)
          
          f_vec <- rowSums(G, na.rm = TRUE) /
            apply(G, 1, function(x) sum(!is.na(x)))
          
          pheno_df <- data.frame(ID1 = trainingPop@id,
                                 y   = trainingPop@pheno[, 1],
                                 ID2 = trainingPop@id)
          
          myMod <- mmes(
            y ~ f_vec,
            random = ~ vsm(ism(ID1), Gu = A) +
              vsm(ism(ID2), Gu = D),
            rcov   = ~ units,
            nIters = 2, tolParInv = 1e-3,
            data   = pheno_df,
            verbose = FALSE
          )
          
          subA <- myMod$uList[[1]]; subD <- myMod$uList[[2]]
          
          A.G <- G - (userPloidy / 2)
          D.G <- 1 - abs(A.G)
          lambda <- 1e-6
          A.T    <- A.G %*% t(A.G)
          A.Tinv <- solve(A.T + lambda * diag(nrow(A.T)))
          A.TTinv<- t(G) %*% A.Tinv
          
          D.T    <- D.G %*% t(D.G)
          D.Tinv <- solve(D.T + lambda * diag(nrow(D.T)))
          D.TTinv<- t(D.G) %*% D.Tinv
          
          addEff <- A.TTinv %*% matrix(subA, ncol = 1)
          domEff <- D.TTinv %*% matrix(subD, ncol = 1)
          
          genoForCross <- pullSnpGeno(parents)
          crossRaw <- calcCrossMean(genoForCross,
                                    as.numeric(addEff),
                                    as.numeric(domEff),
                                    userPloidy)
          
          total_crosses <- nrow(crossRaw)
          n_keep_ind<- 1000
          #n_keep_ind    <- floor(prop_keep * nInd)
         # p_cross       <- choose(n_keep_ind, 2) / choose(nInd, 2)
          #p_cross       <- min(max(p_cross, 1 / total_crosses), 1)
          
          #n_keep_cross <- max(1, floor(p_cross * total_crosses))
          crossPlan <- head(
            crossRaw[order(crossRaw[, 3], decreasing = TRUE), 1:2],
            n = 1000
          )
          
          prog_per_cross <- ceiling(nInd / n_keep_cross)
          offspring <- makeCross(parents, crossPlan,
                                 nProgeny = 1,
                                 simParam = SP)
          # if (length(offspring@id) > 1000) {
          #   crossPlan <- head(
          #     crossRaw[order(crossRaw[, 3], decreasing = TRUE), 1:2],
          #     n = 1000
          #   )
            
          #   prog_per_cross <- ceiling(nInd / n_keep_cross)
          #   offspring <- makeCross(parents, crossPlan,
          #                          nProgeny = prog_per_cross,
          #                          simParam = SP)
          # }
          
          parents <- offspring
          mean_gv <- mean(gv(parents)); sd_gv <- sd(gv(parents))
          i_cross <- sel_intensity(p_cross)
          UC      <- mean_gv + i_cross * sd_gv
          genoMat2 <- pullSnpGeno(parents)
          H        <- mean(rowSums(genoMat2 == 1) / ncol(genoMat2))
        }
        
        # ---- Save & print --------------------------------------
        results <- bind_rows(
          results,
          data.frame(
            nInd        = nInd,
            generation  = gen,
            trait       = trait_i,
            method      = method,
            mean_GEBV   = mean_gv,
            sd_GEBV     = sd_gv,
            UC          = UC,
            H           = H,
            trait_label = trait_labels[trait_i],
            stringsAsFactors = FALSE
          )
        )
        new_ind = length(offspring@id)
        cat(sprintf("%s | Gen %2d/%2d nInd=%d → μ=%.4f σ=%.4f UC=%.4f H=%.4f\n",
                    method, gen, n_gen_select,new_ind, mean_gv, sd_gv, UC, H))
      }
    }
  }
}

# ================================================================
#          RESULTS  &  QUICK  PLOTS                  
# ================================================================
all_results <- bind_rows(results_burnin, results) |>
  mutate(trait_label = factor(trait_label, levels = trait_labels),
         nInd_factor = factor(nInd, levels = nInd_values))

#all_results <- readr::read_csv("~/clonal_selection_all_results_0_0po5_1_2_4.csv")
# Prepare data for continuity
burnin_data <- dplyr::filter(all_results, method == "Burnin")
selection_data <- dplyr::filter(all_results, method != "Burnin")
burnin_at_0 <- dplyr::filter(burnin_data, generation == 0)
sel_methods <- unique(selection_data$method)
appended <- lapply(sel_methods, function(m) {
  burnin_at_0 |> dplyr::mutate(method = m)
}) |> dplyr::bind_rows()
selection_with_0 <- dplyr::bind_rows(selection_data, appended)

p_mean_sd <- ggplot() +
  geom_line(data = burnin_data,
            aes(generation, mean_GEBV,
                group = interaction(nInd_factor, trait_label)),
            colour = "grey") +
  geom_ribbon(data = selection_with_0,
              aes(generation,
                  ymin = mean_GEBV - sd_GEBV,
                  ymax = mean_GEBV + sd_GEBV,
                  fill = method), alpha = 0.3) +
  geom_line(data = selection_with_0,
            aes(generation, mean_GEBV, colour = method)) +
  facet_grid(rows = vars(nInd_factor),
             cols  = vars(trait_label), scales = "fixed") +
  labs(x = "Generation", y = "Mean GEBV") +
  theme_bw() + theme(legend.position = "top",
                     #strip.text = element_text(size = 14)
                     )

p_UC <- ggplot() +
  geom_line(data = burnin_data,
            aes(generation, UC,
                group = interaction(nInd_factor, trait_label)),
            colour = "grey") +
  geom_line(data = selection_with_0,
            aes(generation, UC, colour = method)) +
  facet_grid(rows = vars(nInd_factor),
             cols  = vars(trait_label), scales = "fixed") +
  labs(x = "Generation", y = "Usefulness Criterion (UC)") +
  theme_bw() +theme(legend.position = "top",
                    #strip.text = element_text(size = 14)
                    )

p_H <- ggplot() +
  geom_line(data = dplyr::filter(all_results, method == "Burnin"),
            aes(generation, H,
                group = interaction(nInd_factor, trait_label)),
            colour = "grey") +
  geom_line(data = selection_with_0,
            aes(generation, H, colour = method)) +
  facet_grid(rows = vars(nInd_factor),
             cols  = vars(trait_label)) +
  labs(x = "Generation", y = "Heterozygosity (H)") +
  theme_bw() + theme(legend.position = "top",
                     #strip.text = element_text(size = 14)
                     )

print(p_mean_sd)
print(p_UC)
print(p_H)

ggsave("UC.png", p_UC, width = 12, height = 8, dpi = 500)
ggsave("mean_sd.png", p_mean_sd, width = 12, height = 8, dpi = 500)
ggsave("H.png", p_H, width = 12, height = 8, dpi = 500)
write.csv(all_results,
          "clonal_selection_all_results_0_0po5_1_2_4.csv",
          row.names = FALSE)

