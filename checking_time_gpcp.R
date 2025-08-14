library(AlphaSimR)
library(gpcp)
library(ggplot2)

source("~/gpcp_simulation_functions.R") 

# —— Simulation setup (once) ——
nChr      <- 18
segSites  <- 20000
nQTL      <- 56
nBurnIn   <- 20

# 1. Generate founders
founders <- runMacs(nInd = 1000, nChr = nChr, segSites = segSites)

# 2. Set up SimParam
SP <- SimParam$new(founders)
SP$addSnpChip(10000)
SP$addTraitAD(nQtlPerChr = nQTL, meanDD = 4, varDD = 0.001)

# 3. Burn‐in cross to get trait architecture
pop0 <- newPop(founders, simParam = SP)
pop0 <- setPheno(pop0, simParam = SP)
plan <- makeCrossPlan(ids = pop0@id, nProgeny = 1000)
pop0 <- makeCross(pop0, plan, simParam = SP)

# 4. Final base population with phenotypes
pop <- setPheno(pop0, simParam = SP)
snpdata   <- pullSnpGeno(pop, simParam = SP)
G_error   <- introduceGenotypingErrors(snpdata, error_rate = 0.01)

# 5. Build phenotype data.frame
pheno <- data.frame(
  trait = AlphaSimR::gv(pop),
  Name  = rownames(snpdata),
  row.names = NULL
)
Nm=ncol(G_error)
# —— Loop over marker counts —— 
marker_counts <- c(2000,6000,12000,20000,50000,10000,50000,100000,150000,Nm)
time_secs     <- numeric(length(marker_counts))

for (i in seq_along(marker_counts)) {
  m <- marker_counts[i]
  cat("Running with", m, "markers...\n")
  
  # subset the genotype matrix to first m markers
  geno_sub  <- G_error[, seq_len(m)]
  
  t0 <- Sys.time()
  res <- runGPCP(
    phenotypeFile = pheno,
    genotypeData   = geno_sub,
    genotypes      = "Name",
    traits         = "Trait1",
    weights        = 1,
    Ploidy         = 2,
    NCrosses       = 100
  )
  t1 <- Sys.time()
  
  time_secs[i] <- as.numeric(difftime(t1, t0, units = "secs"))
}

# 6. Compile results and plot
results_df <- data.frame(
  nMarkers = marker_counts,
  timeSec  = time_secs
)

ggplot(results_df, aes(x = nMarkers, y = timeSec)) +
  geom_point(size = 3) +
  geom_line() +
  labs(
    x     = "Number of Markers",
    y     = "Time (seconds)",
    title = "GPCP Runtime vs. Number of Markers"
  ) +
  theme_minimal()


###########################################################################
# the different sample‐sizes you want to test:
nInds     <- c(250, 500, 1000, 2000, 5000)
maxInd    <- max(nInds)

# how many markers to fix at:
nMarkers  <- 18000

# —— 1. Generate “max” population once ——
founders <- runMacs(nInd = maxInd, nChr = nChr, segSites = segSites)
SP       <- SimParam$new(founders)
SP$addSnpChip(10000)
SP$addTraitAD(nQtlPerChr = nQTL, mean=0, var=1,meanDD = 4, varDD = 0.001)

# burn-in to establish d/a etc.
pop0 <- newPop(founders, simParam = SP)
pop0 <- setPheno(pop0, simParam = SP)
plan <- makeCrossPlan(ids = pop0@id, nProgeny = maxInd)
pop0 <- makeCross(pop0, plan, simParam = SP)

# final base pop
pop     <- setPheno(pop0, simParam = SP)
snpdata <- pullSnpGeno(pop, simParam = SP)
G_error <- introduceGenotypingErrors(snpdata, error_rate = 0.01)

# build phenotype df
pheno_full <- data.frame(
  trait = AlphaSimR::gv(pop),
  Name  = rownames(snpdata),
  row.names = NULL
)

# make sure we have at least 18k markers…
if(ncol(G_error) < nMarkers) {
  stop("Only ", ncol(G_error), " markers available; reduce nMarkers.")
}
geno_full <- G_error[, seq_len(nMarkers)]

# —— 2. Loop over nInds and time runGPCP ——
time_secs2 <- numeric(length(nInds))

for (i in seq_along(nInds)) {
  k <- nInds[i]
  cat("Testing nInd =", k, "...\n")
  
  geno_k  <- geno_full[1:k, ]
  pheno_k <- pheno_full[1:k, ]
  
  t0 <- Sys.time()
  res <- runGPCP(
    phenotypeFile = pheno_k,
    genotypeData   = geno_k,
    genotypes      = "Name",
    traits         = "Trait1",
    weights        = 1,
    Ploidy         = 2,
    NCrosses       = 100
  )
  t1 <- Sys.time()
  
  time_secs2[i] <- as.numeric(difftime(t1, t0, units = "secs"))
}

# —— 3. Plot results ——
results_df2 <- data.frame(
  nInd    = nInds,
  runtime = time_secs2
)

ggplot(results_df2, aes(x = nInd, y = runtime)) +
  geom_point(size = 3) +
  geom_line() +
  labs(
    x     = "Number of Individuals",
    y     = "Time (seconds)",
    title = "GPCP Runtime vs. Sample Size"
  ) +
  theme_minimal()
