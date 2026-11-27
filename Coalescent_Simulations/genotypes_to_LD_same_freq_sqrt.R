library(data.table)
library(parallel)

setwd(".../")

batch <- 20; rep <- 500
N <- 25000; r <- 0.0004; mu <- 0.001; samples <- 200
nb_class_freq <- 10; nb_points <- 100
pmin <- 0.0025; pmax <- 0.9975
boot <- 1000; mis <- 0
ncores <- max(1, detectCores() - 1)

NS <- 10   # stats per row: DAB, DABAB, pApBDAB, DABs, DABr, DABABs, pApBDABs, pq, spq, cmpt
NR <- nb_points * (2 + nb_class_freq)   # 1200 rows

# ---- LD summary for ONE file: returns a 1200 x 10 matrix -------------------
# rows 1-100: all pairs | 101-200: pairs with pmin<f<pmax | 201-1200: same-freq-class pairs
ld_one <- function(file) {
  d   <- fread(file, header = FALSE, sep = "\t", quote = "")
  pos <- d[[2]] / 1e6
  G   <- as.matrix(d[, 5:(samples + 4)])
  
  fr   <- rowMeans(G)
  keep <- fr > 0 & fr < 1                           # drop monomorphic sites
  G <- G[keep, , drop = FALSE]; pos <- pos[keep]
  
  if (mis != 0) {                                   # misspecified mutations
    rows <- sample.int(nrow(G), rbinom(1, nrow(G), mis))
    if (length(rows)) G[rows, ] <- 1 - G[rows, ]
  }
  fr <- rowMeans(G)
  
  Dm  <- tcrossprod(G - fr) / samples               # all pairwise D_AB at once
  iu  <- which(upper.tri(Dm))
  ii  <- row(Dm)[iu]; jj <- col(Dm)[iu]
  
  dAB  <- Dm[iu]
  fA   <- fr[ii]; fB <- fr[jj]
  pqAB <- fA * (1 - fA) * fB * (1 - fB)
  bin  <- pmin(floor(abs(pos[jj] - pos[ii]) * nb_points) + 1, nb_points)
  
  v <- cbind(dAB,                    # 1 DAB
             dAB^2,                  # 2 DABAB
             fA * fB * dAB,          # 3 pApBDAB
             dAB / pqAB,             # 4 DABs
             dAB / sqrt(pqAB),       # 5 DABr
             dAB^2 / pqAB,           # 6 DABABs
             fA * fB * dAB / pqAB,   # 7 pApBDABs
             pqAB,                   # 8 pq
             sqrt(pqAB),             # 9 spq
             1)                      # 10 cmpt
  
  agg <- function(sel, grp, nrows) {
    out <- matrix(0, nrows, NS)
    if (any(sel)) {
      s <- rowsum(v[sel, , drop = FALSE], grp[sel])
      out[as.integer(rownames(s)), ] <- s
    }
    out
  }
  
  all_ <- agg(rep(TRUE, length(bin)), bin, nb_points)
  fr_  <- agg(fA > pmin & fA < pmax & fB > pmin & fB < pmax, bin, nb_points)
  
  # same-frequency classes: class = int(nbfrv * p), 0-indexed;
  # a pair is kept only if both sites are in the same class
  clsA <- pmin(as.integer(nb_class_freq * fA), nb_class_freq - 1L)
  clsB <- pmin(as.integer(nb_class_freq * fB), nb_class_freq - 1L)
  same <- agg(clsA == clsB, clsA * nb_points + bin, nb_class_freq * nb_points)
  
  rbind(all_, fr_, same)                # 1200 x 10
}

# ---- run all files in parallel, summing replicates within each batch -------
for (k in mu) for (j in r) {
  file_pattern <- paste0("N_", N, "_mu_", format(k, scientific = FALSE),
                         "_r_", format(j, scientific = FALSE), "_samples_", samples)
  files <- list.files(pattern = file_pattern)
  
  batch_sums <- matrix(0, nrow = batch, ncol = NR * NS)
  
  for (m in 1:batch) {
    targets <- sapply(1:rep, function(q)
      files[grep(paste0("batch_", m, "_rep_", q, ".tsv"), files, fixed = TRUE)][1])
    targets <- targets[!is.na(targets)]          # skip missing replicates
    if (length(targets) < rep)
      warning("batch ", m, ": only ", length(targets), " of ", rep, " files found")
    
    res <- mclapply(targets, ld_one, mc.cores = ncores)   # use parLapply on Windows
    batch_sums[m, ] <- Reduce(`+`, lapply(res, as.vector))
    rm(res)
  }
  
  # ---- bootstrap over batches ----------------------------------------------
  tot    <- colSums(batch_sums)
  counts <- t(replicate(boot, tabulate(sample.int(batch, batch, replace = TRUE), batch)))
  B      <- counts %*% batch_sums                       # boot x (1200*10)
  dim(B)   <- c(boot, NR, NS)
  dim(tot) <- c(NR, NS)
  
  ratio <- function(num, den) B[, , num] / B[, , den]
  boots <- list(DAB      = ratio(1, 8),    # DAB / pq
                DABr_sp  = ratio(1, 9),    # DAB / spq
                DABAB    = ratio(2, 8),
                pApBDAB  = ratio(3, 8),
                DABs     = ratio(4, 10),   # / cmpt
                DABr     = ratio(5, 10),
                DABABs   = ratio(6, 10),
                pApBDABs = ratio(7, 10))
  q <- lapply(boots, function(m) apply(m, 2, quantile, probs = c(0.05, 0.95), na.rm = TRUE))
  
  out <- data.frame(
    DAB      = tot[,1], DAB_2      = q$DAB[1,],      DAB_3      = q$DAB[2,],
    DABsp    = tot[,1], DABsp_2    = q$DABr_sp[1,],  DABsp_3    = q$DABr_sp[2,],   # total DAB, quantiles of DAB/spq
    DABAB    = tot[,2], DABAB_2    = q$DABAB[1,],    DABAB_3    = q$DABAB[2,],
    pApBDAB  = tot[,3], pApBDAB_2  = q$pApBDAB[1,],  pApBDAB_3  = q$pApBDAB[2,],
    DABs     = tot[,4], DABs_2     = q$DABs[1,],     DABs_3     = q$DABs[2,],
    DABr     = tot[,5], DABr_2     = q$DABr[1,],     DABr_3     = q$DABr[2,],
    DABABs   = tot[,6], DABABs_2   = q$DABABs[1,],   DABABs_3   = q$DABABs[2,],
    pApBDABs = tot[,7], pApBDABs_2 = q$pApBDABs[1,], pApBDABs_3 = q$pApBDABs[2,],
    pq = tot[,8], spq = tot[,9], cmpt = tot[,10])
  
  outfile <- paste0(".../same_freq_sqrt/sample_N", N,
                    "_U", mu, "_R", r, "_mis", mis, "_n", samples, "_pmin", pmin,
                    "_pmax", pmax, "_nbatch", batch, "_rp", rep, "_nbfr", nb_class_freq,
                    "_nboot", boot, ".txt")
  write.table(out, outfile, row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
}
