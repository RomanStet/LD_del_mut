

library(data.table)
library(parallel)

setwd(".../")

batch <- 20; rep <- 500
N <- 25000; r <- 0.0004; mu <- 0.001; samples <- 200
nb_class_freq <- 10; nb_points <- 100
pmin <- 0.0025; pmax <- 0.9975
boot <- 1000; mis <- 0
ncores <- max(1, detectCores() - 1)

fields <- c("DAB","DABAB","pApBDAB","DABs","DABABs","pApBDABs","pq","cmpt")

ld_one <- function(file) {
  d   <- fread(file, header = FALSE, sep = "\t", quote = "")
  pos <- d[[2]] / 1e6
  G   <- as.matrix(d[, 5:(samples + 4)])
  
  if (mis != 0) {                                   # misspecified mutations
    rows <- sample.int(nrow(G), rbinom(1, nrow(G), mis))
    if (length(rows)) G[rows, ] <- 1 - G[rows, ]
  }
  
  fr   <- rowMeans(G)
  keep <- fr > 0 & fr < 1                           # drop monomorphic sites
  G <- G[keep, , drop = FALSE]; pos <- pos[keep]; fr <- fr[keep]
  
  Dm  <- tcrossprod(G - fr) / samples               # all pairwise D_AB at once
  iu  <- which(upper.tri(Dm))
  ii  <- row(Dm)[iu]; jj <- col(Dm)[iu]
  
  dAB  <- Dm[iu]
  fA   <- fr[ii]; fB <- fr[jj]
  pqAB <- fA * (1 - fA) * fB * (1 - fB)
  bin  <- pmin(floor(abs(pos[jj] - pos[ii]) * nb_points) + 1, nb_points)
  
  v <- cbind(dAB, dAB^2, fA*fB*dAB, dAB/pqAB, dAB^2/pqAB, fA*fB*dAB/pqAB, pqAB, 1)
  
  agg <- function(sel, grp, nrows, vv = v) {
    out <- matrix(0, nrows, 8)
    if (any(sel)) {
      s <- rowsum(vv[sel, , drop = FALSE], grp[sel])
      out[as.integer(rownames(s)), ] <- s
    }
    out
  }
  
  all_ <- agg(rep(TRUE, length(bin)), bin, nb_points)
  fr_  <- agg(fA > pmin & fA < pmax & fB > pmin & fB < pmax, bin, nb_points)
  
  # ---- same-frequency classes ----
  # class n (n = 1..nb_class_freq): both minor allele freqs < n * 0.5/nb_class_freq
  # (cumulative classes: a pair can belong to several of them)
  mA <- pmin(fA, 1 - fA)
  mB <- pmin(fB, 1 - fB)
  
  # polarisation: if exactly one of the two A alleles is the minor one
  # (i.e. one freq < 0.5 and the other > 0.5), D_AB changes sign
  sgn <- ifelse((fA < 0.5) == (fB < 0.5), 1, -1)
  v2  <- v
  sc  <- c(1, 3, 4, 6)                  # DAB, pApBDAB, DABs, pApBDABs flip sign
  v2[, sc] <- v[, sc] * sgn             # DABAB, DABABs, pq, cmpt do not
  
  interv <- 0.5 / nb_class_freq
  same <- do.call(rbind, lapply(seq_len(nb_class_freq), function(n) {
    t <- n * interv
    agg(mA < t & mB < t, bin, nb_points, v2)
  }))
  
  rbind(all_, fr_, same)                # 1200 x 8
}

# ---- run all files in parallel, summing replicates within each batch -------
for (k in mu) for (j in r) {
  file_pattern <- paste0("N_", N, "_mu_", format(k, scientific = FALSE),
                         "_r_", format(j, scientific = FALSE), "_samples_", samples)
  files <- list.files(pattern = file_pattern)
  
  # one row per batch, 1200 x 8 summary statistics flattened to 9600 columns
  batch_sums <- matrix(0, nrow = batch, ncol = 1200 * 8)
  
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
  
  # ---- bootstrap over batches ------------------
  # each bootstrap sample = sum of `batch` batches drawn with replacement
  tot    <- colSums(batch_sums)
  counts <- t(replicate(boot, tabulate(sample.int(batch, batch, replace = TRUE), batch)))
  B      <- counts %*% batch_sums                       # boot x 9600
  dim(B)   <- c(boot, 1200, 8)
  dim(tot) <- c(1200, 8)
  
  ratio <- function(num, den) B[, , num] / B[, , den]
  boots <- list(DAB = ratio(1, 7), DABAB = ratio(2, 7), pApBDAB = ratio(3, 7),
                DABs = ratio(4, 8), DABABs = ratio(5, 8), pApBDABs = ratio(6, 8))
  q <- lapply(boots, function(m) apply(m, 2, quantile, probs = c(0.05, 0.95), na.rm = TRUE))
  
  out <- data.frame(
    DAB      = tot[,1], DAB_2      = q$DAB[1,],      DAB_3      = q$DAB[2,],
    DABAB    = tot[,2], DABAB_2    = q$DABAB[1,],    DABAB_3    = q$DABAB[2,],
    pApBDAB  = tot[,3], pApBDAB_2  = q$pApBDAB[1,],  pApBDAB_3  = q$pApBDAB[2,],
    DABs     = tot[,4], DABs_2     = q$DABs[1,],     DABs_3     = q$DABs[2,],
    DABABs   = tot[,5], DABABs_2   = q$DABABs[1,],   DABABs_3   = q$DABABs[2,],
    pApBDABs = tot[,6], pApBDABs_2 = q$pApBDABs[1,], pApBDABs_3 = q$pApBDABs[2,],
    pq = tot[,7], cmpt = tot[,8])
  
  outfile <- paste0(".../MAF/sample_N", N,
                    "_U", mu, "_R", r, "_mis", mis, "_n", samples, "_pmin", pmin,
                    "_pmax", pmax, "_nbatch", batch, "_rp", rep, "_nbfr", nb_class_freq,
                    "_nboot", boot, ".txt")
  write.table(out, outfile, row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
}

