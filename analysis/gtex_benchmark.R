# Small timing benchmark using a GTEx data set.
set.seed(1)
load("../data/gtex_aurka_muscle.RData")
storage.mode(X) <- "double"
n <- nrow(X)
J <- ncol(X)

# Compute the summary statistics.
cat("Computing the summary statistics.\n")
snps <- colnames(X)
ss <- data.frame(bhat = rep(0,J),
                 sehat = rep(0,J),
                 row.names = snps)
for (j in 1:J) {
  x <- X[,j]
  res <- summary(lm(y ~ x))$coefficients
  ss[j,"bhat"] <- res["x","Estimate"]
  ss[j,"sehat"] <- res["x","Std. Error"]
}
R <- cor(X)

library(susieR)
cat("susieR",as.character(packageVersion("susieR")),"\n")

# susieR::susie
cat("susieR::susie():\n")
t0 <- proc.time()
fit_susie <- susie(X,y,L = 2,standardize = FALSE,
                   estimate_residual_variance = TRUE,
                   estimate_prior_variance = TRUE,
                   max_iter = 10,tol = 1e-8,
                   min_abs_cor = 0,verbose = FALSE)
t1 <- proc.time()
print(t1 - t0)

# susieR::susie_rss
cat("susieR::susie_rss():\n")
t0 <- proc.time()
suppressMessages(fit_susie_rss <- 
  susieR::susie_rss(bhat = ss$bhat,shat = ss$sehat,
                    R = R,n = n,var_y = var(y),L = 2,
                    estimate_residual_variance = TRUE,
                    estimate_prior_variance = TRUE,
                    max_iter = 10,min_abs_cor = 0,
                    verbose = FALSE))
t1 <- proc.time()
print(t1 - t0)

# ebverse, sample-level ("full") data
library(ebverse)
cat("ebverse",as.character(packageVersion("ebverse")),"\n")
cat("ebverse, full data:\n")
t0 <- proc.time()
dat <- prepare_mlm_full_data(X,y,standardize = FALSE)
fit_susie_eb <- init_susie_model(snps,L = 2,
                                 control = list(paramtol = 1e-8,
                                                maxiter = 10,
                                                verbose = "none"))
fit_susie_eb <- fit_susie_model(fit_susie_eb,dat)
t1 <- proc.time()
print(t1 - t0)

# ebverse, summary data
cat("ebverse, summary data:\n")
bhat  <- setNames(ss$bhat,rownames(ss))
sehat <- setNames(ss$sehat,rownames(ss))
t0 <- proc.time()
dat_ss <- prepare_mlm_summary_data(R = R,bhat = bhat,sehat = sehat,
                                   n = n,var_y = var(y))
fit_susie_rss_eb <- init_susie_model(snps,L = 2,
                                     control = list(paramtol = 1e-8,
                                                    maxiter = 10,
                                                    verbose = "none"))
fit_susie_rss_eb <- fit_susie_model(fit_susie_rss_eb,dat_ss)
t1 <- proc.time()
print(t1 - t0)

# PIP plot from susieR::susie.
par(mar = c(4,4,3,1),
    mfcol = c(2,2))
j <- fit_susie$sets$cs$L1
pips <- fit_susie$pip
plot(1:J,pips,pch = 20,xlab = "SNP",ylab = "PIP",
     main = "susieR::susie")
points(j,pips[j],pch = 20,col = "dodgerblue")

# PIP plot from susieR::susie_rss.
j <- fit_susie_rss$sets$cs$L1
pips <- fit_susie_rss$pip
plot(1:J,pips,pch = 20,xlab = "SNP",ylab = "PIP",
     main = "susieR::susie_rss")
points(j,pips[j],pch = 20,col = "limegreen")

# PIP plot from ebverse, full data.
res <- summary(fit_susie_eb)
j <- res$credible_sets$L1$index
pips <- res$posterior$pip
plot(1:J,pips,pch = 20,xlab = "SNP",ylab = "PIP",
     main = "ebverse, full data")
points(j,pips[j],pch = 20,col = "red")

# PIP plot from ebverse, summary data.
res <- summary(fit_susie_rss_eb)
j <- res$credible_sets$L1$index
pips <- res$posterior$pip
plot(1:J,pips,pch = 20,xlab = "SNP",ylab = "PIP",
     main = "ebverse, summary data")
points(j,pips[j],pch = 20,col = "darkorange")

