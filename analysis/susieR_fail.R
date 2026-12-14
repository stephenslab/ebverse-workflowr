# Example illustrating that susie() and susie_rss(), even though they
# are run on essentially the same data, differ in some respects.
# Althoug the results of primary interest (PIPs, posterior means of
# the coefficients, etc) are nearly identical, it seems that achieving
# the same result involves some complicated corrections. By contrast
# this is achieved much more straightforwardly in the ebverse.
library(susieR)
packageVersion("susieR")
load(file.path(system.file(package = "ebverse"),
     "datasets/jsm_data.RData"))

# Compute the summary statistics.
n <- nrow(X)
J <- ncol(X)
ss <- data.frame(bhat = rep(0,J),
                 sehat = rep(0,J))
for (j in 1:J) {
  x <- X[,j]
  res <- summary(lm(y ~ x))$coefficients
  ss[j,"bhat"] <- res["x","Estimate"]
  ss[j,"sehat"] <- res["x","Std. Error"]
}
R <- cor(X)

# Run susie() and susie_rss().
fit_susie <- susie(X,y,L = 3,standardize = FALSE,
                   estimate_residual_variance = TRUE,
                   estimate_prior_variance = TRUE,
                   max_iter = 100,verbose = FALSE)
fit_susie_rss <- susie_rss(bhat = ss$bhat,shat = ss$sehat,
                           R = R,n = n,var_y = var(y),L = 3,
                           estimate_residual_variance = TRUE,
                           estimate_prior_variance = TRUE,
                           max_iter = 100,verbose = FALSE)

# Compare the two fits.
elems <- c("alpha","mu","mu2","V","KL","lbf","lbf_variable","sigma2",
           "pip","null_index","elbo","sets","pip")
expect_equivalent(coef(fit_susie)[-1],coef(fit_susie_rss)[-1],
                  tolerance = 1e-6,scale = 1)
expect_equivalent(fit_susie[elems],fit_susie_rss[elems],
                  tolerance = 1e-5,scale = 1)
