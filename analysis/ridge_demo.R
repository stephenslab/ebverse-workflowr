# TO DO: Turn this into an .Rmd file.
# 
library(glmnet)
# library(ebverse)
devtools::load_all("~/git/ebverse")
set.seed(1)

# Simulate a data set.
n  <- 1000
J  <- 40
X  <- matrix(rnorm(n*J),n,J)
b0 <- -1
b  <- rnorm(J)
e  <- rnorm(n,sd = 1)
y  <- drop(b0 + X %*% b + e)
b_true <- b
rownames(X) <- paste0("s",1:n)
colnames(X) <- paste0("rs",1:J)
names(y)    <- paste0("s",1:n)
snps        <- colnames(X)

# Compute the summary statistics.
ss <- data.frame(bhat = rep(0,J),
                 sehat = rep(0,J),
                 row.names = colnames(X))
for (j in 1:J) {
  x <- X[,j]
  res <- summary(lm(y ~ x))$coefficients
  ss[j,"bhat"] <- res["x","Estimate"]
  ss[j,"sehat"] <- res["x","Std. Error"]
}
R <- cor(X)

# Fit a ridge regression model using glmnet.
fit_glmnet <- glmnet(X,y,standardize = FALSE,maxiter = 100,alpha = 0,
                     lambda = 0.01)
b <- coef(fit_glmnet)[-1]
plot(b_true,b,pch = 20,xlim = c(-1.1,1.1),ylim = c(-1.1,1.1),
     xlab = "true",ylab = "glmnet")
abline(a = 0,b = 1,lty = "dotted",col = "magenta")

# Fit a ridge regression model using the ebverse.
dat    <- prepare_mlm_full_data(X,y,standardize = FALSE)
fit_eb <- init_ridge_model(snps,shrinkage_level = 0.01)
fit_eb <- fit_ridge_model(fit_eb,dat)
