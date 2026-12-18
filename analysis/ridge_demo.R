# TO DO: Turn this into an .Rmd file.
# 
library(glmnet)
# library(ebverse)
devtools::load_all("~/git/ebverse")

# Load the data.
load(file.path(system.file(package = "ebverse"),"datasets/jsm_data.RData"))
y <- 2*y
n <- nrow(X)
J <- ncol(X)
rownames(X) <- paste0("s",1:n)
colnames(X) <- paste0("rs",1:J)
names(y) <- paste0("s",1:n)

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
fit_glmnet <- glmnet(X,y,standardize = FALSE,maxiter = 100,
                     alpha = 0,lambda = 0.01)
b <- coef(fit_glmnet)[-1]
plot(b_true,b,pch = 20,xlim = c(-1.1,1.1),ylim = c(-1.1,1.1),
     xlab = "true",ylab = "glmnet")
abline(a = 0,b = 1,lty = "dotted",col = "magenta")
