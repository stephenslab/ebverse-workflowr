library(workflowr)
wflow_build("ebverse_tutorial_stephens_lab.Rmd",local = T,verbose = T,
            view = F)

stop()

# ---------------------------------------------------------------------

devtools::load_all("~/git/ebverse")
snps <- colnames(X)
fit0 <- init_susie_model(snps,L = 3,control = list(paramtol = 0.001))
fit_susie_eb <- fit_susie_model(fit0,dat)
res <- summary(fit_susie_eb)
print(res)

stop()

# ---------------------------------------------------------------------

devtools::load_all("~/git/ebverse")
X <- scale(X,center = TRUE,scale = FALSE)
y <- drop(scale(y,center = TRUE,scale = FALSE))
J <- ncol(X)
dat_ser <- prepare_ser_data(X = X,y = y,
             residual_variance = fit_susie_eb$residual_variance)
fit_ser0 <- init_ser_model(colnames(X),control = list(verbose = "detailed"))
fit_ser <- fit_ser_model(fit_ser0,dat_ser)

stop()

# ---------------------------------------------------------------------

snps <- colnames(X)
dat <- prepare_mlm_full_data(X,y,standardize = FALSE)
ser0 <- init_ser_model(snps,family = "normal",
                       control = list(maxiter = 1))
fit_susie_eb <- init_susie_model(snps,L = 1,ser = ser0,
                                 control = list(paramtol = 1e-4))
fit_susie_eb <- fit_susie_model(fit_susie_eb,dat)
res <- summary(fit_susie_eb)

stop()

# ---------------------------------------------------------------------

dat_ser <- prepare_ser_data(X = X,y = y,residual_variance = 1)
snps <- colnames(X)
init_ser_model(snps) |> 
  fit_ser_model(dat_ser) ->
  fit_ser 

# ---------------------------------------------------------------------

fit_susie_eb <- init_susie_model(snps,L = 4,
                                 control = list(paramtol = 0.001))
fit_susie_eb <- fit_susie_model(fit_susie_eb,dat)
res <- summary(fit_susie_eb,min_lbf = 0)
