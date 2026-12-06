library(latent)

# The covariance of the rotated loadings includes their covariance with the
# estimated rotation matrix. Check the full delta method independently.
set.seed(1010)
fit <- lefa(data = lavaan::HolzingerSwineford1939[paste0("x", 1:6)],
            nfactors = 2L, estimator = "uls", meanstructure = FALSE, std.ov = TRUE,
            std.lv = TRUE, projection = "oblq", rotation = "oblimin",
            control.rotation = list(se_method = "KKT", rstarts = 1L), se = TRUE)
source_fit <- fit@extra$efa
U <- fit@uncertainty
joint <- fit@modelInfo$inference$joint_vcov
previous <- rownames(U$C)
current <- colnames(U$C)
A <- source_fit@uncertainty$vcov[previous, previous]
unrestricted <- latent:::unrestricted_model_multistep(fit)
J <- as.matrix(jacobian(unrestricted)[rownames(U$vcov), rownames(joint)])
vcov_rotated <- J %*% joint %*% t(J)

stopifnot(max(abs(joint[previous, previous] - A)) < 1e-8,
          max(abs(joint[previous, current])) > 1e-5,
          max(abs(U$B - crossprod(U$C, A %*% U$C))) < 1e-8,
          max(abs(vcov_rotated - U$vcov)) < 1e-8,
          max(abs(sqrt(diag(vcov_rotated)) - U$se)) < 1e-8,
          max(abs(information(fit)$VCOV - joint[current, current])) < 1e-8)

# Formatting and the cumulative Jacobian are obtained from the fitted object.
reference <- se(fit)
stopifnot(isTRUE(all.equal(latInspect(fit, "table_se", sort = FALSE), reference$table_se)),
          isTRUE(all.equal(latInspect(fit, "parameter_table", sort = FALSE), reference$table)),
          isTRUE(all.equal(latInspect(fit, "jacobian", parameters = current),
                           jacobian(fit, parameters = current))),
          identical(vcov(fit), U$vcov),
          identical(names(fit@uncertainty), c("vcov", "se", "H", "B", "C")))
