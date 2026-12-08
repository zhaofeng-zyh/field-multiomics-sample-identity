# D1 功效模拟器（generic）。生成模型照录 S4 task2.5：
#   y_ij = b[garden] + u_i + t_i + e_ij ; b~N(0,1); u~N(0,v*K); t~N(0,(1-v)/2); e~N(0,(1-v)/2)
sim_power <- function(F, gi, ti, v, nrep, seed, G=NULL, ncores=1) {
  n <- F$n; nt <- F$nt; if (is.null(G)) G <- max(gi)
  s2t <- (1-v)/2; s2e <- (1-v)/2
  set.seed(seed)
  # 预生成全部随机数，保证并行与串行结果一致（seed 只用一次）
  RB <- matrix(rnorm(nrep*G),  nrep, G)
  RU <- matrix(rnorm(nrep*nt), nrep, nt)
  RT <- matrix(rnorm(nrep*nt), nrep, nt)
  RE <- matrix(rnorm(nrep*n),  nrep, n)
  one <- function(r) {
    u  <- sqrt(v) * as.vector(F$L %*% RU[r,])
    y  <- RB[r,][gi] + u[ti] + (sqrt(s2t)*RT[r,])[ti] + sqrt(s2e)*RE[r,]
    o  <- fit_and_judge(F, y)
    data.frame(rep=r, ok=o$ok, Vu=o$Vu, Vt=o$Vt, Ve=o$Ve, prop=o$prop, se_u=o$se_u,
               ci_lo=o$ci_lo, ci_hi=o$ci_hi, ci_width=o$ci_width,
               detect_wald=o$detect_wald, p_lrt=o$p_lrt, detect_lrt=o$detect_lrt,
               edge_u=o$edge_u, edge_t=o$edge_t, uninformative=o$uninformative, y9=o$y9)
  }
  res <- if (ncores > 1) do.call(rbind, mclapply(seq_len(nrep), one, mc.cores=ncores, mc.preschedule=TRUE))
         else do.call(rbind, lapply(seq_len(nrep), one))
  res$v_true <- v
  res
}

wilson <- function(x, n, z=1.96) {
  if (n == 0) return(c(NA,NA))
  p <- x/n; d <- 1 + z^2/n
  c((p + z^2/(2*n) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
    (p + z^2/(2*n) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}

summarize_power <- function(res) {
  ok <- res[res$ok,]
  nw <- sum(!is.na(ok$detect_wald)); xw <- sum(ok$detect_wald, na.rm=TRUE)
  nl <- sum(!is.na(ok$detect_lrt));  xl <- sum(ok$detect_lrt,  na.rm=TRUE)
  ny <- nrow(res); xy <- sum(res$y9)
  cw <- wilson(xw, nw); cl <- wilson(xl, nl); cy <- wilson(xy, ny)
  data.frame(v_true=res$v_true[1], nrep=nrow(res), n_ok=nrow(ok),
    power_wald=xw/nw, power_wald_lo=cw[1], power_wald_up=cw[2],
    power_lrt=if(nl>0) xl/nl else NA, power_lrt_lo=cl[1], power_lrt_up=cl[2],
    y9_rate=xy/ny, y9_lo=cy[1], y9_up=cy[2],
    edge_u_rate=mean(ok$edge_u, na.rm=TRUE), edge_t_rate=mean(ok$edge_t, na.rm=TRUE),
    uninf_rate=mean(res$uninformative, na.rm=TRUE),
    median_prop=median(ok$prop, na.rm=TRUE),
    median_ci_width=median(ok$ci_width, na.rm=TRUE))
}
