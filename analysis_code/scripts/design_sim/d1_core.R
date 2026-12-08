# D1 核心库：快速 REML（Woodbury + K 特征分解）+ P3 冻结 reml_ll 参照实现 + 设计生成器
# 冻结判据见 _frozen/PREREG_D1_设计要求模拟_v1.md (sha256 a90ef290c089ebc8f07ed2d349acc18558ad4409b9de3d1b2c6bc4288d377456)
# 本文件不含任何判据阈值以外的自由参数；阈值一律从 PREREG 常量区读取。
suppressMessages({library(parallel)})

## ---------- PREREG 常量（与冻结文件逐字一致，禁止在别处硬编码） ----------
THR_SEP_MAIN   <- 0.70   # A2 可分主判据 R2_w <= 0.70   (方法学 v1.1 L132)
THR_VIF5_R2    <- 0.80   # A3 VIF<5
THR_VIF10_R2   <- 0.90   # A3 VIF<10
THR_R2_CONSERV <- 0.50   # A3 保守读法
EDGE_FRAC      <- 1e-4   # B3 edge_u 阈值（照录 task32b_directREML.R）
UNINF_WIDTH    <- 0.6    # B3 uninformative 阈值（照录）
EDGE_DETECT    <- 1e-6   # B2 强制非检出阈值
Y9_MAIN        <- 0.50   # B4 主判据（方法学 v1.1 L132「>50% 降级」）
Y9_SECOND      <- 0.20   # B4 次判据（本任务新定）
POWER_TARGET   <- 0.80
ALPHA1         <- 0.025

## ---------- 参照实现：与 P3 task32b_directREML.R 的 reml_ll 逐字同式 ----------
make_ref_ll <- function(K, Z, X) {
  n <- nrow(Z); ZKZ <- Z %*% K %*% t(Z); ZZ <- Z %*% t(Z); In <- diag(n)
  function(y, Vu, Vt, Ve) {
    V <- Vu*ZKZ + Vt*ZZ + Ve*In
    ch <- tryCatch(chol(V), error=function(e) NULL); if (is.null(ch)) return(-1e10)
    logdetV <- 2*sum(log(diag(ch))); Vi <- chol2inv(ch)
    XtVi <- crossprod(X, Vi); W <- XtVi %*% X
    chW <- tryCatch(chol(W), error=function(e) NULL); if (is.null(chW)) return(-1e10)
    logdetW <- 2*sum(log(diag(chW))); Viy <- Vi %*% y
    b <- chol2inv(chW) %*% (XtVi %*% y)
    yPy <- sum(y*Viy) - sum((crossprod(X,Viy))*b)
    -0.5*(logdetV + logdetW + yPy)
  }
}

## ---------- 快速实现：V = Ve I + Z A Z', A = Vu K + Vt I ----------
## Woodbury: V^-1 = (I - Zs M^-1 Zs'/Ve)/Ve ,  Zs = Z U , M = diag(1/(Vu d + Vt)) + Zs'Zs/Ve
## |V| = Ve^n * prod(Vu d + Vt) * |M|      (行列式引理)
make_fast <- function(K, Z, X) {
  n <- nrow(Z); nt <- ncol(Z); p <- ncol(X)
  E <- eigen(K, symmetric=TRUE); U <- E$vectors; d <- pmax(E$values, 0)
  Zs  <- Z %*% U                      # n x nt
  C   <- crossprod(Zs)                # nt x nt = U' Z'Z U
  ZsX <- crossprod(Zs, X)             # nt x p
  XtX <- crossprod(X)
  ncomp <- if (max(colSums(Z)) > 1) 3L else 2L   # 无树内重复时 Vt 与 Ve 不可识别，退化为 2 分量
  list(n=n, nt=nt, p=p, d=d, U=U, Zs=Zs, C=C, ZsX=ZsX, XtX=XtX, ncomp=ncomp,
       L = U %*% diag(sqrt(d)),       # 用于模拟 g = sqrt(Vu) L z
       prep_y = function(y) list(y=y, Zsy=crossprod(Zs, y), Xty=crossprod(X, y), yty=sum(y*y)),
       ll = function(py, Vu, Vt, Ve) {
         a <- Vu*d + Vt
         if (any(a <= 0) || Ve <= 0) return(-1e10)
         M  <- C/Ve; diag(M) <- diag(M) + 1/a
         R  <- tryCatch(chol(M), error=function(e) NULL); if (is.null(R)) return(-1e10)
         logdetM <- 2*sum(log(diag(R)))
         RHS <- cbind(ZsX, py$Zsy)
         S   <- backsolve(R, backsolve(R, RHS, transpose=TRUE))
         G   <- crossprod(RHS, S)
         XtViX <- (XtX      - G[1:p,1:p,drop=FALSE]/Ve)/Ve
         XtViy <- (py$Xty   - G[1:p,p+1,drop=FALSE]/Ve)/Ve
         ytViy <- (py$yty   - G[p+1,p+1]/Ve)/Ve
         chW <- tryCatch(chol(XtViX), error=function(e) NULL); if (is.null(chW)) return(-1e10)
         logdetW <- 2*sum(log(diag(chW)))
         b   <- chol2inv(chW) %*% XtViy
         yPy <- ytViy - sum(XtViy*b)
         logdetV <- n*log(Ve) + sum(log(a)) + logdetM
         -0.5*(logdetV + logdetW + yPy)
       })
}

## ---------- 拟合：多起点 L-BFGS-B（起点固定，非 oracle） ----------
STARTS_FULL <- list(c(.1,.1,.5), c(.4,.05,.2), c(.25,.25,.5))
STARTS_NULL <- list(c(.1,.5), c(.3,.2))
LO <- log(1e-8); UP <- log(50)

fit_full <- function(F, py, starts=STARTS_FULL) {
  best <- NULL
  if (F$ncomp == 3L) {
    for (s in starts) {
      o <- tryCatch(optim(log(pmax(s,1e-8)),
             function(lp) -F$ll(py, exp(lp[1]), exp(lp[2]), exp(lp[3])),
             method="L-BFGS-B", lower=LO, upper=UP), error=function(e) NULL)
      if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o }
    if (is.null(best)) return(NULL)
    return(list(v=exp(best$par), ll=-best$value))
  }
  st2 <- unique(c(lapply(starts, function(s) c(s[1], s[2]+s[3])), list(c(.3,.5))))
  for (s in st2) {
    o <- tryCatch(optim(log(pmax(s,1e-8)),
           function(lp) -F$ll(py, exp(lp[1]), 1e-8, exp(lp[2])),
           method="L-BFGS-B", lower=LO, upper=UP), error=function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o }
  if (is.null(best)) return(NULL)
  e <- exp(best$par); list(v=c(e[1], 0, e[2]), ll=-best$value)
}
fit_null <- function(F, py, starts=STARTS_NULL) {
  best <- NULL
  if (F$ncomp == 3L) {
    for (s in starts) {
      o <- tryCatch(optim(log(pmax(s,1e-8)),
             function(lp) -F$ll(py, 0, exp(lp[1]), exp(lp[2])),
             method="L-BFGS-B", lower=LO, upper=UP), error=function(e) NULL)
      if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o }
    if (is.null(best)) return(NULL)
    return(list(v=exp(best$par), ll=-best$value))
  }
  for (s in list(0.6, 1.0)) {
    o <- tryCatch(optim(log(s), function(lp) -F$ll(py, 0, 1e-8, exp(lp)),
           method="L-BFGS-B", lower=LO, upper=UP), error=function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o }
  if (is.null(best)) return(NULL)
  list(v=c(0, exp(best$par)), ll=-best$value)
}

## SE(Vu) 与 prop_g 的 delta 法 CI：自然尺度 REML 观测信息阵
se_and_ci <- function(F, py, v) {
  out <- list(se_u=NA_real_, prop=NA_real_, ci_lo=NA_real_, ci_hi=NA_real_, ci_width=NA_real_)
  tot <- sum(v); out$prop <- v[1]/tot
  if (F$ncomp == 3L) {
    H <- tryCatch(optimHess(v, function(x){ if (any(x <= 0)) return(1e10)
            -F$ll(py, x[1], x[2], x[3]) }), error=function(e) NULL)
    g <- c((tot - v[1])/tot^2, -v[1]/tot^2, -v[1]/tot^2)
  } else {
    v2 <- c(v[1], v[3])
    H <- tryCatch(optimHess(v2, function(x){ if (any(x <= 0)) return(1e10)
            -F$ll(py, x[1], 1e-8, x[2]) }), error=function(e) NULL)
    g <- c((tot - v[1])/tot^2, -v[1]/tot^2)
  }
  if (is.null(H)) return(out)
  Sg <- tryCatch(solve(H), error=function(e) NULL); if (is.null(Sg)) return(out)
  dg <- diag(Sg); if (any(!is.finite(dg)) || any(dg < 0)) return(out)
  out$se_u <- sqrt(dg[1])
  vp <- as.numeric(t(g) %*% Sg %*% g)
  if (is.finite(vp) && vp >= 0) { sdp <- sqrt(vp)
    out$ci_lo <- max(0, out$prop - 1.96*sdp); out$ci_hi <- min(1, out$prop + 1.96*sdp)
    out$ci_width <- out$ci_hi - out$ci_lo }
  out
}

## 单次「拟合 + 判据」：返回 PREREG B2/B3 的全部量
fit_and_judge <- function(F, y) {
  py <- F$prep_y(y)
  ff <- fit_full(F, py); nl <- fit_null(F, py)
  o <- list(ok=FALSE, Vu=NA, Vt=NA, Ve=NA, prop=NA, se_u=NA, ci_lo=NA, ci_hi=NA,
            ci_width=NA, detect_wald=NA, p_lrt=NA, detect_lrt=NA,
            edge_u=NA, edge_t=NA, uninformative=NA, y9=TRUE)
  if (is.null(ff)) return(o)
  v <- ff$v; tot <- sum(v)
  o$ok <- TRUE; o$Vu <- v[1]; o$Vt <- v[2]; o$Ve <- v[3]; o$prop <- v[1]/tot
  o$edge_u <- v[1] < EDGE_FRAC*tot; o$edge_t <- v[2] < EDGE_FRAC*tot
  s <- se_and_ci(F, py, v)
  o$se_u <- s$se_u; o$ci_lo <- s$ci_lo; o$ci_hi <- s$ci_hi; o$ci_width <- s$ci_width
  o$detect_wald <- isTRUE(!is.na(s$se_u) && (v[1] - 1.96*s$se_u > 0) && (v[1] > EDGE_DETECT*tot))
  if (!is.null(nl)) {
    D <- max(0, 2*(ff$ll - nl$ll))
    o$p_lrt <- if (D <= 1e-10) 1 else 0.5*pchisq(D, 1, lower.tail=FALSE)
    o$detect_lrt <- o$p_lrt < ALPHA1
  }
  o$uninformative <- is.na(o$ci_width) || (o$ci_width > UNINF_WIDTH)
  o$y9 <- (!o$ok) || o$edge_u || o$uninformative
  o
}

## ---------- A1 指标：加权 R2(top5)（与 gate4 逐字同口径） ----------
weighted_R2_top5 <- function(K, garden) {
  n <- nrow(K); ug <- sort(unique(garden))
  Xd <- cbind(1, model.matrix(~factor(garden, levels=ug))[,-1,drop=FALSE])
  E <- eigen(K, symmetric=TRUE); o <- order(E$values, decreasing=TRUE)
  w <- E$values[o]; V <- E$vectors[,o,drop=FALSE]
  kk <- min(5, ncol(V)); vf <- w[1:kk]/sum(w); r2 <- numeric(kk); r2a <- numeric(kk)
  G <- length(ug)
  for (k in 1:kk) {
    y <- V[,k]; b <- qr.solve(Xd, y); r <- y - Xd %*% b
    r2[k] <- 1 - var(as.vector(r))/var(y)
    r2a[k] <- 1 - (1-r2[k])*(n-1)/(n-G)
  }
  list(R2w = sum(vf*r2)/sum(vf), R2w_adj = sum(vf*r2a)/sum(vf),
       PC1_R2 = r2[1], max_R2 = max(r2), which_max = which.max(r2),
       vf = vf, r2 = r2, r2adj = r2a, n = n, G = G,
       eig_top5 = w[1:kk], trace = sum(w))
}
tier_of <- function(r2) if (r2 > 0.9) "不可分(R2>0.9)" else if (r2 > 0.7) "强混杂(0.7<R2<=0.9)" else "可分(R2<=0.7)"

## ---------- 真实 K 的经验分布（园块重采样的原料） ----------
load_real <- function() {
  BASE <- file.path(Sys.getenv("DATA_DIR", "."), "project/_analysis/15_M1M2_run_20260828/out")
  Kdf <- read.delim(file.path(BASE,"K_consensus_71.tsv"), row.names=1, check.names=FALSE)
  K71 <- as.matrix(Kdf); stopifnot(nrow(K71)==71)
  tg <- read.delim(file.path(BASE,"tree_garden71.tsv"))
  rownames(tg) <- tg$tree
  g71 <- as.character(tg[rownames(K71), "garden"])
  list(K71=K71, g71=g71, trees=rownames(K71))
}
empirical_pools <- function(R) {
  K <- R$K71; g <- R$g71; ug <- sort(unique(g))
  blocks <- lapply(ug, function(gg) K[g==gg, g==gg, drop=FALSE])
  names(blocks) <- ug
  iu <- which(upper.tri(K), arr.ind=TRUE)
  btw <- K[iu][ g[iu[,1]] != g[iu[,2]] ]
  list(ug=ug, blocks=blocks, sizes=sapply(blocks, nrow), between=btw)
}

## 园块重采样：G 个园，园内块 = 真实源园块原样，园间 = 园间经验分布 iid 抽样
make_K_gardens <- function(P, src_idx, clone_spec=NULL) {
  ms <- sapply(src_idx, function(i) nrow(P$blocks[[i]]))
  N  <- sum(ms); off <- c(0, cumsum(ms))
  K  <- matrix(0, N, N)
  gl <- integer(N)
  for (j in seq_along(src_idx)) {
    ix <- (off[j]+1):off[j+1]
    K[ix, ix] <- P$blocks[[ src_idx[j] ]]
    gl[ix] <- j
  }
  for (j in seq_along(src_idx)) for (k in seq_along(src_idx)) if (j < k) {
    ix <- (off[j]+1):off[j+1]; iy <- (off[k]+1):off[k+1]
    b <- matrix(sample(P$between, length(ix)*length(iy), replace=TRUE), length(ix), length(iy))
    K[ix, iy] <- b; K[iy, ix] <- t(b)
  }
  list(K=K, garden=gl, n=N)
}

## 追加 S 个跨园共享基因型，每个在 G_s 个园各 1 株；同一基因型拷贝间 K = r_share
add_shared_genotypes <- function(base, P, S, Gs, r_share=1.0) {
  if (S == 0 || Gs < 2) return(base)
  G <- max(base$garden); Gs <- min(Gs, G)
  n0 <- base$n; nadd <- S*Gs; N <- n0 + nadd
  K <- matrix(0, N, N); K[1:n0, 1:n0] <- base$K
  gl <- c(base$garden, integer(nadd))
  # 新增株与所有既有株：园间经验分布（外来种质）
  b <- matrix(sample(P$between, n0*nadd, replace=TRUE), n0, nadd)
  K[1:n0, (n0+1):N] <- b; K[(n0+1):N, 1:n0] <- t(b)
  # 新增株彼此：默认园间经验分布
  bb <- matrix(sample(P$between, nadd*nadd, replace=TRUE), nadd, nadd)
  bb[lower.tri(bb)] <- t(bb)[lower.tri(bb)]
  K[(n0+1):N, (n0+1):N] <- bb
  dmean <- mean(diag(base$K))
  idx <- n0
  for (s in 1:S) {
    gs <- sample(seq_len(G), Gs)          # 该基因型落在哪 Gs 个园
    ids <- idx + seq_len(Gs); idx <- idx + Gs
    gl[ids] <- gs
    K[ids, ids] <- r_share * dmean        # 同一基因型的拷贝之间
    diag(K)[ids] <- dmean
  }
  diag(K)[(n0+1):N] <- dmean
  list(K=K, garden=gl, n=N)
}

## 最近 PSD 投影 + diag 均值重标准化；返回相对 Frobenius 变化量
psd_fix <- function(K) {
  K <- (K + t(K))/2
  E <- eigen(K, symmetric=TRUE)
  neg <- E$values < 0
  if (any(neg)) {
    Kp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
    dF <- sqrt(sum((Kp-K)^2))/sqrt(sum(K^2)); K <- (Kp+t(Kp))/2
  } else dF <- 0
  K <- K/mean(diag(K))
  K <- K + diag(nrow(K))*1e-6
  list(K=K, psd_rel_frob=dF)
}

## ================================================================
## 生成器 v2（2026-09-04 补）：v1「园块 + 园间 iid 抽样」在自身 PSD 门下失败
## （相对 Frobenius 变化 0.22–0.51 ≫ 冻结阈 0.05），故按 PREREG §4.1 的 PSD 门判为不可用并替换。
## v2 = 真实 K 的**结构分解重组**，PSD 由构造保证（只在 pool 级小矩阵上做投影）：
##   K = Z_pool · Mfull · Z_pool'  +  blockdiag(R_gg)  +  diag(resid)
##   其中  mu_g   = 真实园 g 的园内 off-diag 均值
##         R_gg   = 真实园块 K_gg − mu_g·J     （园内残差结构，逐园 PSD 投影）
##         M[g,h] = 真实园 g,h 之间 off-diag 均值（g=h 时为 mu_g）
##   —— 三样原料全部是真实 K 的经验量，无任何理想化随机矩阵。
## ================================================================
decompose_real <- function(R) {
  K <- R$K71; g <- R$g71; ug <- sort(unique(g))
  G <- length(ug); mu <- numeric(G); Rb <- vector("list", G); psd_R <- numeric(G)
  for (i in seq_len(G)) {
    B <- K[g==ug[i], g==ug[i], drop=FALSE]; m <- nrow(B)
    mu[i] <- mean(B[upper.tri(B)])
    Rr <- B - mu[i]
    E <- eigen(Rr, symmetric=TRUE)
    if (any(E$values < 0)) {
      Rp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
      psd_R[i] <- sqrt(sum((Rp-Rr)^2))/sqrt(sum(Rr^2)); Rr <- (Rp+t(Rp))/2
    }
    Rb[[i]] <- Rr
  }
  M <- matrix(0, G, G); diag(M) <- mu
  for (i in 1:(G-1)) for (j in (i+1):G) {
    v <- mean(K[g==ug[i], g==ug[j]]); M[i,j] <- v; M[j,i] <- v
  }
  list(ug=ug, G=G, sizes=as.integer(table(g)[ug]), mu=mu, Rblocks=Rb, M=M,
       psd_R_relfrob=psd_R, between_means=M[upper.tri(M)],
       diag_mean=mean(diag(K)), between_all=K[upper.tri(K)][ outer(g,g,"!=")[upper.tri(K)] ])
}
psd_project <- function(M) {
  M <- (M+t(M))/2; E <- eigen(M, symmetric=TRUE)
  if (all(E$values >= -1e-12)) return(list(M=M, rel=0))
  Mp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
  list(M=(Mp+t(Mp))/2, rel=sqrt(sum((Mp-M)^2))/sqrt(sum(M^2)))
}
## 组装：G 个园（源园 src_idx）+ S 个跨园共享基因型（每个落 Gs 个园）
build_design_K <- function(DC, src_idx, S=0, Gs=0, r_share=1.0, garden_sizes=NULL) {
  G <- length(src_idx)
  ms <- if (is.null(garden_sizes)) DC$sizes[src_idx] else garden_sizes
  if (S>0) Gs <- min(Gs, G) else Gs <- 0
  nloc <- sum(ms); nsh <- S*max(Gs,0); N <- nloc + nsh
  ## pool 级矩阵：前 G 个是园，后 S 个是共享基因型
  P <- G + S
  Mf <- matrix(0, P, P)
  Mf[1:G,1:G] <- DC$M[src_idx, src_idx]
  if (G > 1) {  # 重复源园之间无真实配对值 → 从真实 15 个园间均值中抽
    for (i in 1:(G-1)) for (j in (i+1):G) if (src_idx[i]==src_idx[j]) {
      v <- sample(DC$between_means,1); Mf[i,j] <- v; Mf[j,i] <- v } }
  if (S > 0) {
    bmean <- mean(DC$between_means)
    Mf[1:G,(G+1):P] <- bmean; Mf[(G+1):P,1:G] <- bmean
    Mf[(G+1):P,(G+1):P] <- bmean
    diag(Mf)[(G+1):P] <- if (r_share >= 1) DC$diag_mean else r_share*DC$diag_mean
  }
  pj <- psd_project(Mf); Mf <- pj$M
  ## pool 指派 + 园标签
  pool <- integer(N); gard <- integer(N); off <- c(0, cumsum(ms))
  for (j in seq_len(G)) { ix <- (off[j]+1):off[j+1]; pool[ix] <- j; gard[ix] <- j }
  if (S > 0) { idx <- nloc
    for (s in 1:S) { gs <- sample(seq_len(G), Gs); ids <- idx + seq_len(Gs); idx <- idx + Gs
      pool[ids] <- G + s; gard[ids] <- gs } }
  Zp <- matrix(0, N, P); Zp[cbind(1:N, pool)] <- 1
  K <- Zp %*% Mf %*% t(Zp)
  ## 园内残差块（本地树）
  for (j in seq_len(G)) { ix <- (off[j]+1):off[j+1]
    Rr <- DC$Rblocks[[ src_idx[j] ]]
    if (nrow(Rr) != length(ix)) {   # 园规模被指定为异于源园时，按需重采样源园树（PSD 保持）
      pick <- sample(seq_len(nrow(Rr)), length(ix), replace = length(ix) > nrow(Rr))
      Rr <- Rr[pick, pick, drop=FALSE] }
    K[ix,ix] <- K[ix,ix] + Rr }
  ## 共享基因型的个体残差（半同胞臂才有；克隆臂为 0）
  if (S > 0 && r_share < 1) {
    ids <- (nloc+1):N; diag(K)[ids] <- diag(K)[ids] + (DC$diag_mean - r_share*DC$diag_mean) }
  K <- (K+t(K))/2
  E <- eigen(K, symmetric=TRUE)
  relF <- 0
  if (any(E$values < -1e-10)) { Kp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
    relF <- sqrt(sum((Kp-K)^2))/sqrt(sum(K^2)); K <- (Kp+t(Kp))/2 }
  list(K=K, garden=gard, pool=pool, n=N, n_local=nloc, n_shared=nsh,
       psd_rel_frob=max(relF, pj$rel), psd_pool_rel=pj$rel)
}

## 全谱（不截断 top5）的同式加权 R²： R2_all = tr(P_G K)/tr(K)，P_G = 园哑变量列空间投影
## 这是 A1 公式在 k=1..n 上的直接推广（Σ f_k R²_k = tr(P_G K)/tr(K)），非新造指标。
R2_all_and_resid <- function(K, garden) {
  n <- nrow(K); ug <- sort(unique(garden))
  X <- cbind(1, model.matrix(~factor(garden, levels=ug))[,-1,drop=FALSE])
  Q <- qr.Q(qr(X)); PG <- Q %*% t(Q)
  r2all <- sum(diag(PG %*% K))/sum(diag(K))
  list(R2_all=r2all, rho_resid=1-r2all, df_garden=length(ug), n=n)
}

## seed 派生（2026-09-04 补）：SEED0*1000 超过 .Machine$integer.max，set.seed 直接报错，
## 在 mclapply 里表现为「所有核在用户代码里出错」而外层只看到 $ 运算符无效——属静默失败，已修。
SEEDBASE <- 20260904L
mkseed <- function(k) as.integer((SEEDBASE + as.numeric(k)*7919) %% 2147483647)

## Q2 生成器（锚定真实 K71，S=0 时**逐位还原真实 K**，故校准平凡通过）：
##   局部 71 树块 = 真实 K71 原样；共享基因型与局部树的亲缘 = b_cross（默认真实园间均值）；
##   同一基因型的跨园拷贝之间 = r_share*diag_mean（克隆 r=1 / 同母半同胞 r=0.25），
##   不同共享基因型之间 = b_cross。
augment_real_with_shared <- function(R, DC, S, Gs, r_share=1.0, b_cross=NULL, seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  K71 <- R$K71; g <- as.integer(factor(R$g71, levels=DC$ug)); n0 <- nrow(K71); G <- DC$G
  if (is.null(b_cross)) b_cross <- mean(DC$between_means)
  if (S == 0) return(list(K=K71, garden=g, n=n0, n_shared=0, psd_rel_frob=0))
  Gs <- min(Gs, G); nsh <- S*Gs; N <- n0 + nsh
  d <- mean(diag(K71))
  K <- matrix(b_cross, N, N); K[1:n0,1:n0] <- K71
  gard <- c(g, integer(nsh)); geno <- c(rep(0L,n0), integer(nsh))
  idx <- n0
  for (s in 1:S) { gsel <- sample(seq_len(G), Gs); ids <- idx + seq_len(Gs); idx <- idx + Gs
    gard[ids] <- gsel; geno[ids] <- s }
  for (s in 1:S) { ids <- which(geno==s); K[ids,ids] <- r_share*d }
  diag(K)[(n0+1):N] <- d
  K <- (K+t(K))/2
  E <- eigen(K, symmetric=TRUE); relF <- 0
  if (any(E$values < -1e-10)) { Kp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
    relF <- sqrt(sum((Kp-K)^2))/sqrt(sum(K^2)); K <- (Kp+t(Kp))/2 }
  list(K=K, garden=gard, geno=geno, n=N, n_shared=nsh, psd_rel_frob=relF)
}

## Q3 可伸缩设计族（园数/每园树数/共享基因型 全部可变；PSD 由构造保证）
##   园级：真实 M[src,src]（真实园间/园内均值矩阵）；园内：可交换，方差 = diag_mean − mu_g
##   共享基因型：自成一池，与其余池的亲缘 = b_cross；同一基因型跨园拷贝间 = r_share*diag_mean
##   校准：m 取真实园规模、S=0 时与真实 K 的 R2w / 功效对比，误差写入产物。
build_scalable_K <- function(DC, src, m_per_garden, S=0, Gs=0, r_share=1.0, b_cross=0, seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  G <- length(src); ms <- if (length(m_per_garden)==1) rep(m_per_garden,G) else m_per_garden
  nloc <- sum(ms); Gs <- if (S>0) min(Gs,G) else 0; nsh <- S*Gs; N <- nloc+nsh
  P <- G + S
  Mf <- matrix(b_cross, P, P); Mf[1:G,1:G] <- DC$M[src,src]
  if (S>0) diag(Mf)[(G+1):P] <- r_share*DC$diag_mean
  pj <- psd_project(Mf); Mf <- pj$M
  pool <- integer(N); gard <- integer(N); geno <- integer(N); off <- c(0,cumsum(ms))
  for (j in 1:G) { ix <- (off[j]+1):off[j+1]; pool[ix] <- j; gard[ix] <- j }
  if (S>0) { idx <- nloc
    for (s in 1:S) { gsel <- sample(1:G, Gs); ids <- idx+seq_len(Gs); idx <- idx+Gs
      pool[ids] <- G+s; gard[ids] <- gsel; geno[ids] <- s } }
  Zp <- matrix(0,N,P); Zp[cbind(1:N,pool)] <- 1
  K <- Zp %*% Mf %*% t(Zp)
  for (j in 1:G) { ix <- (off[j]+1):off[j+1]
    diag(K)[ix] <- diag(K)[ix] + max(DC$diag_mean - DC$mu[src[j]], 1e-8) }
  if (nsh > 0) diag(K)[(nloc+1):N] <- DC$diag_mean
  K <- (K+t(K))/2
  E <- eigen(K, symmetric=TRUE); relF <- 0
  if (any(E$values < -1e-10)) { Kp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
    relF <- sqrt(sum((Kp-K)^2))/sqrt(sum(K^2)); K <- (Kp+t(Kp))/2 }
  list(K=K, garden=gard, geno=geno, n=N, n_local=nloc, n_shared=nsh,
       psd_rel_frob=max(relF, pj$rel))
}

## Q3 精确可伸缩族（**r=1 时逐位还原真实 K71**，故校准平凡精确）：
##   把真实 71 树复制成 r 个「层」。同层内协方差 = 真实 K71（全部真实结构：园内 + 跨园残差）；
##   不同层之间只保留园级协方差 M[g,h]（不同层的树是同园不同个体）。
##   K = I_r ⊗ (K71 − Z M Z')  +  J_r ⊗ (Z M Z')  —— 两项皆 PSD ⇒ 整体 PSD。
##   可再叠加 S 个跨园共享基因型（自成池，与其余池亲缘 b_cross，默认 0 ⇒ 严格 PSD）。
build_layered_K <- function(R, DC, r=1, S=0, Gs=0, r_share=1.0, b_cross=0, seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  K71 <- R$K71; n1 <- nrow(K71); g1 <- as.integer(factor(R$g71, levels=DC$ug)); G <- DC$G
  Zg <- matrix(0,n1,G); Zg[cbind(1:n1,g1)] <- 1
  Kpool <- Zg %*% DC$M %*% t(Zg); Kres <- K71 - Kpool
  pr <- psd_project(Kres); Kres <- pr$M; pp <- psd_project(Kpool); Kpool <- pp$M
  nloc <- n1*r
  K <- kronecker(diag(r), Kres) + kronecker(matrix(1,r,r), Kpool)
  gard <- rep(g1, times=r); geno <- rep(0L, nloc)
  if (S > 0) {
    Gs <- min(Gs, G); nsh <- S*Gs; N <- nloc + nsh; d <- mean(diag(K71))
    K2 <- matrix(b_cross, N, N); K2[1:nloc,1:nloc] <- K; K <- K2
    gard <- c(gard, integer(nsh)); geno <- c(geno, integer(nsh)); idx <- nloc
    for (s in 1:S) { gsel <- sample(1:G, Gs); ids <- idx+seq_len(Gs); idx <- idx+Gs
      gard[ids] <- gsel; geno[ids] <- s }
    for (s in 1:S) { ids <- which(geno==s); K[ids,ids] <- r_share*d }
    diag(K)[(nloc+1):N] <- d
  }
  K <- (K+t(K))/2
  E <- eigen(K, symmetric=TRUE); relF <- 0
  if (any(E$values < -1e-10)) { Kp <- E$vectors %*% diag(pmax(E$values,0)) %*% t(E$vectors)
    relF <- sqrt(sum((Kp-K)^2))/sqrt(sum(K^2)); K <- (Kp+t(Kp))/2 }
  list(K=K, garden=gard, geno=geno, n=nrow(K), n_local=nloc, n_shared=nrow(K)-nloc,
       psd_rel_frob=max(relF, pr$rel, pp$rel), psd_res=pr$rel, psd_pool=pp$rel)
}
