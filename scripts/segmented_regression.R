# Segmented (piecewise log-linear) regression of GBD 2021 age-standardised rates, 1990-2021
# Replaces NCI Joinpoint (protocol amendment 1, 9 Dec 2026).
# Method: Muggeo VMR, Stat Med 2003;22:3055-71; R package segmented (Muggeo, R News 2008;8:20-25).
# R 4.5.3, segmented 2.2.2.
#   - ln(ASR) ~ year, weighted by 1/var(ln ASR), var(ln ASR) ~ (SE/ASR)^2, SE = (upper - lower)/(2*1.96)
#   - 0 to 5 breakpoints, model chosen by lowest BIC
#   - each segment must contain >= 3 observed years; fits that break this are discarded
#   - APC per segment (slope(..., APC = TRUE)); AAPC 1990-2021 with 95% CI (aapc(..., exp.it = TRUE))
#   - DALYs dropped (identical to YLDs for oral conditions): 136 series
library(segmented)

f <- "05_segmented/input_ASR_bothsexes.csv"
d <- read.csv(f)
d <- d[d$measure != "DALYs", ]
d$w  <- 1 / (d$se / d$asr)^2
d$ly <- log(d$asr)
key <- unique(d[, c("measure", "cause", "location")])

fit_series <- function(s, Kmax = 5, min_obs = 2) {
  olm <- lm(ly ~ year, data = s, weights = w)
  best <- list(K = 0, fit = olm, bic = BIC(olm))
  for (K in 1:Kmax) {
    set.seed(2021)
    sg <- tryCatch(suppressWarnings(segmented(olm, seg.Z = ~year, npsi = K,
                                              control = seg.control(n.boot = 20))),
                   error = function(e) NULL)
    if (is.null(sg) || !inherits(sg, "segmented") || nrow(sg$psi) != K) next
    psi <- sort(sg$psi[, "Est."]); cuts <- c(-Inf, psi, Inf)
    nseg <- sapply(1:(K + 1), function(i) sum(s$year > cuts[i] & s$year <= cuts[i + 1]))
    if (any(nseg < min_obs + 1)) next
    b <- BIC(sg); if (b < best$bic) best <- list(K = K, fit = sg, bic = b)
  }
  best
}

seg_rows <- list(); aapc_rows <- list()
for (i in seq_len(nrow(key))) {
  k <- key[i, ]
  s <- d[d$measure == k$measure & d$cause == k$cause & d$location == k$location, ]
  s <- s[order(s$year), ]; r <- fit_series(s)
  if (r$K == 0) {
    ci <- confint(r$fit)["year", ]; b <- coef(r$fit)["year"]
    apc <- 100 * (exp(c(b, ci)) - 1); psi <- numeric(0)
    seg <- data.frame(segment = 1, start = 1990, end = 2021, APC = apc[1], lo = apc[2], hi = apc[3])
    aa <- apc
  } else {
    psi <- sort(r$fit$psi[, "Est."]); sl <- slope(r$fit, APC = TRUE)$year
    seg <- data.frame(segment = 1:(r$K + 1), start = c(1990, psi), end = c(psi, 2021),
                      APC = sl[, 1], lo = sl[, 2], hi = sl[, 3])
    aa <- 100 * aapc(r$fit, exp.it = TRUE)[1:3]
  }
  seg_rows[[i]] <- cbind(k, seg, row.names = NULL)
  aapc_rows[[i]] <- data.frame(k, K = r$K, row.names = NULL,
                               joinpoints = if (length(psi)) paste(round(psi, 1), collapse = ", ") else "none",
                               AAPC = aa[1], AAPC_lo = aa[2], AAPC_hi = aa[3], BIC = r$bic)
}
S <- do.call(rbind, seg_rows); A <- do.call(rbind, aapc_rows)
A$trend <- ifelse(A$AAPC_lo > 0, "increasing", ifelse(A$AAPC_hi < 0, "decreasing", "stable"))

write.csv(S, "04_outputs/T_APC_segments.csv", row.names = FALSE)
write.csv(A, "04_outputs/T_AAPC_fullperiod.csv", row.names = FALSE)
