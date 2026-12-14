## ---------------------------------------------------------------
## Who Publishes, and How Much?  Zero-inflated and hurdle models
## for publication counts of biochemistry PhD students
## Reproducible analysis script (R)
## ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(pscl)     # bioChemists data, zeroinfl(), hurdle()
  library(MASS)     # glm.nb()
  library(ggplot2)
})
set.seed(2026)
dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)

data("bioChemists", package = "pscl")
d <- bioChemists
n <- nrow(d)
f <- art ~ fem + mar + kid5 + phd + ment

## ---------------------------------------------------------------
## 1. Exploratory analysis
## ---------------------------------------------------------------
cat("\n==== EXPLORATORY ====\n")
cat("n =", n, "\n")
cat("mean(art) =", mean(d$art), " var(art) =", var(d$art), "\n")
cat("zeros:", sum(d$art == 0), sprintf("(%.1f%%)", 100 * mean(d$art == 0)), "\n")
cat("max(art) =", max(d$art), "\n")
print(table(d$art))
print(summary(d))

# Table 1: descriptive statistics
num <- c("art", "kid5", "phd", "ment")
lab_num <- c(art = "Articles (art)", kid5 = "Children under 6 (kid5)",
             phd = "Prestige of PhD program (phd)", ment = "Mentor's articles (ment)")
rows <- sapply(num, function(v) {
  x <- d[[v]]
  sprintf("%s & %.2f & %.2f & %.2f & %.2f \\\\", lab_num[v],
          mean(x), sd(x), min(x), max(x))
})
cat_rows <- c(
  sprintf("Women (fem) & \\multicolumn{4}{c}{%.1f\\%%} \\\\", 100 * mean(d$fem == "Women")),
  sprintf("Married (mar) & \\multicolumn{4}{c}{%.1f\\%%} \\\\", 100 * mean(d$mar == "Married")))
writeLines(c("\\begin{tabular}{lrrrr}", "\\hline",
             "Variable & Mean & SD & Min & Max \\\\ \\hline",
             rows, "\\hline", cat_rows, "\\hline", "\\end{tabular}"),
           "tables/tab_descriptive.tex")

# Mean of art by groups (for the text)
cat("\nMean art by gender:\n");  print(tapply(d$art, d$fem, mean))
cat("Zero prop by gender:\n");  print(tapply(d$art == 0, d$fem, mean))
cat("Mean art by marital:\n");  print(tapply(d$art, d$mar, mean))
cat("Mean art by kid5:\n");     print(tapply(d$art, d$kid5, mean))
cat("Zero prop by kid5:\n");    print(tapply(d$art == 0, d$kid5, mean))
cat("Cor(art, ment) =", cor(d$art, d$ment), "  Cor(art, phd) =", cor(d$art, d$phd), "\n")
d$ment_bin <- cut(d$ment, breaks = c(-1, 2, 5, 10, 20, 100),
                  labels = c("0-2", "3-5", "6-10", "11-20", ">20"))
cat("By mentor bin (n, mean art, prop zero):\n")
print(data.frame(n = as.vector(table(d$ment_bin)),
                 mean_art = as.vector(tapply(d$art, d$ment_bin, mean)),
                 prop_zero = as.vector(tapply(d$art == 0, d$ment_bin, mean)),
                 row.names = levels(d$ment_bin)))

# Figure 1: distribution of art with Poisson reference
fr <- data.frame(k = 0:max(d$art))
fr$obs <- as.vector(table(factor(d$art, levels = fr$k)))
fr$pois <- n * dpois(fr$k, mean(d$art))
p1 <- ggplot(fr, aes(k)) +
  geom_col(aes(y = obs), fill = "grey70", colour = "grey30") +
  geom_line(aes(y = pois, linetype = "Poisson, same mean"), linewidth = 0.8) +
  geom_point(aes(y = pois), size = 1.5) +
  scale_linetype_manual(values = "solid", name = NULL) +
  labs(x = "Number of articles", y = "Number of students") +
  theme_bw(base_size = 11) + theme(legend.position = c(0.75, 0.8))
ggsave("figures/fig_distribution.pdf", p1, width = 6, height = 3.4)

# Figure 2: mean art and proportion of zeros by mentor productivity
g <- data.frame(bin = levels(d$ment_bin),
                mean_art = as.vector(tapply(d$art, d$ment_bin, mean)),
                prop_zero = as.vector(tapply(d$art == 0, d$ment_bin, mean)))
g2 <- rbind(data.frame(bin = g$bin, v = g$mean_art, m = "Mean number of articles"),
            data.frame(bin = g$bin, v = g$prop_zero, m = "Proportion with zero articles"))
g2$bin <- factor(g2$bin, levels = levels(d$ment_bin))
p2 <- ggplot(g2, aes(bin, v)) + geom_col(fill = "grey70", colour = "grey30") +
  facet_wrap(~m, scales = "free_y") +
  labs(x = "Mentor's articles (binned)", y = NULL) + theme_bw(base_size = 11)
ggsave("figures/fig_mentor.pdf", p2, width = 6.5, height = 3)

## ---------------------------------------------------------------
## 2. Models
## ---------------------------------------------------------------
cat("\n==== MODELS ====\n")
m_lm    <- lm(f, data = d)
m_lmlog <- lm(update(f, log(art + 1) ~ .), data = d)
m_pois  <- glm(f, family = poisson, data = d)
m_nb    <- glm.nb(f, data = d)
m_zip   <- zeroinfl(f, data = d, dist = "poisson")
m_zinb  <- zeroinfl(f, data = d, dist = "negbin")
m_hp    <- hurdle(f, data = d, dist = "poisson")
m_hnb   <- hurdle(f, data = d, dist = "negbin")

cat("\n-- Linear regression --\n"); print(summary(m_lm))
cat("share of negative fitted values (lm):", mean(fitted(m_lm) < 0), "\n")
cat("min fitted (lm):", min(fitted(m_lm)), "\n")
cat("R2 lm:", summary(m_lm)$r.squared, " R2 log:", summary(m_lmlog)$r.squared, "\n")
cat("Shapiro on lm residuals: p =", shapiro.test(resid(m_lm))$p.value, "\n")

cat("\n-- Poisson --\n"); print(summary(m_pois))
disp <- sum(residuals(m_pois, "pearson")^2) / df.residual(m_pois)
cat("Pearson dispersion (Poisson):", disp, "\n")
cat("\n-- NB --\n"); print(summary(m_nb))
lrt <- 2 * (as.numeric(logLik(m_nb)) - as.numeric(logLik(m_pois)))
cat("LRT Poisson vs NB: stat =", lrt, " p (boundary) =", 0.5 * pchisq(lrt, 1, lower.tail = FALSE), "\n")
cat("\n-- ZIP --\n");  print(summary(m_zip))
cat("\n-- ZINB --\n"); print(summary(m_zinb))
cat("\n-- Hurdle Poisson --\n"); print(summary(m_hp))
cat("\n-- Hurdle NB --\n");      print(summary(m_hnb))

cat("\n-- Vuong tests (pscl) --\n")
print(vuong(m_nb, m_zinb)); print(vuong(m_nb, m_hnb)); print(vuong(m_zinb, m_hnb))

## ---------------------------------------------------------------
## 3. Model comparison: IC, expected zeros, observed vs fitted counts
## ---------------------------------------------------------------
K <- 19
pmf <- function(m, newdata = NULL, K = 19) {
  at <- 0:K
  if (inherits(m, "negbin")) {
    mu <- if (is.null(newdata)) predict(m, type = "response") else predict(m, newdata, type = "response")
    outer(mu, at, function(mu, y) dnbinom(y, size = m$theta, mu = mu))
  } else if (inherits(m, "glm")) {
    mu <- if (is.null(newdata)) predict(m, type = "response") else predict(m, newdata, type = "response")
    outer(mu, at, function(mu, y) dpois(y, mu))
  } else {
    if (is.null(newdata)) predict(m, type = "prob", at = at)
    else predict(m, newdata, type = "prob", at = at)
  }
}
models <- list("Poisson" = m_pois, "Negative binomial" = m_nb,
               "ZIP" = m_zip, "ZINB" = m_zinb,
               "Hurdle Poisson" = m_hp, "Hurdle NB" = m_hnb)
P <- lapply(models, pmf)
comp <- data.frame(
  Model = names(models),
  logLik = sapply(models, function(m) as.numeric(logLik(m))),
  k = sapply(models, function(m) attr(logLik(m), "df")),
  AIC = sapply(models, AIC), BIC = sapply(models, BIC),
  zeros = sapply(P, function(p) sum(p[, 1])),
  row.names = NULL)
cat("\n-- Model comparison (observed zeros =", sum(d$art == 0), ") --\n")
print(comp, digits = 6)

# 10-fold cross-validated mean log predictive score
cat("\n-- 10-fold CV log score --\n")
folds <- sample(rep(1:10, length.out = n))
fitters <- list(
  "Poisson" = function(dt) glm(f, family = poisson, data = dt),
  "Negative binomial" = function(dt) glm.nb(f, data = dt),
  "ZIP" = function(dt) zeroinfl(f, data = dt, dist = "poisson"),
  "ZINB" = function(dt) zeroinfl(f, data = dt, dist = "negbin"),
  "Hurdle Poisson" = function(dt) hurdle(f, data = dt, dist = "poisson"),
  "Hurdle NB" = function(dt) hurdle(f, data = dt, dist = "negbin"))
cv <- sapply(names(fitters), function(nm) {
  ls <- numeric(n)
  for (k in 1:10) {
    tr <- d[folds != k, ]; te <- d[folds == k, ]
    m <- tryCatch(fitters[[nm]](tr), error = function(e) NULL)
    if (is.null(m)) { ls[folds == k] <- NA; next }
    Pk <- pmf(m, newdata = te)
    ls[folds == k] <- log(pmax(Pk[cbind(seq_len(nrow(te)), te$art + 1)], 1e-12))
  }
  mean(ls)
})
comp$cv <- cv
print(round(cv, 4))

# Table 2: model comparison
tex2 <- sprintf("%s & %.1f & %d & %.1f & %.1f & %.1f & %.3f \\\\",
                comp$Model, comp$logLik, comp$k, comp$AIC, comp$BIC, comp$zeros, -comp$cv)
writeLines(c("\\begin{tabular}{lrrrrrr}", "\\hline",
             "Model & $\\log L$ & $k$ & AIC & BIC & Expected zeros & CV log-loss \\\\ \\hline",
             tex2, "\\hline", "\\end{tabular}"), "tables/tab_comparison.tex")

# Observed vs expected frequency table
show_k <- 0:9
obs <- as.vector(table(factor(d$art, levels = 0:K)))
ex <- sapply(P, colSums)
tabfreq <- data.frame(count = c(as.character(show_k), "10+"),
                      observed = c(obs[show_k + 1], sum(obs[11:(K + 1)])))
for (nm in names(models)) tabfreq[[nm]] <- c(ex[show_k + 1, nm], n - sum(ex[show_k + 1, nm]))
cat("\n-- Observed vs expected frequencies --\n"); print(round(tabfreq[, -1], 1))
sel <- c("Poisson", "Negative binomial", "ZINB", "Hurdle NB")
writeLines(c("\\begin{tabular}{lrrrrr}", "\\hline",
             paste0("Count & Observed & ", paste(sel, collapse = " & "), " \\\\ \\hline"),
             sprintf("%s & %d & %s \\\\", tabfreq$count, tabfreq$observed,
                     apply(tabfreq[, sel], 1, function(r) paste(sprintf("%.1f", r), collapse = " & "))),
             "\\hline", "\\end{tabular}"), "tables/tab_frequencies.tex")

# Pearson chi-square-type discrepancy using counts 0..9, 10+
chi <- sapply(names(models), function(nm) {
  e <- tabfreq[[nm]]; o <- tabfreq$observed; sum((o - e)^2 / e) })
cat("\nPearson-type discrepancy (counts 0..9, 10+):\n"); print(round(chi, 1))

# Figure 3: hanging rootograms
kk <- 0:12
rg <- do.call(rbind, lapply(sel, function(nm) {
  e <- ex[kk + 1, nm]; o <- obs[kk + 1]
  data.frame(model = nm, k = kk, exp = e, obs = o,
             ymin = sqrt(e) - sqrt(o), ymax = sqrt(e))
}))
rg$model <- factor(rg$model, levels = sel)
p3 <- ggplot(rg) +
  geom_rect(aes(xmin = k - 0.4, xmax = k + 0.4, ymin = ymin, ymax = ymax),
            fill = "grey70", colour = "grey30") +
  geom_line(aes(k, sqrt(exp))) + geom_point(aes(k, sqrt(exp)), size = 1.3) +
  geom_hline(yintercept = 0, colour = "red") +
  facet_wrap(~model, ncol = 2) +
  scale_x_continuous(breaks = kk) +
  labs(x = "Number of articles", y = "sqrt(frequency)") +
  theme_bw(base_size = 10)
ggsave("figures/fig_rootograms.pdf", p3, width = 6.5, height = 4.8)

## ---------------------------------------------------------------
## 4. Randomized quantile residuals
## ---------------------------------------------------------------
rqr <- function(P, y) {
  cdf <- t(apply(P, 1, cumsum))
  hi <- cdf[cbind(seq_along(y), y + 1)]
  lo <- ifelse(y == 0, 0, cdf[cbind(seq_along(y), pmax(y, 1))])
  u <- runif(length(y), lo, hi)
  qnorm(pmin(pmax(u, 1e-10), 1 - 1e-10))
}
res <- lapply(sel, function(nm) rqr(P[[nm]], d$art)); names(res) <- sel
cat("\nRQR mean / variance by model:\n")
print(round(t(sapply(res, function(r) c(mean = mean(r), var = var(r)))), 3))
qq <- do.call(rbind, lapply(sel, function(nm) {
  r <- sort(res[[nm]]); data.frame(model = nm, theo = qnorm(ppoints(length(r))), samp = r) }))
qq$model <- factor(qq$model, levels = sel)
p4 <- ggplot(qq, aes(theo, samp)) + geom_point(size = 0.7, alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, colour = "red") +
  facet_wrap(~model, ncol = 2) +
  labs(x = "Theoretical normal quantiles", y = "Randomized quantile residuals") +
  theme_bw(base_size = 10)
ggsave("figures/fig_rqr.pdf", p4, width = 6.5, height = 4.8)

# Figure 5: linear model diagnostics (two panels, base ggplot2 only)
rs <- rstandard(m_lm)
dl <- rbind(
  data.frame(panel = "Residuals vs fitted values", x = fitted(m_lm), y = resid(m_lm)),
  data.frame(panel = "Normal Q-Q plot (standardized residuals)",
             x = qnorm(ppoints(length(rs)))[rank(rs, ties.method = "first")], y = rs))
ref <- rbind(data.frame(panel = "Residuals vs fitted values", int = 0, sl = 0),
             data.frame(panel = "Normal Q-Q plot (standardized residuals)", int = 0, sl = 1))
p5 <- ggplot(dl, aes(x, y)) + geom_point(size = 0.8, alpha = 0.5) +
  geom_abline(data = ref, aes(intercept = int, slope = sl), colour = "red") +
  facet_wrap(~panel, scales = "free") + labs(x = NULL, y = NULL) +
  theme_bw(base_size = 10)
ggsave("figures/fig_lm_diagnostics.pdf", p5, width = 6.5, height = 3)

## ---------------------------------------------------------------
## 5. Coefficient tables
## ---------------------------------------------------------------
lab <- c("(Intercept)" = "Intercept", "femWomen" = "Women",
         "marMarried" = "Married", "kid5" = "Children $<$ 6",
         "phd" = "PhD prestige", "ment" = "Mentor's articles")
fmt_p <- function(p) ifelse(p < 0.001, "$<$0.001", sprintf("%.3f", p))
getcf <- function(m, part = NULL) {
  cm <- if (is.null(part)) coef(summary(m)) else coef(summary(m))[[part]]
  cm[rownames(cm) != "Log(theta)", , drop = FALSE]
}
cf_pois <- getcf(m_pois); cf_nb <- getcf(m_nb)
cf_hz <- getcf(m_hnb, "zero"); cf_hc <- getcf(m_hnb, "count")
cf_zz <- getcf(m_zinb, "zero"); cf_zc <- getcf(m_zinb, "count")
cat("\n-- exp(coef) NB --\n"); print(round(exp(cf_nb[, 1]), 3))
cat("-- exp(coef) hurdle zero (odds ratio of crossing the hurdle) --\n"); print(round(exp(cf_hz[, 1]), 3))
cat("-- exp(coef) hurdle count --\n"); print(round(exp(cf_hc[, 1]), 3))
cat("-- exp(coef) ZINB zero (odds of structural zero) --\n"); print(round(exp(cf_zz[, 1]), 3))
cat("-- exp(coef) ZINB count --\n"); print(round(exp(cf_zc[, 1]), 3))
cat("theta NB:", m_nb$theta, " theta hurdle NB:", m_hnb$theta, " theta ZINB:", m_zinb$theta, "\n")

# Table 3: Poisson and NB
r3 <- sprintf("%s & %.3f & %.3f & %.3f & %.3f & %.3f \\\\", lab[rownames(cf_nb)],
              cf_pois[, 1], cf_pois[, 2], cf_nb[, 1], cf_nb[, 2], exp(cf_nb[, 1]))
writeLines(c("\\begin{tabular}{lrrrrr}", "\\hline",
             " & \\multicolumn{2}{c}{Poisson} & \\multicolumn{3}{c}{Negative binomial} \\\\",
             "\\cline{2-3}\\cline{4-6}",
             "Term & Estimate & SE & Estimate & SE & $\\exp(\\hat\\beta)$ \\\\ \\hline",
             r3, "\\hline", "\\end{tabular}"), "tables/tab_glm.tex")

# Table 4: hurdle NB
r4 <- sprintf("%s & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\", lab[rownames(cf_hz)],
              cf_hz[, 1], cf_hz[, 2], exp(cf_hz[, 1]), cf_hc[, 1], cf_hc[, 2], exp(cf_hc[, 1]))
writeLines(c("\\begin{tabular}{lrrrrrr}", "\\hline",
             " & \\multicolumn{3}{c}{Zero hurdle (logit, $P(Y>0)$)} & \\multicolumn{3}{c}{Truncated count (NB, $Y\\geq 1$)} \\\\",
             "\\cline{2-4}\\cline{5-7}",
             "Term & Estimate & SE & OR & Estimate & SE & RR \\\\ \\hline",
             r4, "\\hline", "\\end{tabular}"), "tables/tab_hurdle.tex")

# Table (appendix): ZINB
rz <- sprintf("%s & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\", lab[rownames(cf_zz)],
              cf_zz[, 1], cf_zz[, 2], exp(cf_zz[, 1]), cf_zc[, 1], cf_zc[, 2], exp(cf_zc[, 1]))
writeLines(c("\\begin{tabular}{lrrrrrr}", "\\hline",
             " & \\multicolumn{3}{c}{Zero inflation (logit, $P$(structural zero))} & \\multicolumn{3}{c}{Count (NB)} \\\\",
             "\\cline{2-4}\\cline{5-7}",
             "Term & Estimate & SE & OR & Estimate & SE & RR \\\\ \\hline",
             rz, "\\hline", "\\end{tabular}"), "tables/tab_zinb.tex")

## ---------------------------------------------------------------
## 6. Which part of the hurdle model does each covariate act on?
##    Likelihood-ratio test dropping each covariate from one part only
## ---------------------------------------------------------------
cat("\n==== LRT by part (Hurdle NB) ====\n")
vars <- c("fem", "mar", "kid5", "phd", "ment")
rhs <- function(v) if (length(v)) paste(v, collapse = " + ") else "1"
fit_h <- function(cnt, zro) hurdle(as.formula(paste("art ~", rhs(cnt), "|", rhs(zro))),
                                   data = d, dist = "negbin")
ll_full <- as.numeric(logLik(m_hnb))
lrt_tab <- t(sapply(vars, function(v) {
  m0 <- fit_h(vars, setdiff(vars, v)); m1 <- fit_h(setdiff(vars, v), vars)
  s0 <- 2 * (ll_full - as.numeric(logLik(m0))); s1 <- 2 * (ll_full - as.numeric(logLik(m1)))
  c(chi_zero = s0, p_zero = pchisq(s0, 1, lower.tail = FALSE),
    chi_count = s1, p_count = pchisq(s1, 1, lower.tail = FALSE))
}))
print(round(lrt_tab, 4))
vlab <- c(fem = "Gender (women)", mar = "Married", kid5 = "Children $<$ 6",
          phd = "PhD prestige", ment = "Mentor's articles")
writeLines(c("\\begin{tabular}{lrrrr}", "\\hline",
             " & \\multicolumn{2}{c}{Zero hurdle} & \\multicolumn{2}{c}{Truncated count} \\\\",
             "\\cline{2-3}\\cline{4-5}",
             "Covariate removed from & $\\chi^2_1$ & $p$ & $\\chi^2_1$ & $p$ \\\\ \\hline",
             sprintf("%s & %.2f & %s & %.2f & %s \\\\", vlab[vars],
                     lrt_tab[, 1], fmt_p(lrt_tab[, 2]), lrt_tab[, 3], fmt_p(lrt_tab[, 4])),
             "\\hline", "\\end{tabular}"), "tables/tab_lrt_parts.tex")

# Illustrative profiles from the hurdle NB model
nd <- data.frame(fem = factor(c("Men", "Women", "Men", "Women"), levels = levels(d$fem)),
                 mar = factor("Married", levels = levels(d$mar)),
                 kid5 = c(0, 0, 2, 2), phd = mean(d$phd), ment = mean(d$ment))
pp <- predict(m_hnb, nd, type = "prob", at = 0:K)
prof <- data.frame(fem = nd$fem, kid5 = nd$kid5,
                   P_pos = 1 - pp[, 1],
                   E_art = predict(m_hnb, nd, type = "response"),
                   E_art_nb = predict(m_nb, nd, type = "response"))
cat("\nIllustrative profiles (married, mean phd & ment):\n"); print(prof)
writeLines(c("\\begin{tabular}{llrrr}", "\\hline",
             "Gender & Children $<$ 6 & $P(Y>0)$ & $E(Y)$ hurdle NB & $E(Y)$ NB \\\\ \\hline",
             sprintf("%s & %d & %.3f & %.2f & %.2f \\\\", prof$fem, as.integer(prof$kid5),
                     prof$P_pos, prof$E_art, prof$E_art_nb),
             "\\hline", "\\end{tabular}"), "tables/tab_profiles.tex")

## ---------------------------------------------------------------
## 7. Additional numbers quoted in the text of the article
## ---------------------------------------------------------------
cat("\n==== NUMBERS QUOTED IN THE TEXT ====\n")
cat("variance / mean of art:", var(d$art) / mean(d$art), "\n")
cat("Poisson with the sample mean: P(Y=0) =", dpois(0, mean(d$art)),
    " expected zeros =", n * dpois(0, mean(d$art)),
    " P(Y>=6) =", ppois(5, mean(d$art), lower.tail = FALSE), "\n")
cat("NB with theta =", m_nb$theta, "and the sample mean: P(Y=0) =",
    dnbinom(0, size = m_nb$theta, mu = mean(d$art)),
    " P(Y>=6) =", pnbinom(5, size = m_nb$theta, mu = mean(d$art), lower.tail = FALSE), "\n")
cat("kid5 table:\n"); print(table(d$kid5))
cat("share with at least one child under 6:", mean(d$kid5 > 0), "\n")
cat("gender table:\n"); print(table(d$fem))
cat("marital status table:\n"); print(table(d$mar))
cat("mentor articles (median, mean, max):", median(d$ment), mean(d$ment), max(d$ment), "\n")
cat("range of PhD prestige:", range(d$phd), "\n")

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
cat("\nDONE\n")
