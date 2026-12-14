# Optional independent check using the survival package and the cached CSVs.
library(survival)
d <- subset(read.csv("data/rotterdam.csv"), nodes > 0)
v <- read.csv("data/gbsg.csv")
use_r <- with(d, recur == 1 | (death == 1 & rtime < dtime))
d$days <- with(d, ifelse(use_r, rtime, dtime))
d$event <- with(d, ifelse(use_r, recur, death))
v$size <- cut(v$size, c(0, 20, 50, Inf), labels = c("<=20", "20-50", ">50"))
features <- function(x) {
  transform(x, age_decade = (age - 50)/10, age_squared = ((age - 50)/10)^2,
            log2_nodes = log2(nodes), size_mid = as.integer(size == "20-50"),
            size_large = as.integer(size == ">50"),
            log2_er = log2(er + 1), log2_pgr = log2(pgr + 1))
}
d <- features(d)
v <- features(v)
clinical <- coxph(Surv(days, event) ~ age_decade + age_squared + log2_nodes +
                    size_mid + size_large, data = d, ties = "efron")
extended <- update(clinical, . ~ . + log2_er + log2_pgr)
expected <- read.csv("results/coefficients.csv")
for (name in c("Clinical", "Receptors")) {
  fit <- if (name == "Clinical") clinical else extended
  ref <- subset(expected, model == name)
  delta <- max(abs(coef(fit) - ref$coef[match(names(coef(fit)), ref$covariate)]))
  stopifnot(delta < 0.0001)
  score <- predict(fit, newdata = v, type = "lp")
  print(concordance(Surv(rfstime, status) ~ score, data = v, reverse = TRUE))
}
km <- survfit(Surv(rfstime, status) ~ 1, data = v)
stopifnot(abs(1 - summary(km, times = 1095)$surv - 0.35738) < 0.00001)
