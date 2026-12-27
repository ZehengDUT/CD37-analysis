# Reconstructed five-gene ANN. Run from the repository root with Rscript.
# Optional argument: directory containing the two processed expression matrices.
source(file.path("R", "common.R"))
require_packages(c("neuralnet", "pROC"))
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else project_path("data", "processed")
dest <- project_path("results", "ann")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
write_result <- function(x, name) write_table(x, file.path(dest, paste0(name, ".tsv")))

genes <- read_gene_list(project_path("config", "final_core_genes.txt"))
stopifnot(identical(genes, c("ANPEP", "CD37", "ARL4C", "EGR2", "ADAM8")))
train <- read_expression(file.path(input, "aaa_expression.tsv"))
test <- read_expression(file.path(input, "aaa_validation.tsv"))
y <- as.integer(sample_groups(train) == "Disease")
yt <- as.integer(sample_groups(test) == "Disease")
ids <- sub("_(con|treat)$", "", colnames(test))
stopifnot(length(y) == 24L, sum(y) == 14L, length(yt) == 22L,
          !anyDuplicated(ids), !any(ids %in% sub("_(con|treat)$", "", colnames(train))),
          setequal(ids[yt == 1], paste0("GSM", 1150689:1150702)),
          setequal(ids[yt == 0], paste0("GSM", 1150703:1150710)))
a <- t(train[genes, , drop = FALSE])
b <- t(test[genes, , drop = FALSE])
# The five discovery effects are positive. No validation label sets direction.
stopifnot(all(colMeans(a[y == 1, ]) > colMeans(a[y == 0, ])))
medians <- function(x) apply(x, 2, median)
binary <- function(x, cut) as.data.frame(1L * sweep(x, 2, cut, ">"))
fit <- function(x, y, seed) {
  set.seed(seed)
  x$Disease <- y
  nn <- neuralnet::neuralnet(reformulate(genes, response = "Disease"),
    data = x, hidden = 5, linear.output = FALSE, act.fct = "logistic", stepmax = 1e6)
  if (is.null(nn$weights)) stop("No convergence for seed ", seed)
  nn
}
score <- function(model, x) {
  p <- as.vector(neuralnet::compute(model, x[, genes, drop = FALSE])$net.result)
  stopifnot(length(p) == nrow(x), all(is.finite(p)))
  p
}
roc_object <- function(y, p) pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
auc <- function(y, p) as.numeric(pROC::auc(roc_object(y, p)))
metrics <- function(name, y, p) {
  ci <- as.numeric(pROC::ci.auc(roc_object(y, p), method = "delong"))
  dif <- outer(p[y == 1], p[y == 0], "-")
  stopifnot(abs(mean((dif > 0) + .5 * (dif == 0)) - ci[2]) < 1e-10)
  data.frame(cohort = name, n = length(y), cases = sum(y), AUC = ci[2],
    lower95 = ci[1], upper95 = ci[3], concordant = sum(dif > 0),
    tied = sum(dif == 0), discordant = sum(dif < 0),
    accuracy = mean((p >= .5) == y), sensitivity = mean(p[y == 1] >= .5),
    specificity = mean(p[y == 0] < .5))
}
predictions <- function(id, y, p) {
  data.frame(sample = id, actual = y, probability = p, predicted = as.integer(p >= .5))
}

# The published scoring scheme uses the unlabelled distribution of each cohort.
seed <- 20261221L
x <- binary(a, medians(a))
xt <- binary(b, medians(b))
model <- fit(x, y, seed)
p <- score(model, x)
pt <- score(model, xt)
main <- rbind(metrics("aaa_training", y, p), metrics("gse47472_validation", yt, pt))
write_result(main, "metrics")
write_result(predictions(rownames(a), y, p), "aaa_training_predictions")
write_result(predictions(colnames(test), yt, pt), "gse47472_validation_predictions")
write.csv(data.frame(GSM = ids, actual = yt, xt, score = pt, predicted = as.integer(pt >= .5)),
          file.path(dest, "GSE47472_predictions.csv"), row.names = FALSE)
write_result(data.frame(gene = genes, discovery = medians(a), external = medians(b)), "cutoffs")
w <- model$weights[[1]]
write_result(data.frame(term = c("intercept", genes), w[[1]]), "weights_hidden")
write_result(data.frame(term = c("intercept", paste0("H", 1:5)), weight = w[[2]][, 1]), "weights_output")
saveRDS(model, file.path(dest, "model.rds"))
# Independent forward pass on the external cases and controls.
h <- plogis(cbind(1, as.matrix(xt)) %*% w[[1]])
check <- as.vector(plogis(cbind(1, h) %*% w[[2]]))
stopifnot(max(abs(check - pt)) < 1e-10)

# Sensitivity to initialization. No external result is used to select the fit.
starts <- do.call(rbind, lapply(1:30, function(i) {
  m <- fit(x, y, i)
  data.frame(seed = i, apparent = auc(y, score(m, x)), external = auc(yt, score(m, xt)))
}))
write_result(starts, "initialization_check")

# Conditional on upstream preprocessing and the original fixed gene panel.
loo <- vapply(seq_along(y), function(i) {
  cut <- medians(a[-i, , drop = FALSE])
  m <- fit(binary(a[-i, , drop = FALSE], cut), y[-i], seed)
  score(m, binary(a[i, , drop = FALSE], cut))
}, numeric(1))
write_result(predictions(rownames(a), y, loo), "conditional_loo_predictions")

# Post hoc within-sample ranks with thresholds learned in discovery only.
common <- intersect(rownames(train), rownames(test))
rank_panel <- function(m) {
  t(apply(m[common, , drop = FALSE], 2, function(v)
    rank(v, ties.method = "average")[genes] / length(v)))
}
ra <- rank_panel(train)
rb <- rank_panel(test)
xr <- binary(ra, medians(ra))
xrt <- binary(rb, medians(ra))
pr <- score(fit(xr, y, seed), xrt)
write_result(predictions(colnames(test), yt, pr), "rank_sensitivity_predictions")
write_result(data.frame(gene = genes, discovery_rank_median = medians(ra),
                        common_genes = length(common)), "rank_cutoffs")
write_result(data.frame(analysis = c("conditional_loo", "external_rank"),
                        AUC = c(auc(y, loo), auc(yt, pr))), "sensitivity")
capture.output(sessionInfo(), file = file.path(dest, "session.txt"))
print(main)
