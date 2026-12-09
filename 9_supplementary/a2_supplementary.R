# =============================================================================
# sensitivity analyses for supplement
# Supplementary analyses for the worked example (module a, scenario a2)
# Run with the working directory at the repository root.
#
#   1. Heckman under strained assumptions: the effect of E on participation
#      is reduced from g_e = 0.6 to 0.02 (weak exclusion variable),
#      and the outcome error is made skewed (y_error = "skewed"), which breaks
#      the bivariate normal assumption (same
#      seed, genotypes and SNP effects).
#   2. IPW weights: distribution, smallest estimated participation probability,
#      effective sample size, and IPW with truncated weights.
#
# Single simulated dataset, as for all modules: these results illustrate how
# the methods behave and are not an evaluation of method performance.
#
# Targets: Heckman and naive adjusted for Z -> direct effect (truth_direct);
#          IPW and unadjusted naive -> total effect (truth).
# Bias summary: slope from regressing estimated on true effects through the
# origin for trait-acting SNPs (1 = agreement), akin to Figure 3.
#
# Output: 9_supplementary/a2_heckman_sensitivity.csv
#         9_supplementary/a2_ipw_weights.csv
#         9_supplementary/a2_ipw_truncation.csv
# =============================================================================
# directory=results_location
source("1_functions/gwas_helpers.R")
source("4_correction-individual-level/ipw.R")
source("4_correction-individual-level/heckman.R")

# simulate_a() and params_a without re-running the save step in that file
src = readLines("2_simulations/a_participation.R")
end = grep("^# ---- Generate and save", src) - 1
eval(parse(text = src[seq_len(end)]))

# Slope through the origin of estimated on true effects for trait-acting SNPs
slope_trait = function(res, truth, groups) {
  i = groups$Y_snps
  unname(coef(lm(res$beta[i] ~ 0 + truth[i])))
}

summarise_fit = function(res, truth, groups, label, target) {
  m = compare_by_group(res, truth, groups, label)
  m$target = target
  m$slope_trait = slope_trait(res, truth, groups)
  m[, c("analysis", "target", "snp_group", "slope_trait", "bias_causal",
        "rel_bias_causal", "coverage", "power", "type1_error")]
}

# =============================================================================
# 1. Heckman: weak exclusion variable and skewed outcome errors
# =============================================================================
scenarios = list(
  strong    = params_a,                               # g_e = 0.6 (as in Figure 3)
  very_weak = modifyList(params_a, list(g_e = 0.02)), # very weak exclusion variable
  skewed    = modifyList(params_a, list(y_error = "skewed")),              # non-normal errors
  skewed_very_weak = modifyList(params_a, list(y_error = "skewed", g_e = 0.02))
)

hk_results = list()
for (sc in names(scenarios)) {
  d   = simulate_a(scenarios[[sc]])                   # default seed, as module_a.rds
  p   = d$pheno
  sel = p$S_a2 == 1
  
  # Strength of E in the selection model (with Z), for reporting
  sel_fit = glm(S_a2 ~ Z + E, data = p, family = binomial(link = "probit"))
  z_E     = summary(sel_fit)$coefficients["E", "z value"]
  
  naive_adjZ = run_gwas(p$Y[sel], d$G[sel, ], covar = p[sel, "Z", drop = FALSE])
  hk_snp     = heckman_gwas(p$S_a2, p$Y, d$G, sel_covar = p[, c("Z", "E")],
                            out_covar = p[, "Z", drop = FALSE], per_snp = TRUE)
  
  label = sprintf("%s errors, E effect %.2f", scenarios[[sc]]$y_error, scenarios[[sc]]$g_e)
  r = rbind(
    summarise_fit(naive_adjZ, d$truth_direct, d$groups,
                  paste0(label, ": naive, adjusted for Z"), "direct"),
    summarise_fit(hk_snp, d$truth_direct, d$groups,
                  paste0(label, ": Heckman, SNP in selection"), "direct")
  )
  r$y_error       = scenarios[[sc]]$y_error
  r$g_e           = scenarios[[sc]]$g_e
  r$response_rate = mean(sel)
  r$z_E           = z_E
  r$imr_coef      = c(rep(NA, nrow(r) / 2), rep(attr(hk_snp, "imr_coef"), nrow(r) / 2))
  hk_results[[sc]] = r
  
  message(sprintf("%s: response %.2f, z for E in selection model %.1f, slope naive %.2f, Heckman %.2f",
                  label, mean(sel), z_E,
                  slope_trait(naive_adjZ, d$truth_direct, d$groups),
                  slope_trait(hk_snp, d$truth_direct, d$groups)))
}

hk_out = do.call(rbind, hk_results)
write.csv(hk_out, paste0(directory, "a2_heckman_sensitivity.csv"), row.names = FALSE)

# =============================================================================
# 2. IPW weights and truncation (scenario a2, i.e., Figure 3)
# =============================================================================
if (!file.exists("data/module_a.rds")) source("2_simulations/a_participation.R")
d   = readRDS("data/module_a.rds")
p   = d$pheno
sel = p$S_a2 == 1

w_raw   = ipw_weights(p$S_a2, covar = p[, c("Z", "E")], stabilise = FALSE)
w_norm  = ipw_weights(p$S_a2, covar = p[, c("Z", "E")])               # x mean(S)
w_tr99  = ipw_weights(p$S_a2, covar = p[, c("Z", "E")], truncate = c(0.01, 0.99))
w_tr95  = ipw_weights(p$S_a2, covar = p[, c("Z", "E")], truncate = c(0.05, 0.95))

# Multiplying every weight by mean(S) ("stabilised" in ipw.R) leaves the
# effective sample size and the estimates unchanged
stopifnot(isTRUE(all.equal(attr(w_raw, "ess"), attr(w_norm, "ess"))))

weight_summary = function(w, label) {
  q = quantile(as.numeric(w), c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1))
  data.frame(weights = label,
             n_participants = length(w),
             ess = attr(w, "ess"),
             min = q[1], p01 = q[2], p25 = q[3], median = q[4],
             p75 = q[5], p99 = q[6], max = q[7],
             max_over_median = q[7] / q[4],
             min_p_participants = min(attr(w, "p_hat")[sel]),
             row.names = NULL)
}

ipw_weights_out = rbind(
  weight_summary(w_norm, "untruncated"),
  weight_summary(w_tr99, "truncated at 1st/99th percentiles"),
  weight_summary(w_tr95, "truncated at 5th/95th percentiles")
)
write.csv(ipw_weights_out, paste0(directory, "a2_ipw_weights.csv"), row.names = FALSE)

ipw_out = rbind(
  summarise_fit(run_gwas(p$Y[sel], d$G[sel, ]), d$truth, d$groups,
                "naive, unadjusted", "total"),
  summarise_fit(ipw_gwas(p$Y[sel], d$G[sel, ], w_norm), d$truth, d$groups,
                "IPW, untruncated", "total"),
  summarise_fit(ipw_gwas(p$Y[sel], d$G[sel, ], w_tr99), d$truth, d$groups,
                "IPW, truncated 1st/99th", "total"),
  summarise_fit(ipw_gwas(p$Y[sel], d$G[sel, ], w_tr95), d$truth, d$groups,
                "IPW, truncated 5th/95th", "total")
)
write.csv(ipw_out, paste0(directory, "a2_ipw_truncation.csv"), row.names = FALSE)

print(ipw_weights_out, row.names = FALSE, digits = 3)
print(ipw_out[ipw_out$snp_group == "Y_snps", ], row.names = FALSE, digits = 3)
print(hk_out[hk_out$snp_group == "Y_snps", ], row.names = FALSE, digits = 3)

