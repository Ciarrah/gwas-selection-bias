# =============================================================================
# Figure 3: Worked example, module (a) scenario a2
# Run with the working directory at the repository root.
# Output: 7_figures/Figure3.pdf and 7_figures/Figure3.png
#
# Each analysis is compared with the effect it targets:
#   - naive (adjusted for education) and Heckman: direct SNP effect given
#     education (d$truth_direct)
#   - IPW: total SNP effect in the full cohort (d$truth), because its outcome
#     model does not adjust for education
# =============================================================================
#dir=output directory
library(ggplot2)
source("1_functions/gwas_helpers.R")
source("4_correction-individual-level/ipw.R")
source("4_correction-individual-level/heckman.R")

# ---- Data (simulated if not already present) --------------------------------
if (!file.exists("data/module_a.rds")) source("2_simulations/a_participation.R")
d = readRDS("data/module_a.rds")
p = d$pheno
sel = p$S_a2 == 1

# ---- Analyses (Heckman takes a few minutes) ---------------------------------
naive_adjZ = run_gwas(p$Y[sel], d$G[sel, ], covar = p[sel, "Z", drop = FALSE])
hk_once = heckman_gwas(p$S_a2, p$Y, d$G, sel_covar = p[, c("Z", "E")],
                       out_covar = p[, "Z", drop = FALSE], per_snp = FALSE)
hk_snp  = heckman_gwas(p$S_a2, p$Y, d$G, sel_covar = p[, c("Z", "E")],
                       out_covar = p[, "Z", drop = FALSE], per_snp = TRUE)

# IPW as in the module (a) vignette: participation modelled on Z and E
w   = ipw_weights(p$S_a2, covar = p[, c("Z", "E")])
ipw = ipw_gwas(p$Y[sel], d$G[sel, ], w)
message(sprintf("IPW: %d participants, effective sample size %.0f",
                sum(sel), attr(w, "ess")))

# ---- Plot data --------------------------------------------------------------
grp = rep(names(d$groups), lengths(d$groups))[order(unlist(d$groups))]
grp = factor(grp, levels = c("Y_snps", "Z_snps", "null"),
             labels = c("Affects trait", "Affects education", "Null"))

# One row per SNP and analysis: estimate, 95% CI and the true value of the
# effect that analysis targets. A replicate summary with the same columns
# (beta = mean estimate, lo/hi = interval) can be passed to plot_fig3().
make_df = function(res, label, truth) {
  data.frame(analysis = label, snp_group = grp, truth = truth,
             beta = res$beta, lo = res$beta - 1.96 * res$se,
             hi = res$beta + 1.96 * res$se)
}

panels = c("Naive, adjusted for education (direct effect)",
           "Heckman, SNP not in selection (direct effect)",
           "Heckman, SNP in selection (direct effect)",
           "IPW (total effect)")

fig3_df = rbind(
  make_df(naive_adjZ, panels[1], d$truth_direct),
  make_df(hk_once,    panels[2], d$truth_direct),
  make_df(hk_snp,     panels[3], d$truth_direct),
  make_df(ipw,        panels[4], d$truth)
)
fig3_df$analysis = factor(fig3_df$analysis, levels = panels)

# ---- Figure -----------------------------------------------------------------
plot_fig3 = function(df) {
  # Draw nulls first, then education, then trait SNPs on top
  df = df[order(df$snp_group, decreasing = TRUE), ]
  
  # Spread points at x = 0 slightly so SNPs with no true effect are visible
  set.seed(1)
  df$x = ifelse(df$truth == 0,
                ifelse(df$snp_group == "Null", -0.008, 0.008) +
                  runif(nrow(df), -0.004, 0.004),
                df$truth)
  
  # Slope of estimated on true effects for trait-acting SNPs (1 = agreement
  # with the targeted effect)
  slopes = do.call(rbind, lapply(split(df, df$analysis), function(s) {
    s = s[s$snp_group == "Affects trait", ]
    data.frame(analysis = s$analysis[1],
               label = sprintf("slope %.2f", coef(lm(beta ~ 0 + truth, data = s))))
  }))
  
  ggplot(df, aes(x, beta, colour = snp_group)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, alpha = 0.4) +
    geom_point(size = 1.8) +
    geom_text(data = slopes, aes(x = -Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 3.8) +
    facet_wrap(~ analysis, nrow = 2) +
    scale_colour_manual(values = c("Affects trait" = "#1B9E77",
                                   "Affects education" = "#7570B3",
                                   "Null" = "grey70"),
                        breaks = c("Affects trait", "Affects education", "Null")) +
    labs(x = "True SNP effect (direct or total, as targeted)",
         y = "Estimated SNP effect (95% CI)", colour = NULL) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 10))
}

fig3 = plot_fig3(fig3_df)
#ggsave(paste0(dir, "Figure3.png"), fig3, width = 7, height = 6, dpi = 300)

       