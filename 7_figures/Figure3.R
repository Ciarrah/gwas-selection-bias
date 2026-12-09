# =============================================================================
# Figure 3: Worked example, module (a) scenario a2
# Run with the working directory at the repository root.
# Output: 7_figures/Figure3.pdf and 7_figures/Figure3.png
# =============================================================================

library(ggplot2)
source("1_functions/gwas_helpers.R")
source("4_correction-individual-level/heckman.R")

# ---- Data (simulated if not already present) --------------------------------
if (!file.exists("data/module_a.rds")) source("2_simulations/a_participation.R")
d=readRDS("data/module_a.rds")
p=d$pheno
sel=p$S_a2==1

# ---- Analyses (Heckman takes a few minutes) ---------------------------------
naive_adjZ=run_gwas(p$Y[sel], d$G[sel, ], covar=p[sel, "Z", drop=FALSE])
hk_once=heckman_gwas(p$S_a2, p$Y, d$G, sel_covar=p[, c("Z", "E")],
                        out_covar=p[, "Z", drop=FALSE], per_snp=FALSE)
hk_snp =heckman_gwas(p$S_a2, p$Y, d$G, sel_covar=p[, c("Z", "E")],
                        out_covar=p[, "Z", drop=FALSE], per_snp=TRUE)

# ---- Plot data --------------------------------------------------------------
grp=rep(names(d$groups), lengths(d$groups))[order(unlist(d$groups))]
grp=factor(grp, levels=c("Y_snps", "Z_snps", "null"),
              labels=c("Affects trait", "Affects education", "Null"))

make_df=function(res, label) {
  data.frame(analysis=label, snp_group=grp, truth=d$truth_direct,
             beta=res$beta, lo=res$beta - 1.96 * res$se,
             hi=res$beta + 1.96 * res$se)
}
fig3_df=rbind(
  make_df(naive_adjZ, "Naive (adjusted for education)"),
  make_df(hk_once,    "Heckman, SNP not in selection"),
  make_df(hk_snp,     "Heckman, SNP in selection")
)
fig3_df$analysis=factor(fig3_df$analysis, levels=unique(fig3_df$analysis))

# ---- Figure -----------------------------------------------------------------
# Draw nulls first, then education, then trait SNPs on top
fig3_df=fig3_df[order(fig3_df$snp_group, decreasing=TRUE), ]

# Spread points at x=0 slightly so null and education SNPs are both visible
set.seed(1)
fig3_df$x=ifelse(fig3_df$truth==0,
                    ifelse(fig3_df$snp_group=="Null", -0.008, 0.008) +
                      runif(nrow(fig3_df), -0.004, 0.004),
                    fig3_df$truth)

# Slope of estimated on true effects for trait-acting SNPs (1=unbiased)
slopes=do.call(rbind, lapply(split(fig3_df, fig3_df$analysis), function(s) {
  s=s[s$snp_group=="Affects trait", ]
  data.frame(analysis=s$analysis[1],
             label=sprintf("slope %.2f", coef(lm(beta ~ 0 + truth, data=s))))
}))

fig3=ggplot(fig3_df, aes(x, beta, colour=snp_group)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey50") +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=0, alpha=0.4) +
  geom_point(size=1.4) +
  geom_text(data=slopes, aes(x=-0.2, y=0.2, label=label),
            inherit.aes=FALSE, hjust=0, size=3) +
  facet_wrap(~ analysis, nrow=1) +
  scale_colour_manual(values=c("Affects trait"="#1B9E77",
                                 "Affects education"="#7570B3",
                                 "Null"="grey70"),
                      breaks=c("Affects trait", "Affects education", "Null")) +
  labs(x="True direct SNP effect", y="Estimated SNP effect (95% CI)",
       colour=NULL) +
  theme_bw(base_size=9) +
  theme(legend.position="bottom", strip.background=element_blank(),
        strip.text=element_text(face="bold"))

# ---- Export -----------------------------------------------------------------
ggsave("7_figures/Figure3.pdf", fig3, width=7, height=2.8)
ggsave("7_figures/Figure3.png", fig3, width=7, height=2.8, dpi=300)