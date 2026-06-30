#!/bin/zsh
# Joint exact-GP fit of all three markers with a hierarchical spatial length
# scale, structure = const_AR1_exp_nug. Then per-marker downstream
# (predict -> compare -> maps), the overall comparison + fall-off, and a
# per-marker spatial length-scale figure.
cd "$(dirname "$0")"
mkdir -p outputs/logs
LOG=outputs/logs/run.log
echo "==================== RUN START $(date) ====================" > "$LOG"

caffeinate -i Rscript R/02_fit.R >> "$LOG" 2>&1
echo "==== fit done; downstream $(date) ====" >> "$LOG"

for mk in 622I 675V 561H; do
  caffeinate -i Rscript R/03_predict.R    "$mk" >> "$LOG" 2>&1
  caffeinate -i Rscript R/04_compare.R    "$mk" >> "$LOG" 2>&1
  caffeinate -i Rscript R/05_plot_maps.R  "$mk" >> "$LOG" 2>&1
done

# Overall comparison + fall-off (write into outputs/overall/).
caffeinate -i Rscript R/06_compare_overall.R >> "$LOG" 2>&1
caffeinate -i Rscript R/07_falloff.R         >> "$LOG" 2>&1

# Per-marker spatial length-scale figure (from the joint fit) -> figures/.
caffeinate -i Rscript -e '
suppressMessages({library(here); library(ggplot2)})
d <- read.csv(here("outputs","overall","comparison","lengthscale.csv"))
d$marker <- factor(d$marker, levels=c("622I","675V","561H"))
p <- ggplot(d, aes(l_space_med, marker)) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.18, colour="#d95f02") +
  geom_point(size=2.6, colour="#d95f02") +
  labs(title="Spatial length scale per marker (joint hierarchical fit)",
       subtitle="exp kernel, const_AR1_exp_nug structure; bars = 95% CI",
       x="spatial length scale (degrees)", y=NULL) +
  theme_bw(base_size=11)
ggsave(here("outputs","overall","figures","lengthscale.png"), p, width=8, height=4, dpi=150)
cat("saved figures/lengthscale.png\n")
' >> "$LOG" 2>&1

echo "==================== RUN COMPLETE $(date) ====================" >> "$LOG"
