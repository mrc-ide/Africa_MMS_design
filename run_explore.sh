#!/bin/zsh
# Convergence-exploration run for the degenerate sqexp+nugget models, using the
# tightened/better-conditioned R/stan_models/gp_explore.stan. Runs the chosen
# models CONCURRENTLY (each = 4 chains = 4 cores) at nice 19 so the machine stays
# usable. Default = the worst (const_AR1_sqexp_nug) + least-bad (const_RW_sqexp_nug);
# pass model ids as args to override. Outputs -> outputs/explore/<id>/ (git-ignored).
#
#   ./run_explore.sh                         # the 2 defaults
#   ./run_explore.sh const_AR1_sqexp_nug     # just one
cd "$(dirname "$0")"
mkdir -p outputs/logs outputs/explore

MODELS=("$@")
if [ ${#MODELS[@]} -eq 0 ]; then
  MODELS=(const_AR1_sqexp_nug const_RW_sqexp_nug)
fi

LOG=outputs/logs/explore.log
echo "==================== EXPLORE START $(date) ====================" > "$LOG"
echo "models: ${MODELS[*]}" >> "$LOG"

caffeinate -i -w $$ &        # keep awake while this script (and its waited jobs) run
CAFF=$!

# Pre-compile the explore model once so concurrent workers only READ the cache.
caffeinate -i Rscript -e 'suppressMessages(library(rstan)); rstan_options(auto_write=TRUE); invisible(stan_model("R/stan_models/gp_explore.stan")); cat("precompiled explore model\n")' >> "$LOG" 2>&1

PIDS=()
for id in "${MODELS[@]}"; do
  MLOG="outputs/logs/explore_${id}.log"
  echo "[$(date)] START $id  (log: $MLOG)" >> "$LOG"
  ( caffeinate -i nice -n 19 Rscript R/explore_sqexp.R "$id" > "$MLOG" 2>&1 ) &
  PIDS+=($!)
done

wait "${PIDS[@]}"
kill "$CAFF" 2>/dev/null

echo "==== all explore fits done $(date) ====" >> "$LOG"
# Collate the per-model summaries.
caffeinate -i Rscript -e '
files <- list.files("outputs/explore", pattern="summary.csv", recursive=TRUE, full.names=TRUE)
if (length(files)) {
  d <- do.call(rbind, lapply(files, read.csv))
  write.csv(d, "outputs/explore/summary_all.csv", row.names=FALSE)
  cat("\n==== EXPLORE SUMMARY (all models) ====\n"); print(d, row.names=FALSE)
}' >> "$LOG" 2>&1
echo "==================== EXPLORE COMPLETE $(date) ====================" >> "$LOG"
