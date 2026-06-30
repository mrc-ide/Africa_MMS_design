#!/bin/zsh
# Fit ALL remaining models to complete the full 32-structure suite (whatever is
# not already fitted across the three markers). 3 concurrent workers
# (3 x 4 chains = 12 cores). Resumable: 02_fit.R overwrites per model, and
# already-complete models are skipped by the stream generator. Downstream
# (predict/compare/maps per marker) + overall comparison + fall-off run after
# all fits complete.
#
# NOTE: smooth kernels (matern52, sqexp) sample slowly and some converge poorly
# (the four sqexp+nugget fits are degenerate) — expect ~1.5-2.5 days. Keep on AC.
cd "$(dirname "$0")"
mkdir -p outputs/logs outputs/streams
LOG=outputs/logs/run_all.log
echo "==================== RUN-ALL START $(date) ====================" > "$LOG"

caffeinate -i -w $$ &        # keep awake (workers waited on by PID, no deadlock)
CAFF=$!

# Build the remaining-model list (registry ids without a <id>.rds in ALL three
# marker folders) and round-robin into 3 kernel-balanced streams.
Rscript - <<'RS' >> "$LOG" 2>&1
suppressMessages(library(here)); source(here("R","00_registry.R"))
all_ids <- names(stan_models_all); markers <- c("622I","675V","561H")
is_done <- function(id) all(vapply(markers, function(mk)
  file.exists(here("outputs",mk,"models",paste0(id,".rds"))), logical(1)))
todo <- all_ids[!vapply(all_ids, is_done, logical(1))]
kern <- sub(".*_(exp|matern32|matern52|sqexp)(_nug)?$", "\\1", todo)
ord  <- todo[order(match(kern, c("exp","matern32","matern52","sqexp")))]   # spread slow kernels
for (s in 1:3)
  writeLines(ord[seq(s, length(ord), by = 3)],
             here("outputs","streams", sprintf("stream%d.txt", s)))
cat(sprintf("remaining models: %d (%d already done)\n", length(todo), length(all_ids)-length(todo)))
RS

# Pre-compile once so concurrent workers only READ the cached binary.
caffeinate -i Rscript -e 'suppressMessages(library(rstan)); rstan_options(auto_write=TRUE); invisible(stan_model("R/stan_models/gp.stan")); cat("precompiled\n")' >> "$LOG" 2>&1

worker() {                   # $1 = stream file, $2 = log file
  : > "$2"
  while read -r id; do
    [ -z "$id" ] && continue
    echo "[$(date)] START $id" >> "$2"
    caffeinate -i Rscript R/02_fit.R "$id" >> "$2" 2>&1
    echo "[$(date)] END   $id" >> "$2"
  done < "$1"
}

worker outputs/streams/stream1.txt outputs/logs/run_all_s1.log & W1=$!
worker outputs/streams/stream2.txt outputs/logs/run_all_s2.log & W2=$!
worker outputs/streams/stream3.txt outputs/logs/run_all_s3.log & W3=$!
wait $W1 $W2 $W3
kill "$CAFF" 2>/dev/null
echo "==== all fits done $(date) ====" >> "$LOG"

# Downstream over the full suite.
for mk in 622I 675V 561H; do
  caffeinate -i Rscript R/03_predict.R    "$mk" >> "$LOG" 2>&1
  caffeinate -i Rscript R/04_compare.R    "$mk" >> "$LOG" 2>&1
  caffeinate -i Rscript R/05_plot_maps.R  "$mk" >> "$LOG" 2>&1
done
caffeinate -i Rscript R/06_compare_overall.R >> "$LOG" 2>&1
caffeinate -i Rscript R/07_falloff.R         >> "$LOG" 2>&1
echo "==================== RUN-ALL COMPLETE $(date) ====================" >> "$LOG"
