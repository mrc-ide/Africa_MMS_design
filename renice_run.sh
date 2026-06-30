#!/bin/zsh
# Keep the fit run at the LOWEST CPU priority (nice 19) so it yields to
# foreground/interactive work. The fits still use spare cores when the machine is
# idle (so throughput is barely affected), but your apps always get scheduled
# first. Runs until the fit run finishes. No restart / no lost work.
echo "renicer started $(date)"
while pgrep -f '02_fit.R' >/dev/null 2>&1 || pgrep -f 'run_all.sh' >/dev/null 2>&1; do
  for p in $(pgrep -f '02_fit.R'); do renice 19 -p "$p" >/dev/null 2>&1; done
  sleep 20
done
echo "renicer exiting (run finished) $(date)"
