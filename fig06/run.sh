#!/usr/bin/env bash
# Figure 6 — antibiotic susceptibility of phage-resistant mutants and of the
# pre/post clinical isolate pair.
#
# Panel names here are the panel letters AS PRINTED IN THE MANUSCRIPT, so
# output/6a/ is manuscript Figure 6a and output/6b/ is manuscript Figure 6b.
# Nothing else in this directory is a manuscript panel.
#
#   6a        OCPT04SA01, ancestor vs resistant    -> manuscript Figure 6a
#   6b        pre- vs post-treatment isolates      -> manuscript Figure 6b
#   overview  all five backgrounds, faceted        -> NOT in the manuscript
#
# "overview" draws the whole five-strain in vitro set in one faceted panel. It
# is a working view only: the manuscript shows OCPT04SA01 on its own as Figure
# 6a and the other four backgrounds in Supplementary Figure 6. It used to be
# called 6a, which made it easy to paste the wrong PNG into the paper.
#
# Data directories are named for the sheet they hold, not for a panel, so a
# panel can be renumbered without the data moving:
#
#   data/in_vitro/   five-strain in vitro mutant sheet  (6a and overview)
#   data/clinical/   pre/post clinical pair             (6b)
#
# All panels share scripts/_shared.R. This file is the only place that knows
# the directory layout.
#
#   ./run.sh            every panel
#   ./run.sh 6a         one panel
#   ./run.sh overview   the working view
#
# Zone diameters follow CLSI: the diameter includes the 6 mm disc, so a plate
# with no visible clearing reads 6 mm and no reading can fall below it. The
# scripts stop if one does, since a sub-6 mm value means the sheet is on a
# different scale. KB_DISC_MM overrides the floor if a different disc is used.
#
# An earlier version of this sheet recorded no zone as 0 mm, which made "no
# zone" and "not measured" indistinguishable; the published panels deleted those
# readings, which is what produced the two significant in vitro results. The
# re-measured sheet removes the ambiguity, so no zero policy is needed.
set -uo pipefail
cd "$(dirname "$0")"
mkdir -p logs
pass=0; fail=0; want="${1:-}"

# run_panel <panel> <script> <data_dir>
# data_dir names a directory under data/. 6a and overview share in_vitro
# because 6a draws one strain out of the five-strain set.
run_panel() {
  local panel="$1" script="$2" data_panel="$3"
  [ -n "$want" ] && [ "$want" != "$panel" ] && return
  if FIG_DATA="$PWD/data/$data_panel" FIG_OUT="$PWD/output/$panel" \
     FIG_SHARED="$PWD/scripts/_shared.R" \
     Rscript "scripts/$panel/$script" > "logs/$panel.log" 2>&1; then
    printf '  OK    %-3s %-28s -> output/%s/\n' "$panel" "$script" "$panel"; pass=$((pass+1))
  else
    printf '  FAIL  %-3s %-28s -> logs/%s.log\n' "$panel" "$script" "$panel"; fail=$((fail+1))
  fi
}

echo "Figure 6"
run_panel 6a       kirby_ocpt04sa01.R     in_vitro
run_panel 6b       kirby_pre_post.R       clinical
run_panel overview kirby_in_vitro_mutants.R in_vitro
echo
echo "  passed $pass   failed $fail"
