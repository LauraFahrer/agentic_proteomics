S=/tmp/claude-0/s/191613257524/scratchpad/run
until grep -q "done PP_published" $S/nmf2.log; do sleep 15; done
pkill -f 02_run_all_nmf_part2.sh; sleep 2; pkill -f "02_nmf_subtyping.R --args WP_quantms_valid70"; sleep 3
rm -rf $S/results/tables/nmf/WP_quantms_valid70
cd $S && bash scripts/02_run_all_nmf_part3.sh > $S/nmf3.log 2>&1
