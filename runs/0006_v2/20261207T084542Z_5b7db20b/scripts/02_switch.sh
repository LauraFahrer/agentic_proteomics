S=/tmp/claude-0/s/191613257524/scratchpad/run
until grep -q "done WP_published" $S/nmf.log; do sleep 10; done
pkill -f 02_run_all_nmf.sh; sleep 2; pkill -f "02_nmf_subtyping.R --args WP_quantms " ; sleep 2
rm -rf $S/results/tables/nmf/WP_quantms
cd $S && bash scripts/02_run_all_nmf_part2.sh > $S/nmf2.log 2>&1
