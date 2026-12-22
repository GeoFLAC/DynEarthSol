#!/bin/bash
# Systematic remesh matrix for the stress projection: every case forces remeshes
# (min_quality 0.9 at each quality check) and writes same-step pre/post frames; per case we
# record the PCG log, then write a second run and a restart from the first checkpoint after the first
# remesh; analysis/examples/211_remesh_projection_matrix.py does the h5-level identity checks and the plots.
# DEV(open, 2026-12-22): the projection runs under compaction flow only now; the cases here without it
# test nothing, and the matrix has no compaction-flow or 3D case (feat(remesh): post-remesh stress
# treatment only under compaction flow).
BC=$(cd "$(dirname "$0")/.." && pwd); W=$BC/remesh-matrix; cd $W
ln -sf $BC/*.cfg $BC/*.poly $BC/*.py $W/ 2>/dev/null
EXE2=$BC/../dynearthsol2d; EXE3=$BC/../dynearthsol3d
mk() { # mk <name> <base> <remeshing_option or -> <quality_interval> <max_steps> <output_step_interval>
  local name=$1 base=$2 ropt=$3 q=$4 ms=$5 osi=$6
  grep -vE '^\s*(modelname|has_output_during_remeshing|min_quality|quality_check_step_interval|max_steps|max_time_in_yr|output_step_interval|output_time_interval_in_yr|is_restarting|restarting_from_modelname|restarting_from_frame)\s*=' $base > $name.cfg
  [ "$ropt" != "-" ] && sed -i '' -E "s/^[[:space:]]*remeshing_option[[:space:]]*=.*/remeshing_option = $ropt/" $name.cfg
  printf '\n[sim]\nmodelname = %s\nhas_output_during_remeshing = yes\nmax_steps = %s\noutput_step_interval = %s\nis_restarting = no\nrestarting_from_modelname = %s\nrestarting_from_frame = 0\n[mesh]\nmin_quality = 0.9\nquality_check_step_interval = %s\n' $name $ms $osi $name $q >> $name.cfg
}
run() { local name=$1 exe=$2 omp=$3; rm -f $name.info $name.manifest $name.compaction $name.probe; for f in $name.save.*.vtkhdf $name.chkpt.*.vtkhdf; do [ -e "$f" ] && rm -f "$f"; done
  OMP_NUM_THREADS=$omp $exe $name.cfg > $name.log 2>&1; echo $?; }
for spec in "evp11 test-tiny-long.cfg - 500 2000 700 $EXE2 1" "evp0 test-tiny-long.cfg 0 500 2000 700 $EXE2 1" "evp1 test-tiny-long.cfg 1 500 2000 700 $EXE2 1" \
            "evp10 test-tiny-long.cfg 10 500 2000 700 $EXE2 1" "evp13 test-tiny-long.cfg 13 500 2000 700 $EXE2 1" \
            "cfvisco compaction-flow-tests/test-cf-visco-tiny.cfg - 100 400 130 $EXE2 1" "cf2mat compaction-flow-tests/test-cf-extrude-2mat-tiny.cfg - 100 400 130 $EXE2 1" \
            "evp3d11 test-3d-remesh.cfg - 100 300 130 $EXE3 2" "shearzone test-tiny-long.cfg - 500 2000 700 $EXE2 1"; do
  set -- $spec; name=$1; base=$2; ropt=$3; q=$4; ms=$5; osi=$6; exe=$7; omp=$8
  [ -f "$base" ] || base=$BC/$base; [ -f "$base" ] || { echo "=== $name: base $2 missing"; continue; }
  mk $name $base $ropt $q $ms $osi
  [ "$name" = shearzone ] && printf '\n[bc]\nbottom_shear_zone_thickness = 5e3\n' >> $name.cfg   # the projection must SKIP here (control)
  echo "=== $name  ($(date +%H:%M:%S))  base=$2 ropt=$ropt"
  ex=$(run $name $exe $omp); echo "  run exit=$ex remeshes=$(grep -c 'Remeshing starts' $name.log) pairs=$(awk '{print $2}' $name.info 2>/dev/null | uniq -d | wc -l | tr -d ' ') nan=$(grep -cE '(^|[^a-z])nan([^a-z]|$)' $name.log) ropt_in_cfg=$(grep -E '^remeshing_option' $name.cfg | tr -d ' ')"
  grep -E 'Stress projection|did not converge|skipped' $name.log | sed -E 's/.*Stress projection: \|r_post - r_pre\| ([0-9.e+]+) -> ([0-9.e+]+) \(([0-9]+) PCG iterations, ([0-9]+) DOFs\).*/  PCG: rhs \1 -> \2, \3 it, \4 dofs/; s/^\s*Warning/  Warning/; s/^\s+Stress projection skipped/  skipped/' | head -6
  [ "$ex" != "0" ] && { tail -3 $name.log | sed 's/^/  | /' | cut -c1-140; continue; }
  # run-to-run determinism
  sed "s/^modelname = $name$/modelname = $name-b/" $name.cfg > $name-b.cfg; run $name-b $exe $omp > /dev/null
  last=$(tail -1 $name.info | awk '{print $1}')
  echo "  run-to-run arm $name-b written (frame $last); identity checked by analysis/examples/211"
  # restart from the first POST-remesh frame (the last frame of the first step with two or three)
  post=$(awk 'NR>1 && $2==prev && s=="" {s=$2} s!="" && $2!=s {exit} s!="" {f=$1} {prev=$2} END {print f}' $name.info)
  if [ -n "$post" ]; then
    sed -e "s/^modelname = $name$/modelname = $name-r/" -e "s/^is_restarting = no/is_restarting = yes/" -e "s/^restarting_from_frame = 0/restarting_from_frame = $post/" $name.cfg > $name-r.cfg
    run $name-r $exe $omp > /dev/null
    echo "  restart arm $name-r from checkpoint frame $post written (exit $?); identity checked by analysis/examples/211"
  else echo "  no same-step pair: restart check skipped"; fi
done
echo "=== matrix done $(date +%H:%M:%S)"
