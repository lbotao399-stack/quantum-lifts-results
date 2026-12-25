# Earlier verification commands for pull request 25

[Pull request](https://github.com/lbotao399-stack/quantum-lifts-results/pull/25) · [Current replay guide](replay.md)

The following shell block preserves the verification list in the pull request description at [042cce9](https://github.com/lbotao399-stack/quantum-lifts-results/tree/042cce99fe6a5453f0df47181cdcc6df1ec3fd15). Run from the repository root with the requirements of each calculation. See the current replay guide for later checks.

```sh
(
  set -e
  cd algorithms/g2_d2_20261219
  python3 -B -u verify.py
  python3 -B -u checks/run.py
)
(cd algorithms/n4_d2_20261219 && python3 -B verify.py)
(
  set -e
  cd algorithms/orthogonal_descent_20261219
  python3 -B verify_descent.py
  python3 -B verify_upper.py
  python3 -B verify_first_hit.py
  python3 -B verify_ninth.py
  python3 -B review_hits.py
  python3 -B -S check_all_powers.py
)
(
  set -e
  cd algorithms/so_d4_20261220
  python3 -B -S -u verify.py
  python3 -B -S -u native.py
)
(
  set -e
  cd algorithms/power_rule_20261220
  python3 -B -S marked.py
  python3 -B -S review.py
  python3 -B -S check_cores.py
  python3 -B family.py 1 2 3 4
)
(
  set -e
  cd algorithms/frontier_20261220
  python3 -B -S -u run.py SU3
  python3 -B -S -u targets.py
  python3 -B -S -u run.py G2
)
(
  set -e
  cd algorithms/so11_window_20261220
  python3 -B -S scope.py
  python3 -B -S edges.py
  python3 -B -u run.py
  python3 -B -u review_native.py
  python3 -B -S review_old.py
)
(
  set -e
  cd algorithms/su3_primary_20261220
  python3 -B -u run.py --scratch /tmp/su3-primary-cold
  python3 -B checks/sector.py
  python3 -B checks/review.py /tmp/su3-primary-cold
)
(cd algorithms/physical_probes_20261220 && python3 -B -u run.py /tmp/su3-physical-probes)
(cd algorithms/instanton_current_20261220 && python3 -B -S verify.py && python3 -B -S review.py)
(
 set -e
 cd algorithms/orthogonal_current_20261220
 tmp=$(mktemp -d)
 c++ -std=c++17 -O3 counts.cpp -o "$tmp/counts"
 c++ -std=c++17 -O3 alternate.cpp -o "$tmp/alternate"
 "$tmp/counts" > "$tmp/table"
 cmp "$tmp/table" counts.txt
 "$tmp/alternate" < counts.txt
 python3 -B -S verify.py
 python3 -B -S review.py
)
(
 set -e
 cd algorithms/orthogonal_probes_20261220
 tmp=$(mktemp -d)
 c++ -std=c++17 -O3 selection.cpp -o "$tmp/selection"
 c++ -std=c++17 -O3 branches.cpp -o "$tmp/branches"
 "$tmp/selection" > "$tmp/count"
 cmp "$tmp/count" selection.txt
 "$tmp/branches" < "$tmp/count" > "$tmp/checked"
 cmp "$tmp/checked" branches.txt
 python3 -B -S measure.py
 python3 -B -S review.py
)
(cd algorithms/g2_current_20261220 && python3 -B colour_test.py && python3 -B jets.py && python3 -B ordered.py && python3 -B channel.py)
(cd algorithms/orthogonal_mixed_20261220 && python3 -B replay.py > rebuilt.json && cmp rebuilt.json results.json)
(cd algorithms/exceptional_partners_20261220 && VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B run.py && python3 -B archive.py)
(cd algorithms/su3_window_20261221 && python3 -B -u replay.py)
(cd algorithms/su3_window_20261221/level34 && python3 -B -u run.py)
(cd algorithms/su3_window_20261221/level35 && python3 -B -u run.py)
(cd algorithms/n4_current_20261221 && python3 -B verify.py)
(cd algorithms/g2_harmonic_20261221 && python3 -Bu replay.py)
(cd algorithms/su3_d1_20261221 && python3 -B -u verify.py)
(cd algorithms/su3_window_20261221/level36 && python3 -B -u run.py)
(cd algorithms/so_sp_cartan_20261221 && python3 -B verify.py)
(cd algorithms/so9_window_20261221 && python3 -B audit.py && python3 -Bu run.py)
(cd algorithms/sp4_window_20261221 && python3 -B run.py --audit && python3 -Bu run.py)
(cd algorithms/sp4_33_20261221 && python3 -B run.py --audit && python3 -Bu planes.py && python3 -Bu run.py)
(cd algorithms/g2_window_20261221 && python3 -Bu run.py decisive && python3 -Bu control.py)
(cd algorithms/so9_sp4_marked_20261221/common && python3 -BS signs.py && python3 -BS audit.py && python3 -Bu generate.py && python3 -Bu matching.py)
(cd algorithms/so9_sp4_marked_20261221 && python3 -BS weights.py && python3 -BS review.py && python3 -Bu checks/replay.py && python3 -Bu planes/replay.py && python3 -Bu ideal/replay.py)
(cd algorithms/so9_sp4_33_20261221 && python3 -BS bounds.py && python3 -Bu longer.py && python3 -Bu run.py)
(cd algorithms/so9_sp4_window_20261221 && python3 -Bu probes.py && python3 -Bu compare.py && python3 -Bu diagonal.py && python3 -Bu deletion.py && python3 -BS saturation.py && python3 -BS physical.py)
(cd algorithms/so7_sp3_29_20261221 && python3 -BS review.py && python3 -BS products29.py && python3 -BS physical.py)
(cd algorithms/so7_sp3_window_20261221 && python3 -B -S compare.py && python3 -B -S saturation.py && python3 -B -S physical.py)
(cd algorithms/so7_sp3_window_20261221 && python3 -Bu probes.py && python3 -Bu products.py && python3 -Bu diagonal.py)
(cd algorithms/sp3_window_20261221 && python3 -B -S audit.py && python3 -Bu run.py)
python3 -Bu algorithms/sp2_window_20261221/boundary/verify.py
(cd algorithms/sp2_window_20261221/level32 && python3 -Bu rebuild.py --audit && python3 -Bu checks.py && python3 -Bu mixed32.py && python3 -Bu first32.py && python3 -Bu restriction.py && python3 -Bu checks.py --planes)
(cd algorithms/sp2_window_20261221 && python3 -Bu run.py --audit && python3 -Bu pages.py && python3 -Bu first.py && python3 -Bu mixed.py && python3 -Bu ordered.py && python3 -Bu plane_check.py && python3 -Bu physical.py)
(cd algorithms/so7_window_20261221 && python3 -B -S audit.py && python3 -Bu run.py)
(cd algorithms/so_sp_product_map_20261221 && python3 -Bu three.py && python3 -Bu relations.py && python3 -Bu shear.py)
(cd algorithms/sp4_product_20261221 && python3 -Bu run.py && python3 -B frame.py)
(cd algorithms/sp_product_family_20261221 && python3 -Bu run.py && python3 -B planes.py && python3 -B counts.py 12)
(cd algorithms/su_quantum_20261221 && python3 -B -S review.py && python3 -Bu run.py && python3 -Bu singlet/run.py)
(cd algorithms/g2_window_20261221/level31 && python3 -B verify.py)
(cd algorithms/so9_odd_20261222/length16 && python3 -Bu replay.py && python3 -B compact.py && python3 -B quotient.py && python3 -Bu common.py)
(cd algorithms/sp3_window_20261221/level30 && python3 -Bu verify.py && python3 -Bu marked.py)
(cd algorithms/su4_window_20261221/level31 && python3 -Bu verify.py)
python3 -B research-roadmap/score.py --self-test
python3 -B research-roadmap/unified/score.py --self-test
```
