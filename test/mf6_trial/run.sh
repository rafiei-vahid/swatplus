#!/usr/bin/env bash
# Q1167: build and run the stand-alone test of src/mf6_trial.f90, then judge it.
#   usage: bash test/mf6_trial/run.sh <new or empty work folder>
# No engine and no MODFLOW 6 are run: the program is test/mf6_trial/t_trial.f90 alone. Takes a few seconds on one core.
set -u
here=$(cd "$(dirname "$0")" && pwd)
work=${1:?usage: run.sh <new or empty work folder>}
mkdir -p "$work" || exit 2
cd "$work" || exit 2
if [ -n "$(ls -A .)" ]; then echo "REFUSED: the work folder is not empty"; exit 2; fi

# the test of the limit on open files needs a soft limit above the 4096 the module allows
ulimit -Sn 8192 || { echo "REFUSED: cannot set the soft limit on open files to 8192"; exit 2; }

gfortran -O0 -g -fcheck=all -fopenmp -cpp -fimplicit-none -ffree-line-length-none -o t_trial \
  "$here/../../src/mf6_trial.f90" "$here/t_trial.f90" > build.log 2>&1 || { echo "BUILD FAILED"; cat build.log; exit 2; }
seq -f 'LINE %.0f' 1 200000 > t_lines.txt

one() {  # one <label> <case> [inproc]
  local label=$1; shift
  rm -f t_parent_out.txt t_child_new.txt
  ./t_trial "$@" > "out_$label.txt" 2>&1
  echo "RC $label $?" >> rc.txt
  [ -f t_parent_out.txt ] && mv t_parent_out.txt "parent_out_$label.txt"
  if [ -f t_child_new.txt ]; then mv t_child_new.txt "child_new_$label.txt"; fi
  return 0
}

one plain plain
one plain_inproc plain inproc
one big big
one repeat repeat
one repeat_inproc repeat inproc
one write_open write_open
one write_open_inproc write_open inproc
one new_file new_file
one new_file_inproc new_file inproc
one new_open new_open
one read_shared read_shared
one read_shared_inproc read_shared inproc
one read_shared_noguard read_shared_noguard
one hang hang
one stop3 stop3
one threads threads
one empty empty
# a descriptor at 5000, above the 4096 the child examines
( exec 5000</dev/null; ./t_trial plain > out_fd_high.txt 2>&1; echo "RC fd_high $?" >> rc.txt )

python3 "$here/judge.py" .
