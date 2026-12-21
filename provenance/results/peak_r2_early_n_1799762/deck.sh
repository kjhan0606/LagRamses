#!/bin/bash
set -Eeuo pipefail
case "$1" in
q) sed 's/^ nstepmax=1$/ nstepmax=9/;s/^ foutput=1000000000$/ foutput=8/';;
n) bash "$0" q |sed 's/^ use_mond=\.true\.$/ use_mond=.false./';;
l) sed -e 's/^  nstepmax=1$/  nstepmax=16/' -e 's/^  aexp_step_limit=.*/  aexp_step_limit=0.0009/' \
       -e 's/^  aout=1.1$/  match_aout=.true.\n  aout=0.01007596192292711/' \
       -e 's/one step with L12/early evolution with L12/';;
*) exit 1;;
esac
