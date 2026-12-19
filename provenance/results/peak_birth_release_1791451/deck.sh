#!/bin/bash
# Stress test in the z=49 box. Vary just the last ungated parent.
set -Eeuo pipefail
case "$1" in
    held) n=0 ;;
    early) n=1 ;;
    *) exit 2 ;;
esac
case "${2:-8}" in
    8) steps=8; interval=1000000000 ;;
    40|80|160) steps=$2; interval=$2 ;;
    *) exit 2 ;;
esac
birth=${3:-7}
[[ $birth == 6 || $birth == 7 ]]
sed -e "s/^ levelmax=10$/ levelmax=10\n nlevel_collapse=$n/" \
    -e "s/^ nstepmax=9$/ nstepmax=$steps/" -e "s/^ foutput=4$/ foutput=$interval/" \
    -e 's/^ eps_star=0.3$/ eps_star=0.01/;s/^ n_star=0.01$/ n_star=1.0/;s/^ del_star=0.$/ del_star=200./' \
    -e 's/^ ngridtot=15000$/ ngridtot=120000/' \
    -e "s/^ rar_birth_level=5$/ rar_birth_level=$birth/" \
    -e 's/^ m_refine=60.,7.02,8\*1.d9$/ m_refine=60.,7.02,8.,8.,6*1.d9\n q_refine_holdback=.true./' \
    -e 's/^ r_gal=4000\.$/ r_gal=800./' -e 's/^ nsinkmax=8$/ nsinkmax=16/' \
    -e '/^ riemann=.llf.$/i\ slope_type=9' \
    -e '/^ abort_on_mg_nonconvergence=/a\ maxiter_fine=100'
