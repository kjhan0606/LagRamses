#!/bin/bash
# Print the preflight deck from the verified q_PP first-step configuration.
set -Eeuo pipefail
case "$1" in
    q) sed -e 's/^ levelmax=14$/ levelmax=22/' -e 's/^ rar_birth_level=14$/ rar_birth_level=22/' \
           -e 's/^ nsubcycle=7\*1$/ nsubcycle=15*1/' -e 's/^ nexpand=7\*0$/ nexpand=15*0/' \
           -e '/^ m_refine=/s/$/,8*8./' ;;
    l) sed -e 's/^! Compact pilot.*/! L8-14 q_PP ICs, L22 cap, one interval only./' \
           -e 's/^  levelmax=15$/  levelmax=22/' -e 's/^  rar_birth_level=14$/  rar_birth_level=22/' \
           -e 's/^  nsubcycle=12\*1$/  nsubcycle=15*1/' ;;
    *) exit 2 ;;
esac
