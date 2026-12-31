# Render the high-resolution input with the same AMR load-balancing period in both arms.
g451_l13_deck(){
    local directory=$1 model=$2 lcdm_period q_period
    local input=$directory/$model/effective.nml
    if [[ $model == l ]]; then
        cat "$input"
        return
    fi
    [[ $model == q ]] || return 1
    local expression='s/^[[:blank:]]*nremap[[:blank:]]*=[[:blank:]]*([0-9]+)[[:blank:]]*$/\1/p'
    lcdm_period=$(sed -nE "$expression" "$directory/l/effective.nml")
    q_period=$(sed -nE "$expression" "$input")
    if [[ ! $lcdm_period =~ ^[1-9][0-9]*$ || ! $q_period =~ ^(0|[1-9][0-9]*)$ ]]; then
        echo "Expected one valid nremap assignment per L13 namelist" >&2
        return 1
    fi
    if [[ $q_period == "$lcdm_period" ]]; then
        cat "$input"
    elif [[ $q_period == 0 ]]; then
        sed -E "s/^[[:blank:]]*nremap[[:blank:]]*=[[:blank:]]*0[[:blank:]]*$/ nremap=$lcdm_period/" "$input"
    else
        echo "The two L13 namelists have different positive nremap periods" >&2
        return 1
    fi
}
