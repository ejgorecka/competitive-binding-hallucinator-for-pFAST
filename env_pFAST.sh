#!/bin/bash  # run this script with the source command

eval "$(micromamba shell hook --shell bash)"

if ! micromamba env list | grep -qw "boltz2_ligmpnn_usalign"; then
    micromamba create -f environment.yml -y
    micromamba activate boltz2_ligmpnn_usalign
else
    micromamba activate boltz2_ligmpnn_usalign
fi

if ! test -d ~/LigandMPNN; then 
    git clone https://github.com/dauparas/LigandMPNN.git ~/LigandMPNN
    cd ~/LigandMPNN
    bash get_model_params.sh "./model_params"
else
    echo "~/LigandMPNN already exists"
fi

cd
