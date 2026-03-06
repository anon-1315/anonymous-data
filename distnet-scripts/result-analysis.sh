#!/bin/bash


BASE_DIR=$(pwd)

# Loop over reticulation levels
for RET in 0 5 10 15; do
    SUBDIR="ret${RET}"
    CMD_FILE="output_8_50_${RET}_1_all_aln.fasta"
    cd "${BASE_DIR}/${SUBDIR}"
    echo
    echo "For Reticulation ${RET}"
    echo 
    echo "#### Using true gene trees for placement ###"
    echo 
    echo "Reference network from True  gene trees"

    echo "Placement errors........"
    cat */using_tgt/placement_error*.true > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */using_tgt/backbone_error*.true > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */using_tgt/delta_error*.true > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt
    echo
    echo "Reference network from estimated gene trees"

    echo "Placement errors........"
    cat */using_tgt/placement_error*.est > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */using_tgt/backbone_error*.est > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */using_tgt/delta_error*.est > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt
    
    echo
    echo "#### Using estimated gene trees for placement ###"
    echo
    echo "Reference network from True  gene trees"

    echo "Placement errors........"
    cat */using_estgt/placement_error*.true > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */using_estgt/backbone_error*.true > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */using_estgt/delta_error*.true > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt
    echo
    echo "Reference network from estimated gene trees"

    echo "Placement errors........"
    cat */using_estgt/placement_error*.est > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */using_estgt/backbone_error*.est > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */using_estgt/delta_error*.est > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt
    
    rm temp.txt
done
