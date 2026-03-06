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
    echo "#### Using true gene trees for placement using DISTNET ###"
    echo 
    echo "Reference network from RAxML"
    echo

    echo "Placement errors........"
    cat */using_raxml_true/placement_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */using_raxml_true/backbone_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */using_raxml_true/delta_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    
    echo
    echo "#### Using estimated gene trees for placement using DISTNET ###"
    echo
    echo "Reference network from RAxML"
    echo

    echo "Placement errors........"
    cat */using_raxml_est/placement_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */using_raxml_est/backbone_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */using_raxml_est/delta_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt
    
    echo 
    echo "#### Using APPLES!!!!!! ###"
    echo 
    echo "Reference network from RAxML"
    echo

    echo "Placement errors........"
    cat */apples_ref_raxml/placement_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */apples_ref_raxml/backbone_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */apples_ref_raxml/delta_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    
    echo
    echo "#### Using APPLES!!!!  ###"
    echo
    echo "Reference network from yu nakhleh true gene trees "
    echo 

    echo "Placement errors........"
    cat */apples_ref_true/placement_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */apples_ref_true/backbone_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */apples_ref_true/delta_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt


    echo
    echo "#### Using APPLES!!!!  ###"
    echo
    echo "Reference network from yu nakhleh estimated  gene trees "
    echo

    echo "Placement errors........"
    cat */apples_ref_est/placement_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Backbone errors........"
    cat */apples_ref_est/backbone_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    echo "Delta errors........"
    cat */apples_ref_est/delta_error* > temp.txt
    python ~/research/scripts/avg_discord.py temp.txt

    rm temp.txt
done
