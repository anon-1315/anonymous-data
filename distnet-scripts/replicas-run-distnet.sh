#!/bin/bash
ms_f=$1
num_taxa=$2
num_ret=$3
depth=$4
theta=$5
height=$6
true_net_file=$7
coal=$8
BASE_DIR=$(pwd)

for((rep=1;rep<=10;rep++))
do

#sbatch -A liulab parallel_replica_run.sh $ms_f $rep $num_taxa $num_ret $depth $theta $height
#python placement_data_simulate.py $ms_f 20.txt $rep 20 .00001 0
python3 /mnt/home/alaminmd/research/scripts/distnetscripts/single_replica_run_indelible.py $ms_f $rep $num_taxa $num_ret $depth $theta $height $true_net_file $coal
#python3 /mnt/home/alaminmd/research/scripts/distnetscripts/loo-single_replica_run_indelible-optimized.py $ms_f $rep $num_taxa $num_ret $depth $theta $height $true_net_file $coal
cd "${BASE_DIR}"
done
