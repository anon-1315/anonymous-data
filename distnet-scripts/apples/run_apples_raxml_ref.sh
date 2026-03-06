#!/bin/bash --login 


module load RAxML
module load FastME 

num_taxa=$1
h=$2
r=$3

for((rep=6;rep<=10;rep++))
do
cd $rep

python /mnt/home/alaminmd/research/scripts/remove_taxon_from_fasta.py output_${h}_${num_taxa}_${r}_${rep}_all_aln.fasta $((num_taxa + 1)) aln.fa
python /mnt/home/alaminmd/research/scripts/fasta_phylip.py aln.fa aln.phy

rm *.ref_rax
#raxmlHPC -s aln.fa -n ref_rax -p 88 -m GTRGAMMA
raxmlHPC -s aln.fa -n ref_rax -p 88 -m GTRCAT -V

cp RAxML_result.ref_rax ref_net.rax

rm *.REF

raxmlHPC -f e -t ref_net.rax -m GTRGAMMA -p 88 -n REF -s aln.fa
fastme -dJ -i aln.phy -u RAxML_result.REF -o reference_rax_me.tree -T 1
for((i=1;i<=$num_taxa;i++))
do
Rscript /mnt/home/alaminmd/research/scripts/drop_taxon.R reference_rax_me.tree $i without_${i}.tree
python /mnt/home/alaminmd/research/scripts/split_ref_query.py aln.fa $i ${i}.fa ref.fa
run_apples.py -q ${i}.fa -s ref.fa -t without_${i}.tree -o placement_apple.jplace
python /mnt/home/alaminmd/research/scripts/extract_tree_from_jplace.py placement_apple.jplace ${i}_p_apples.tree
rm without_${i}.tree ${i}.fa ref.fa placement_apple.jplace
done

python /mnt/home/alaminmd/research/scripts/delta-error.py $num_taxa $rep true_net.net ref_net.rax
rm -r apples_ref_raxml
mkdir apples_ref_raxml
mv placement_errors* backbone_errors* delta_error* apples_ref_raxml
rm *apples.tree

python /mnt/home/alaminmd/research/scripts/leave-one-out.py $rep ref_net.rax $num_taxa glass_matrix_rooted_genetrees_with_bl_${h}_${num_taxa}_${r}_${rep}.txt_m.tsv one-shot-true.txt
python /mnt/home/alaminmd/research/scripts/delta-error-2.py $num_taxa $rep true_net.net ref_net.rax
rm -r using_raxml_true
mkdir using_raxml_true
mv placement_errors* backbone_errors* delta_error* using_raxml_true
rm *_p_*

python /mnt/home/alaminmd/research/scripts/leave-one-out.py $rep ref_net.rax $num_taxa glass_matrix_rooted_genetrees_with_bl_${h}_${num_taxa}_${r}_${rep}.txt_estimated.tsv one-shot-est.txt
python /mnt/home/alaminmd/research/scripts/delta-error-2.py $num_taxa $rep true_net.net ref_net.rax
rm -r using_raxml_est
mkdir using_raxml_est
mv placement_errors* backbone_errors* delta_error* using_raxml_est
rm *_p_*

cd ..
done
