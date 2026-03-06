import os,sys
import random
script_path="/mnt/home/alaminmd/research/scripts/"

ms_command_file=sys.argv[1]
rep=int(sys.argv[2])
num_taxa=sys.argv[3]
num_ret=sys.argv[4]
depth=sys.argv[5]
theta=sys.argv[6]
height=sys.argv[7]
true_nets_file=sys.argv[8]
coal=sys.argv[9]

ms_commands=[]
with open(ms_command_file,'r') as mscf:
    for line in mscf:
        ms_command=line.split('\n')[0]
        ms_commands.append(ms_command)

true_nets=[]
with open(true_nets_file,'r') as tnf:
    for line in tnf:
        tn=line.split('\n')[0]
        true_nets.append(tn)

cmd='rm -r '+str(rep)
os.system(cmd)

replica_folder=str(rep)
cmd='mkdir '+replica_folder
os.system(cmd)

os.chdir(replica_folder)

cmd=ms_commands[rep-1]
os.system(cmd)

true_net="true_net.net"
with open (true_net, 'w') as tnf:
    tnf.write(true_nets[rep-1]+"\n")

#output_file=cmd.split('> ')[1] ##contains the file prefix infos
output_file = cmd.split('>')[-1].strip()
output_file_m=output_file+'_m'
print(f"testtt: {output_file_m}")
cmd='python3 '+script_path+'/add_nonultra.py '+output_file+' 2.0 '+theta+' '+coal
os.system(cmd)

### For inferring netwroks from true Gene trees ####


seq_file=output_file.split('.txt')[0]+'.fasta'
msa_file=output_file.split('.txt')[0]+'_all_aln.fasta'


indelible_cmd='python3 '+script_path+'/create_control_indelible.py '+script_path+'ref_control.txt '+output_file_m+' '+depth
os.system(indelible_cmd)
cmd='indelible'
os.system(cmd)

## concatenating the fasta files##

cmd='mkdir tempfolder1'
os.system(cmd)
cmd='mv GTRout[0-9]*_TRUE.fas tempfolder1'
os.system(cmd)

## The order is important, first we are moving the TRUE fasta files so that they do not get included in the other ones

cmd='mkdir tempfolder2'
os.system(cmd)
cmd='mv GTRout[0-9]*.fas tempfolder2'
os.system(cmd)

cmd="cat tempfolder2/GTR*.fas > combined_GTRout.fas"
os.system(cmd)
cmd="cat tempfolder1/GTR*.fas > combined_GTRout_TRUE.fas"
os.system(cmd)

seq_file_oneliner=seq_file+'_oneliner'

concat_cmd='python3 '+script_path+'/concat_all_loci_from_fasta.py combined_GTRout.fas'+' '+seq_file_oneliner
os.system(concat_cmd)

concat_cmd='python3 '+script_path+'/concat_all_loci_from_fasta.py combined_GTRout_TRUE.fas'+' '+msa_file
os.system(concat_cmd)


'''

### For Estimated gene tree experiments #####


seq_gen_tree=output_file_m
#cmd='tail -n +4 '+output_file+' | grep -v // > '+seq_gen_tree
#os.system(cmd)
'''
num_tree=0
with open(output_file_m,'r') as outf:
    for line in outf:
        if(line!='\n'):
            num_tree+=1
#print("The number of trees:#########  ")        
#print('%s\n'%str(num_tree))

#seq_file=output_file.split('.txt')[0]+'.fasta'
#rd=random.randrange(12345, 999999, 15)
#print(seq_gen_tree)
'''

#seq_cmd='seq-gen -mGTR -r 1.2620 0.1401 0.2878 0.3577 0.3083 1.0 -f 0.3004 0.1913 0.1967 0.3115 -l 300 -s '+str(theta)+' '+seq_gen_tree+' > '+seq_file
#os.system(seq_cmd)



seq_file_oneliner=seq_file+'_oneliner'

convert_multiline_fasta_single_cmd = "awk '/^>/ {if (seq) print seq; print; seq=\"\" ; next} {seq=seq $0} END {print seq}' " + seq_file + " > " + seq_file_oneliner
os.system(convert_multiline_fasta_single_cmd)

concat_cmd='python3 '+script_path+'/concat_all_loci_from_fasta.py '+seq_file_oneliner+' '+msa_file
os.system(concat_cmd)
'''

estimated_gt_file=output_file+'_estimated'
cmd='rm '+estimated_gt_file
os.system(cmd)

#for t in range(1,num_tree+1)
for t in range(num_tree):
    #cmd='head -'+str((int(num_taxa)+1)*2*t)+' '+seq_file_oneliner+'|tail -'+str((int(num_taxa)+1)*2)+' > temp_seq.fasta'
    #os.system(cmd)

    cmd='FastTree -nt -gtr < tempfolder1/GTRout'+str(t)+'_TRUE.fas >> '+estimated_gt_file
    os.system(cmd)
  
    #cmd='rm temp_seq.fasta'
    #os.system(cmd)

cmd='rm -r tempfolder1 tempfolder2'
#os.system(cmd)

### For True gene trees #####
r_cmd='Rscript '+script_path+'/get_genetrees_one_step_rooting.r '+height+' '+num_taxa+' '+num_ret+' '+str(rep)+' '+theta+' '+'txt_m'
os.system(r_cmd)

new_genetree_file_true="rooted_genetrees_with_bl_"+height+"_"+num_taxa+"_"+num_ret+"_"+str(rep)+".txt_m"


### For Estimated gene tree experiments #####

r_cmd='Rscript '+script_path+'/get_genetrees_one_step_rooting.r '+height+' '+num_taxa+' '+num_ret+' '+str(rep)+' '+theta+' '+'txt_estimated'
os.system(r_cmd)

new_genetree_file_est="rooted_genetrees_with_bl_"+height+"_"+num_taxa+"_"+num_ret+"_"+str(rep)+".txt_estimated"

print("Calculating gene tree estimation errors....")
gt_error_cmd='python3 '+script_path+'/gt_estimation_error.py '+new_genetree_file_true+' '+new_genetree_file_est
os.system(gt_error_cmd)

print("Calculating glass distances for true gene trees....")
glass_dist_true_gt_cmd='python3 '+script_path+'/glass_distances_optimized.py '+new_genetree_file_true
os.system(glass_dist_true_gt_cmd)

print("Calculating glass distances for estimated gene trees....")
glass_dist_est_gt_cmd='python3 '+script_path+'/glass_distances_optimized.py '+new_genetree_file_est
os.system(glass_dist_est_gt_cmd)

num_it=60
out_net_t="ref_net.true"
glass_file_t="glass_matrix_"+new_genetree_file_true+".tsv"
yu_nakhleh_run_cmd='python3 '+script_path+'/run-yu-nakhleh.py '+glass_file_t+' '+str(num_it)+' '+num_ret+' '+out_net_t
os.system(yu_nakhleh_run_cmd)
 
out_net_e="ref_net.est"
glass_file_e="glass_matrix_"+new_genetree_file_est+".tsv"
yu_nakhleh_run_cmd='python3 '+script_path+'/run-yu-nakhleh.py '+glass_file_e+' '+str(num_it)+' '+num_ret+' '+out_net_e
#os.system(yu_nakhleh_run_cmd)


cmd='rm -r using_estgt'
os.system(cmd)

cmd='mkdir using_estgt'
os.system(cmd)

leave_one_out_true_cmd='python3 '+script_path+'/leave-one-out.py '+str(rep)+' '+out_net_t+' '+num_taxa+' '+glass_file_e+' '+'one-shot.txt_ref_true'
os.system(leave_one_out_true_cmd)

delta_error_cmd='python3 '+script_path+'/delta-error-2.py '+num_taxa+' '+str(rep)+' '+true_net+' '+out_net_t
os.system(delta_error_cmd)

leave_one_out_est_cmd='python3 '+script_path+'/leave-one-out.py '+str(rep)+' '+out_net_e+' '+num_taxa+' '+glass_file_e+' '+'one-shot.txt_ref_est'
#os.system(leave_one_out_est_cmd)

delta_error_cmd='python3 '+script_path+'/delta-error-2.py '+num_taxa+' '+str(rep)+' '+true_net+' '+out_net_e
#os.system(delta_error_cmd)

cmd='mv *_p_* one-shot* placement_errors* backbone_errors* delta_error* using_estgt'
os.system(cmd)

'''

leave_one_out_true_cmd='python3 '+script_path+'/leave-one-out.py '+str(rep)+' '+out_net_t+' '+num_taxa+' '+glass_file_t+' '+'one-shot.txt_ref_true'
os.system(leave_one_out_true_cmd)

delta_error_cmd='python3 '+script_path+'/delta-error-2.py '+num_taxa+' '+str(rep)+' '+true_net+' '+out_net_t
os.system(delta_error_cmd)


leave_one_out_est_cmd='python3 '+script_path+'/leave-one-out.py '+str(rep)+' '+out_net_e+' '+num_taxa+' '+glass_file_t+' '+'one-shot.txt_ref_est'
os.system(leave_one_out_est_cmd)

delta_error_cmd='python3 '+script_path+'/delta-error-2.py '+num_taxa+' '+str(rep)+' '+true_net+' '+out_net_e
os.system(delta_error_cmd)

cmd='rm -r using_tgt'
os.system(cmd)

cmd='mkdir using_tgt'
os.system(cmd)

cmd='mv one-shot* placement_errors* backbone_errors* delta_error* using_tgt'
os.system(cmd)
'''
cmd='rm *_p_*'
#os.system(cmd)

