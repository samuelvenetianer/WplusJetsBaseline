#!/bin/bash -l
#SBATCH -J new_cluster_test                         #job name
#SBATCH --time=00-12:00:00                      #requested time (DD-HH:MM:SS)
#SBATCH -p batch,preempt                        #running on "batch" or "preempt" partition, wherever resource is available first
#SBATCH -N 1                                    #1 nodes #for many shared-memory programs,please leave -N as 1.
#SBATCH -n 2                                    #2 tasks total and 1 cpu per task, that gives you 2 cpu cores for this job
#SBATCH --mem=2g                                #requesting 2GB of RAM total for the number of cpus you requested
#SBATCH --output=new_cluster_test.%j.%N.out                #saving standard output to file, %j=JOBID, %N=NodeName
#SBATCH --error=new_cluster_test.%j.%N.err                 #saving standard error to file, %j=JOBID, %N=NodeName
#SBATCH --mail-type=ALL                         #email options
#SBATCH --mail-user=sam.venetianer@tufts.edu  #please make sure to use your own Tufts email

source /cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/setup_env.sh
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/cluster/tufts/beaucheminlab/SoftwarePack26_NewCluster/Root_Pack/install/etc

make
echo "make complete!"

./MyPythia8Simul MyPythia8Simul_Main.cmnd -outroot new_cluster_test > new_cluster_test.txt
echo "done!"
