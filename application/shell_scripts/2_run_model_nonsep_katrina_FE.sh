#!/usr/bin/bash

#SBATCH -c 1 ## number of cores
#SBATCH -t 07-00:00 ## amount of time in D-HH:MM
#SBATCH -p fasse ## Partition to submit to 
#SBATCH --mem=150000 ## memory pool for all cores
#SBATCH -o out/log.stdout_er_%a ## STDOUT 
#SBATCH -e err/log.stderr_er_%a ## STDERR


cd /n/dominici_nsaph_l3/Lab/projects/tc-mortality-mtgp/

# source spack
. /n/dominici_nsaph_l3/Lab/projects/wildfires-hospitalizations-glm/spack/share/spack/setup-env.sh

# load spack packages
spack load r@4.3.0

# define arguments
TS=\"katrina\" # storm


R CMD BATCH --quiet --no-save --no-restore '--args TS='$TS'  ' 2_run_model_nonsep_FE.R shell_scripts/Rout/2_run_model_nonsep_${TS}_FE.Rout
