#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=350G
#SBATCH --time=24:00:00     # 7 days, 0 hrs
#SBATCH --error=raw.%J.errout15
#SBATCH --output=raw.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="metawrap"


module purge
module load R-bundle-CRAN/2025.10-foss-2025a


#analysis
#Rscript 16s.R
Rscript merge.R
#chmod +x mothur.sh

#bash mothur.sh

