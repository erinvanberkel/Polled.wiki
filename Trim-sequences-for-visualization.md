Samtools sort
````
#!/bin/bash
#SBATCH -J bam_sort_het
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#Sbatch --mem 16GB
#SBATCH -A ISAAC-UTK0204
#SBATCH -p campus
#SBATCH -q campus
#SBATCH -t 06:00:00

module load samtools/1.16.1-gcc
samtools sort 1792D-07-06_cp.bam -o 1792D-07-06_cp.sorted.bam
````
Samtools view
````
#!/bin/bash
#SBATCH -J samtoolsview_het
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#Sbatch --mem 4GnB
#SBATCH -A ISAAC-UTK0204
#SBATCH -p campus
#SBATCH -q campus
#SBATCH -t 06:00:00

module load samtools/1.16.1-gcc
samtools view -h -o filtered_1792D-11-15_cp.bam 1792D-11-15_cp.bam NC_037328.1:2129065-2729065
````
Index bam files
````
#!/bin/bash
#SBATCH -J bam_index
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#Sbatch --mem 4GB
#SBATCH -A ISAAC-UTK0204
#SBATCH -p campus
#SBATCH -q campus
#SBATCH -t 06:00:00

module load samtools/1.16.1-gcc
samtools index A1_polledlocus.realigned.bam
````

````
scp evanberk@login.isaac.utk.edu:/lustre/isaac/proj/UTK0204/evanberk/
````

