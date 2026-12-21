#!/bin/bash
#SBATCH -A vpgru
#SBATCH -J juicer_post
#SBATCH -o "jp-stdout.%j.%N"     # standard output, %j adds job number to output file name and %N adds the node name
#SBATCH -e "jp-stderr.%j.%N"
#SBATCH -c 32
#SBATCH -p ceres
#SBATCH -t 24:00:00
#SBATCH -N 1

# Usage: sbatch VPGRU-JuicerPost_TEMPLATE.slurm <ID STRING> <CONTIG FASTA> <LIFTOVER AGP> <REVIEW FILE>
# Requires yahs branch from here: https://github.com/zengxiaofei/yahs.git (details on why in VPGRU-YaHS_TEMPLATE.slurm),
#  installed as /project/vpgru/software/yahs-juicer

date

module load apptainer

# string prefix for output
JBAT_OUT=$1

# input files
# contig assembly
CTG_ASM=$2 # need a .fasta.fai for this as well
# Liftover AGP (*_scaffolds_final.agp) from initial Juicer step (eg in Yahs job)
LIFTOVER_AGP=$3
# review.assembly file output from JBAT (*.JBAT.review.assembly)
REVIEW=$4

# need branched version of yahs for juicer pre and post tools to avoid mistakes in coordinate scaling with JBAT review

echo -e "CMD: /project/vpgru/software/yahs-juicer/juicer post -o $JBAT_OUT.review $REVIEW $LIFTOVER_AGP $CTG_ASM"
/project/vpgru/software/yahs-juicer/juicer post -o $JBAT_OUT.review $REVIEW $LIFTOVER_AGP $CTG_ASM

echo -e "CMD: singularity exec /project/vpgru/software/NextflowSingularityLibrary/dmolik-gfastats.img gfastats $JBAT_OUT.review.FINAL.fa > $JBAT_OUT.review.FINAL.fa.stats"
singularity exec /project/vpgru/software/NextflowSingularityLibrary/dmolik-gfastats.img gfastats $JBAT_OUT.review.FINAL.fa > $JBAT_OUT.review.FINAL.fa.stats

date
