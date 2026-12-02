#!/bin/bash
#SBATCH -A vpgru
#SBATCH --job-name="hifiasm_trio"
#SBATCH -N 1
#SBATCH -n 48
#SBATCH -p ceres
#SBATCH -t 3-00:00:00
#SBATCH -o "hfaT.%j.%N.stdout"           # standard out %j adds job number to outputfile name and %N adds the node
#SBATCH -e "hfaT.%j.%N.stderr"           #optional but it prints our standard error
#SBATCH --mail-user=david.luecke@usda.gov
#SBATCH --mail-type=START,END,FAIL               #will receive an email when job ends or fails

# USAGE: sbatch hifiasm_dualscaf.slurm OUTNAME "HIFI_READS*.fq.gz" "MAT_READS*.fq.gz" "PAT_READS*.fq.gz"
#   quote globs for reads

# location of yak install (executable is $SOFTWARE/yak/yak)
SOFTWARE="/project/vpgru/software"

date
module load hifiasm/0.25.0

OUTNAME=$1
HIFI_READS=$2
MAT_READS=$3
PAT_READS=$4

# kmer counting for parental reads
echo "Counting kmers for maternal reads"
echo "CMD: $SOFTWARE/yak/yak count -t48 -o $OUTNAME.mat.yak <(cat $MAT_READS)"
$SOFTWARE/yak/yak count -t48 -o $OUTNAME.mat.yak <(cat $MAT_READS)
echo "Counting kmers for paternal reads"
echo "CMD: $SOFTWARE/yak/yak count -t48 -o $OUTNAME.pat.yak <(cat $PAT_READS)"
$SOFTWARE/yak/yak count -t48 -o $OUTNAME.pat.yak <(cat $PAT_READS)

echo -e "Starting HiFiASM.\nCMD: hifiasm -o $OUTNAME -t 48 -1 $OUTNAME.mat.yak -2 $OUTNAME.pat.yak $HIFI_READS\n"
hifiasm -o $OUTNAME -t 48 -1 $OUTNAME.mat.yak -2 $OUTNAME.pat.yak $HIFI_READS
date

# # convert to fasta contigs https://hifiasm.readthedocs.io/en/latest/faq.html#how-do-i-get-contigs-in-fasta
# echo "HiFiASM finished. Converting GFA output to fasta."
# awk '/^S/{print ">"$2;print $3}' $OUTNAME.bp.p_ctg.gfa > $OUTNAME.bp.p_ctg.fa
# awk '/^S/{print ">"$2;print $3}' $OUTNAME.bp.hap1.p_ctg.gfa > $OUTNAME.bp.hap1.p_ctg.fa
# awk '/^S/{print ">"$2;print $3}' $OUTNAME.bp.hap2.p_ctg.gfa > $OUTNAME.bp.hap2.p_ctg.fa

echo "Finished"
date
