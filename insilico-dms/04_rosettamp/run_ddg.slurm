#!/bin/bash
#SBATCH --job-name=ddg-promp
#SBATCH --partition=regular
#SBATCH --array=0-21
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=../logs/ddg_%A_%a.out
set -u
module load rosetta/3.14
DB=/stornext/System/data/software/rhel/9/base/structbio/rosetta/3.14/database
P=/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/insilico-dms/04_rosettamp
cd $P
N=$(wc -l < ddg_variants.tsv); CH=$(( (N + 21) / 22 ))
S=$(( SLURM_ARRAY_TASK_ID * CH + 1 )); E=$(( S + CH - 1 ))
OUT=$P/ddg_out/part_${SLURM_ARRAY_TASK_ID}.tsv
mkdir -p $P/ddg_out $P/ddg_tmp/${SLURM_ARRAY_TASK_ID}; : > $OUT
sed -n "${S},${E}p" ddg_variants.tsv | while IFS=$'\t' read -r blk lab p1 r1 p2 r2 obs; do
  W=$P/ddg_tmp/${SLURM_ARRAY_TASK_ID}
  rosetta_scripts.linuxgccrelease -in:file:s $P/promp_c21_dimer_mem.pdb \
    -parser:protocol $P/ddg_scan.xml -database $DB \
    -parser:script_vars muts=${p1}A,${p2}A,${p1}B,${p2}B \
      t1=${p1}A t2=${p2}A t3=${p1}B t4=${p2}B r1=$r1 r2=$r2 \
    -out:file:scorefile $W/s.sc -out:path:pdb $W -overwrite -mute all >/dev/null 2>&1
  sc=$(awk 'END{print $2}' $W/s.sc 2>/dev/null)
  echo -e "${blk}\t${lab}\t${sc}\t${obs}" >> $OUT
  rm -f $W/s.sc $W/*.pdb
done
