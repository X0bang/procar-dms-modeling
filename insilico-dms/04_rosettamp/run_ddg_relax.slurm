#!/bin/bash
#SBATCH --job-name=ddgrlx
#SBATCH --partition=regular
#SBATCH --array=0-49
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=../logs/ddgrlx_%A_%a.out
set -u
module load rosetta/3.14
DB=/stornext/System/data/software/rhel/9/base/structbio/rosetta/3.14/database
P=/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/insilico-dms/04_rosettamp
cd $P
N=$(wc -l < ddg_joblist.tsv); CH=$(( (N + 49) / 50 ))
S=$(( SLURM_ARRAY_TASK_ID * CH + 1 )); E=$(( S + CH - 1 ))
W=$P/rlx_tmp/${SLURM_ARRAY_TASK_ID}; OUT=$P/rlx_out/part_${SLURM_ARRAY_TASK_ID}.tsv
mkdir -p $W $P/rlx_out; : > $OUT
sed -n "${S},${E}p" ddg_joblist.tsv | while IFS=$'\t' read -r blk lab p1 r1 p2 r2 obs nstr; do
  rm -f $W/s.sc
  rosetta_scripts.linuxgccrelease -in:file:s $P/promp_c21_dimer_mem.pdb \
    -parser:protocol $P/ddg_relax.xml -database $DB -nstruct $nstr \
    -parser:script_vars muts=${p1}A,${p2}A,${p1}B,${p2}B \
      t1=${p1}A t2=${p2}A t3=${p1}B t4=${p2}B r1=$r1 r2=$r2 \
    -out:file:scorefile $W/s.sc -out:path:pdb $W -overwrite -mute all >/dev/null 2>&1
  # best (lowest) total_score across the nstruct decoys, plus its fa_rep
  read best rep < <(awk 'NR==2{for(i=1;i<=NF;i++){if($i=="total_score")t=i;if($i=="fa_rep")r=i};next}
                         NR>2 && $1=="SCORE:" {if(m==""||$t<m){m=$t;f=$r}} END{print m, f}' $W/s.sc)
  echo -e "${blk}\t${lab}\t${best}\t${rep}\t${obs}" >> $OUT
  rm -f $W/*.pdb $W/s.sc
done
