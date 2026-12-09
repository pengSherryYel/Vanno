#!/usr/bin/bash
#PBS -l walltime=24:00:00

cd $PBS_O_WORKDIR
#~/software/sratoolkit.3.4.1-ubuntu64/bin/prefetch SRR32969554 

#python ../annotation.py -i example.faa -k -v -p -v -r -b

export PATH=/home/peng.xue/software/miniconda3/bin:$PATH && source /home/peng.xue/software/miniconda3/etc/profile.d/conda.sh
conda activate mybase38_bio
python /home/peng.xue/script/Vanno/annotation.py -i ./example.faa -p -v -k -r -d /home/peng.xue/db/Vanno_db -t 10

