#!/bin/bash

# submit_pathogen-disco.v1.3.1.sh
# Master submission script for Gadi (PBS Pro)

# 0. Define the absolute path to your config file with a unique namespace
DISCO_CONFIG_PATH="$(pwd)/config_pathogen-disco.v1.3.1.sh"

echo "Initializing Pathogen-Disco Pipeline Submission..."
echo "Using config: $DISCO_CONFIG_PATH"

# 1. Submit Step A (Filtering)
JOB_A=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" pathogen-disco.v1.3.1-A-filter.pbs)
echo "Submitted Step A (Filter): $JOB_A"

# 2. Submit Step B (Assembly) - Depends on A
JOB_B=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" -W depend=afterok:$JOB_A pathogen-disco.v1.3.1-B-assemble.pbs)
echo "Submitted Step B (Assemble): $JOB_B"

# 3. Submit Step C (BLAST) - Depends on B
JOB_C=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" -W depend=afterok:$JOB_B pathogen-disco.v1.3.1-C-blast.pbs)
echo "Submitted Step C (BLAST): $JOB_C"

# 4. Submit Step D (DIAMOND) - Depends on B
JOB_D=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" -W depend=afterok:$JOB_B pathogen-disco.v1.3.1-D-diamond.pbs)
echo "Submitted Step D (DIAMOND): $JOB_D"

# 5. Submit Step F (ORF-CDD) - Depends on B
JOB_F=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" -W depend=afterok:$JOB_B pathogen-disco.v1.3.1-F-orf-cdd.pbs)
echo "Submitted Step F (ORF-CDD): $JOB_F"

# 6. Submit Step E (Summary) - Depends on BOTH C and D finishing successfully
JOB_E=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" -W depend=afterok:$JOB_C:$JOB_D pathogen-disco.v1.3.1-E-summary.pbs)
echo "Submitted Step E (Summary): $JOB_E"

# 7. Submit Step X (Check sex) - Depends on B
JOB_X=$(qsub -V -v DISCO_CONFIG="$DISCO_CONFIG_PATH" -W depend=afterok:$JOB_B pathogen-disco.v1.3.1-X-check-sex.pbs)
echo "Submitted Step X (Check sex): $JOB_X"

echo "------------------------------------------------------"
echo "All jobs submitted! The scheduler will handle the rest."
echo "Use 'qstat -u \$USER' to monitor your queue."
