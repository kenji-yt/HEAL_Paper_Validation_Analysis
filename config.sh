# Paths used by the scripts of this repository. Edit them for your system.
# Scripts are run from the repository root, after loading this file:
#   set -a; source config.sh; set +a
# (set -a exports the variables, so the R scripts read the same values with Sys.getenv()).

# Simulations: the folder holding heal_runs/, heal_runs_frag/, heal_runs_noisc/, results_tri/ and eval/
SIM_DIR=/home/kyipto/scratch/BMC_simulations

# Real data: folders holding the HEAL runs
AKAM_DIR=/home/kyipto/scratch/BMC_re_analysis/akam         # A. kamchatica: rs7/ (chromosome-level) and frag/ (scaffold-level)
WHEAT_DIR=/home/kyipto/scratch/BMC_re_analysis/wheat
SUECICA_DIR=/home/kyipto/scratch/BMC_re_analysis/suecica

# syntenicHits folder of the GENESPACE run on the four A. kamchatica parental assemblies
# (chromosome-level and scaffold-level A. halleri and A. lyrata), used to match genes between reference sets
GENESPACE_ALL=/home/kyipto/scratch/akam_diff_assemblies_analysis/genespace_all_assemblies_good_input/snake-GENESPACE/results/genespace/run_dir/syntenicHits

# conda environment with healr 1.1.0 (here: the one HEAL created for its healr step)
HEALR_ENV=/home/kyipto/scratch/BMC_re_analysis/akam/frag/dna_HEAL/.snakemake/conda/4617a2378f5f491f47c4d0ef69d47401_

# Figures and tables written by the scripts
OUT_DIR=$PWD/output
