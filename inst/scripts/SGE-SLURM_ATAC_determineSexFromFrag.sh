#!/bin/bash
#Ryan Corces 4/24/26
#SGE-SLURM_ATAC_determineSexFromFrag.sh
#	Script expects argument #1 of input to be a full path to a file containing the manifest of bgzipped fragment files to count. In format <FullFilePath frag.tsv.gz>
#       It is in your best interest to have your fragment files tabix indexed. If an index file exists, this script will use it to greatly speed up performance and reduce memory requirements.
#	Script expects argument #2 of input to be a full path to the bed file to be used for read counting (probably $GITHUB/SharedScripts/BashScripts/SGE-SLURM/sexDeterminationPositions_hg38.bed)
#	Script expects argument #3 of input to be a full path to the output directory
#	Script expects argument #4 of input to be either "slurm", "sge", or "none". If no argument #3 supplied, defaults to "sge" but is required if you are providing argument 4.
#
#Usage: bash $GITHUB/SharedScripts/BashScripts/SGE-SLURM/SGE-SLURM_ATAC_determineSexFromFrag.sh <Input_Manifest> <regionFile> <output_dir>
#    Given an environment variable named GITHUB that points to a folder where the Corces Lab SharedScripts github repository is located
#    After running this program, you run SLURM_ATAC_determineSex_output.sh in order to predict the sex from the calculated regions
#
# NOTE - This script will automatically detect if your fragment file has an associated .tbi tabix index. If it does, it will use it
#        to quickly focus in on the regions of interest without having to load the entire fragment file into memory.
#
#*************************************************************************************************************
#	Script assumes that you have access to /wynton/group/corces/shared/tools/sge_tools/sge_run_command.sh
#*************************************************************************************************************
#Code applies to the following software versions:
#bedtools_2.26.0

MANIFEST=$1
REGIONS=$2
OUTDIR=$3
CLUSTER=$4

if [ -z "$1" ]
	then
		echo -e "No Arguments Detected!"
		exit 1
elif [ -z "$2" ]
	then
		echo -e "No Peak File supplied!"
		exit 1
elif [ -z "$3" ]
	then
		echo -e "No Output Directory supplied!"
		exit 1
elif [ -z "$4" ];
	then
		echo -e "No Cluster argument supplied! Defaulting to SGE submission."
		CLUSTER="sge"
fi

echo Predicting sex for all files...
echo Manifest = $MANIFEST
echo Regions = $REGIONS
echo OutputDir = $OUTDIR

mkdir -p $OUTDIR/logs

SUBMITTED=0;
SKIPPED=0;
TOTAL=0;
#for each file in the input manifest
while read FILE
do
	PREFIX=`basename "$FILE" | sed 's/.tsv.gz//g'`
	LOG=${PREFIX}.SEXCOUNTS.log

	echo Prefix = $PREFIX
	COUNTS=${PREFIX}.sexCounts.txt

	if [ -e $OUTDIR/$COUNTS ]
		then
			echo -e "SexCounts file already exists! Skipping ${PREFIX}"
			SKIPPED=`expr $SKIPPED + 1`	
		else
			echo -e "No SexCounts file found for ${PREFIX}. Submitting!"
			
			#if the fragment file is tabix indexed, then leverage that by pulling just the relevant regions and piping them into bedtools
			#otherwise just pipe in the fragment file using cat
			if [ -e ${FILE}.tbi ]
				then
					COMMAND="tabix $FILE -R $REGIONS |"
					MEM="16G"
				else
					COMMAND="cat $FILE |"
					MEM="64G"
			fi

			#append the base bedtools command to the prefix from above
			COMMAND="${COMMAND} bedtools coverage -counts -a $REGIONS -b - >${OUTDIR}/${COUNTS}"

			#SGE submission
			if [ $CLUSTER == "sge" ]; then
				COMMAND="module load bedtools2/2.31.1; module load htslib/1.23; ${COMMAND}"
				echo $COMMAND
				export SGE_COMMAND=$COMMAND
				#sge submission
				qsub -cwd -pe smp 1 -V -l mem_free=${MEM} -l h_rt=01:00:00 -N sexDet_${PREFIX} -o ${OUTDIR}/logs/${LOG} -e ${OUTDIR}/logs/${LOG} /wynton/group/corces/shared/tools/sge_tools/sge_run_command.sh
			elif [ $CLUSTER == "slurm" ]; then
				COMMAND="module load bedtools2/2.31.1; module load htslib/1.23; ${COMMAND}"
				echo $COMMAND
				#slurm submission
				sbatch --mem=25600 --cpus-per-task=1 --time=01:00:00 --partition=howchang,sfgf,normal --distribution=block --ntasks=1 --job-name=sexDet_${PREFIX} --output=${OUTDIR}/${LOG} --wrap="${COMMAND}" 
			elif [ $CLUSTER == "none" ]; then
				#non-cluster submission
				echo $COMMAND
				eval $COMMAND
			fi

			echo -e ""
			SUBMITTED=`expr $SUBMITTED + 1`
			sleep 1 # pause for 1 second so we don't overload the scheduler

	fi
	
	TOTAL=`expr $TOTAL + 1`
	:
done < $MANIFEST
echo "$SUBMITTED samples submitted. $SKIPPED samples skipped. $TOTAL total samples"
