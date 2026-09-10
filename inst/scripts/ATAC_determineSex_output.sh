#!/bin/bash
#Ryan Corces 4/24/26
#ATAC_determineSex_output.sh
#	Script expects argument #1 of input to be a full path to a file containing the manifest of sexCount.txt files to count. In format <FullFilePath sexCounts.txt>
#	Script expects argument #3 of input to be a full path to the output file
#
#This script is meant to be used on the output of SGE-SLURM_ATAC_determineSexFromFrag.sh
#
#Usage: bash ATAC_determineSex_output.sh <Input_Manifest> <OutputFile>
#

MANIFEST=$1
OUTPUT=$2


if [ -z "$1" ]
	then
		echo -e "No Arguments Detected!"
		exit 1
elif [ -z "$2" ]
	then
		echo -e "No Output Directory supplied!"
		exit 1
fi

MANIFEST=$1

echo Manifest = $MANIFEST
echo Output = $OUTPUT

#collect summary stats
COUNTER=0;
#for each file in the input manifest, run QC metrics on the sorted, de-duped, filtered bam files
while read LINE
do
	COUNTS=$LINE
	PREFIX=`basename "$COUNTS" | sed 's/.sexCounts.txt//g'`
	echo Prefix = $PREFIX

	CHRY=`grep chrY $COUNTS | cut -f4 | awk '{s+=$1} END {print s}'`
	CHRX=`grep chrX $COUNTS | cut -f4 | awk '{s+=$1} END {print s}'`
	MALAT=`grep chr11 $COUNTS | cut -f4 | awk '{s+=$1} END {print s}'`
	YRATIO=`awk "BEGIN { print $CHRY/$MALAT }"`
	XRATIO=`awk "BEGIN { print $CHRX/$MALAT }"`
	DIFF=`awk "BEGIN { print $YRATIO-$XRATIO }"`
	XYRATIO=`awk "BEGIN { print ($CHRY+1)/($CHRX+1) }"`
	
	if [ $COUNTER -eq 0 ]
		then echo -e "Sample\tchrY\tchrX\tMalat\tYratio\tXratio\tDiff\tXYratio\tSex" >$OUTPUT
	fi
	
	if [ $(echo " $XYRATIO > 0.5 " | bc) -eq 1 ]
	then
		SEX="M"
	elif [ $(echo " $XYRATIO < 0.1 " | bc) -eq 1 ]
	then
		SEX="F"
	else
		SEX="unknown"
	fi
	
	echo -e "${PREFIX}\t${CHRY}\t${CHRX}\t${MALAT}\t${YRATIO}\t${XRATIO}\t${DIFF}\t${XYRATIO}\t${SEX}" >>$OUTPUT
	
	COUNTER=`expr $COUNTER + 1`
	:
done < $MANIFEST
echo "$COUNTER Files Processed"