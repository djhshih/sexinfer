#/!bin/bash

infile=$1    # list of bam files 
fsuffix=_xy.vcf.gz
outdir=$(pwd)/xy-vcf

fasta_ref=$2

basepath="$( cd "$( dirname "${BASH_SOURCE[0]}" )/.." && pwd )"

mkdir -p $outdir
mkdir -p jobs

for fpath in $(cat $infile); do
	fbase=${fpath##*/}
	fstem=${fbase%.*}
	echo $fpath
	echo "$basepath/call-xy-snps.sh $fpath ${outdir}/${fstem}${fsuffix} $fasta_ref" > jobs/mpileup_${fstem}.sh
	bash jobs/mpileup_${fstem}.sh
done
