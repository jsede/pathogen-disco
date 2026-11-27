#!/bin/bash
# config_pathogen-disco.v1.3.1.sh

## Reads ($prj/reads/"$i"_1.fastq.gz & $prj/reads/"$i"_2.fastq.gz) and ID list ($prj/IDs.list) should be place inside the working project folder on scratch

## We are using the following versions of each tool
## python=3.11.9
## fastp=0.23.4
## samtools=1.6
## bowtie2=2.5.4
## kraken2=2.1.3
## krona=2.8.1
## megahit=1.2.9
## blast=2.17.0
## diamond=2.1.13
## sortmerna=4.3.6
## prinseq-plus-plus=1.2.4
## bbmap=39.01
## seqtk=1.5
## ncbi-amrfinderplus=4.0.3
## kallisto=0.50.1
## pigz=2.8
## parallel=20250822
## pandas=2.3.3
## matplotlib-base=3.9.4
## seaborn-base=0.13.2
## taxonkit=0.20.0
## prodigal=2.6.3

## Set project directory
prj=/scratch/on47/je1362/tmp/bats/bat_urine_air01/batch04

## Set database directory
db=/g/data/xb25/SiftDx
db2=/g/data/on47/backup-db

## Host genome for bowtie2 filtering
#host="Anser_anser"			#Version: bAnsAns1.hap1.1 (GCA_964211835.1) [Chr+ZW+Mito]
#host="Eolophus_roseicapilla"		#Version: ASM4020769v1 (GCA_040207695.1) [Unknown]
#host="Equus_caballus"			#Version: TB-T2T (GCA_041296265.1)[Chr+X+Mito]
#host="Felis_catus"			#Version: F.catus_OcraZ1_1.0 (GCA_051911835.1) [Chr+XY]
host="Homo_sapiens"			#Version: T2T-CHM13v2.0 (GCF_009914755.1) + IPD-IMGT-HLA (v3.55) + Mito (NC_012920.1) [Chr+XY+Mito+MHC]
#host="Nymphicus_hollandicus"		#Version: ASM982343v2 (GCA_009823435.2) [Unknown]
#host="Psittacula_echo"			#Version: bPsiEch3.1 (GCA_963264785.1) [Chr+Z+Mito]
#host="Pteropus_alecto"			#Version: ASM32557v1 (GCF_000325575.1) [Unknown]
#host="Rousettus_aegyptiacus"		#Version: mRouAeg1.p (GCF_014176215.11) [Unknown]
#host="Sus_scrofa"			#Version: Sscrofa11.1 (GCF_000003025.6) + IPD-MHC (v3.12) [Chr+XY+MHC]
#host="Trichoglossus_moluccanus"	#Version: ASM4105322v1 (GCA_041053225.1) [Unknown]

## Host sex chromosomes
#chrX="NC_010461.5"			#Version: Sscrofa11.1
#chrY="NC_010462.3"			#Version: Sscrofa11.1
chrX="NC_060947.1"			#Version: T2T-CHM13v2.0
chrY="NC_060948.1"			#Version: T2T-CHM13v2.0

## Define compute resources where m=GB t=CPU
m=384
t=24

## Define read length
r=150
