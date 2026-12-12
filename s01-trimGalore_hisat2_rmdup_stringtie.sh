#!/bin/bash

# edited by 20240530: 
#    integrate step1-tirmGalore_hisat2_rmdup_stringtie.sh and step1-tirmGalore_hisat2_stringtie.sh
# bash ${script_dir}/step1-tirmGalore_hisat2_rmdup_stringtie.sh $project_dir $rawData_suffix $species $rmdup

# edited by 20241212: 加入single end的处理
# bash ${script_dir}/step1-tirmGalore_hisat2_rmdup_stringtie.sh $project_dir $rawData_suffix $species $rmdup $squencingType


projectPath=/mnt/dfc_data3/project/zhangyan/20260522_ZRK_RNAseq
rawData_suffix="_1.fq.gz"
species=mouse
rmdup=FALSE
sequencingType=PE


#projectPath=$1
#rawData_suffix=$2
#species=$3
#rmdup=$4
#sequencingType=$5

gatk=/mnt/dfc_data1/home/hobart/software/gatk/gatk-4.1.2.0/gatk
env_dir=/mnt/dfc_data1/home/zhangyan/software/anaconda3/bin

species=`echo $species | tr [:upper:] [:lower:]`
if [ $species == "mmu" -o $species == "mouse" ]
then
  refGtfPath=/mnt/dfc_data1/home/hobart/Ref/genome/gencode/mm10/vM21/gencode.vM21.annotation.gtf
  hisat2IndexPath=/mnt/dfc_data1/home/hobart/Ref/index/hisat2/gencode/mm10/vM21/gencode.vM21
  splicesitePath=/mnt/dfc_data1/home/hobart/Ref/genome/gencode/mm10/vM21/splicesites.txt
elif [ $species == "hsa" -o $species == "human" ]
then
  refGtfPath=/mnt/dfc_data1/home/hobart/Ref/genome/gencode/hg38/v31/gencode.v31.annotation.gtf
  hisat2IndexPath=/mnt/dfc_data1/home/hobart/Ref/index/hisat2/gencode/hg38/v31/gencode.v31
  splicesitePath=/mnt/dfc_data1/home/hobart/Ref/genome/gencode/hg38/v31/splicesites.txt
# elif [ $species == "rno" -o $species == "rat" ]
else
  echo "No reference of "$species'!'
fi


mkdir -p ${projectPath}/00-rawData/fastqc
mkdir -p ${projectPath}/01-trimGalore
mkdir -p ${projectPath}/01-trimGalore/fastqc
mkdir -p ${projectPath}/02-hisat2
mkdir -p ${projectPath}/03-stringtie
mkdir -p ${projectPath}/03-featureCounts

# sampleList=`ls ${projectPath}/00-rawData/ | grep $rawData_suffix`
sampleList=$(ls ${projectPath}/00-rawData/ | grep -v fastqc)
echo $sampleList

for file in ${sampleList[@]} 
do
  sample=${file%$rawData_suffix*}
  mkdir -p ${projectPath}/01-trimGalore/${sample}
  
  echo "##################################################################################"
  echo "##########################    "$sample"     #####################################"
  echo "                                                                                  "
  echo "                                                                                  "
  
  ################## fastqc
  echo "------------------ 00-fastqc -----------------------"
  # fastqc
  $env_dir/fastqc ${projectPath}/00-rawData/${sample}/${sample}${rawData_suffix} \
  -o ${projectPath}/00-rawData/fastqc -j $env_dir/java >> ${projectPath}/00-rawData/fastqc.log 
  
  if [ $sequencingType == "PE" ]
  then
    $env_dir/fastqc ${projectPath}/00-rawData/${sample}/${sample}${rawData_suffix/1/2} \
    -o ${projectPath}/00-rawData/fastqc -j $env_dir/java >> ${projectPath}/00-rawData/fastqc.log 
  fi
  # multiqc
  # $env_dir/multiqc ${projectPath}/00-rawData/fastqc -o ${projectPath}/00-rawData/fastqc


  ################## trim adaptor
  echo "------------------ 01-trimGalore ----------------------"
  # 双端测序数据
  if [ $sequencingType == "PE" ]
  then
    $env_dir/trim_galore -q 20 --phred33 --fastqc --stringency 1 --trim-n \
    --path_to_cutadapt /mnt/dfc_data1/home/zhangyan/software/anaconda3/bin/cutadapt \
    --paired ${projectPath}/00-rawData/${sample}/${sample}${rawData_suffix} \
             ${projectPath}/00-rawData/${sample}/${sample}${rawData_suffix/1/2} \
    --gzip -o ${projectPath}/01-trimGalore/${sample}
  fi
  
  # 单端测序
  if [ $sequencingType == "SE" ]
  then
    $env_dir/trim_galore -q 20 --phred33 --fastqc --stringency 3 --trim-n \
    --path_to_cutadapt /mnt/dfc_data1/home/zhangyan/software/anaconda3/bin/cutadapt \
    ${projectPath}/00-rawData/00-rawData/${sample}${rawData_suffix} \
    --gzip -o ${projectPath}/01-trimGalore/${sample}
  fi
  
  mv ${projectPath}/01-trimGalore/${sample}/*fastqc* -t ${projectPath}/01-trimGalore/fastqc
  #done
  # multiqc
  # $env_dir/multiqc ${projectPath}/01-trimGalore/fastqc -o ${projectPath}/01-trimGalore/fastqc


  ###############    HISAT2


  echo "------------------ 02-hisat2 ----------------------------------"
  mkdir -p ${projectPath}/02-hisat2/${sample}
  prefix=${rawData_suffix%.*.*}

  # paired
  if [ $sequencingType == "PE" ]
  then
    $env_dir/hisat2 -q -p 20 --known-splicesite-infile ${splicesitePath} \
       -t --dta \
       --summary-file ${projectPath}/02-hisat2/${sample}/${sample}.summary \
       -x ${hisat2IndexPath} \
       -1 ${projectPath}/01-trimGalore/${sample}/${sample}${prefix}"_val_1.fq.gz" \
       -2 ${projectPath}/01-trimGalore/${sample}/${sample}${prefix/1/2}"_val_2.fq.gz" \
       -S ${projectPath}/02-hisat2/${sample}/${sample}".sam" 
  fi
  
  # single
  if [ $sequencingType == "SE" ]
  then
    $env_dir/hisat2 -q -p 20 --known-splicesite-infile ${splicesitePath} \
       -t --dta \
       --summary-file ${projectPath}/02-hisat2/${sample}/${sample}.summary \
       -x ${hisat2IndexPath} \
       -U ${projectPath}/01-trimGalore/${sample}/${sample}${prefix}"_val_1.fq.gz" \
       -S ${projectPath}/02-hisat2/${sample}/${sample}".sam" 
  fi
  
  
  # sort bam files
  $env_dir/samtools sort -@ 20 ${projectPath}/02-hisat2/${sample}/${sample}".sam" \
       -o ${projectPath}/02-hisat2/${sample}/${sample}".sorted.bam"
  $env_dir/samtools flagstat ${projectPath}/02-hisat2/${sample}/${sample}.sorted.bam > ${projectPath}/02-hisat2/${sample}/${sample}.flagstat.log 

  
  ######### rmdup (optiona) + quanlification
  echo "------------------ 03-rmdup (optional) + quanlification ----------------------------------"
  rmdup=`echo $rmdup | tr [:upper:] [:lower:]`
  if [ $rmdup == "true" ]
  then
    #rm duplicate
    $gatk MarkDuplicates -I ${projectPath}/02-hisat2/${sample}/${sample}".sorted.bam" \
                       -O ${projectPath}/02-hisat2/${sample}/${sample}".sorted.rmdup.bam" \
                       -M ${projectPath}/02-hisat2/${sample}/${sample}".sorted.rmdup_metrics.txt" \
                       --REMOVE_DUPLICATES=true
    #quanlification
    mkdir -p ${projectPath}/03-stringtie/${sample}
    $env_dir/stringtie ${projectPath}/02-hisat2/${sample}/${sample}".sorted.rmdup.bam" \
         -o ${projectPath}/03-stringtie/${sample}/${sample}".gtf" \
         -p 20 -G ${refGtfPath} \
         -C ${projectPath}/03-stringtie/${sample}/${sample}".cov_refs" \
         -e -B -A ${projectPath}/03-stringtie/${sample}/${sample}".geneabudance.txt"   
  else
   $gatk MarkDuplicates -I ${projectPath}/02-hisat2/${sample}/${sample}".sorted.bam" \
                       -O ${projectPath}/02-hisat2/${sample}/${sample}".sorted.markDup.bam" \
                       -M ${projectPath}/02-hisat2/${sample}/${sample}".sorted.markDup_metrics.txt" 
  
    #quanlification
    mkdir -p ${projectPath}/03-stringtie/${sample}
    $env_dir/stringtie ${projectPath}/02-hisat2/${sample}/${sample}".sorted.bam" \
         -o ${projectPath}/03-stringtie/${sample}/${sample}".gtf" \
         -p 20 -G ${refGtfPath} \
         -C ${projectPath}/03-stringtie/${sample}/${sample}".cov_refs" \
         -e -B -A ${projectPath}/03-stringtie/${sample}/${sample}".geneabudance.txt"   
         
    # featureCounts
    mkdir -p ${projectPath}/03-featureCounts
    /mnt/dfc_data1/home/zhangyan/software/anaconda3/envs/RNAseq_pipeline/bin/featureCounts -T 10 \
              -p --countReadPairs -B -s 0 \
              -t exon \
              -g gene_name \
              -a ${refGtfPath} \
              -o ${projectPath}/03-featureCounts/${sample}_gene_counts.txt \
              ${projectPath}/02-hisat2/${sample}/${sample}".sorted.bam"    
  fi
  
  echo "##################################################################################"
  echo "                                                                                  "
  echo "                                                                                  "
  echo "                                                                                  "
  echo "                                                                                  "
  echo "                                                                                  "
done


# rawData multiqc
$env_dir/multiqc ${projectPath}/00-rawData/fastqc -o ${projectPath}/00-rawData/fastqc
  
# cleanDate multiqc
$env_dir/multiqc ${projectPath}/01-trimGalore/fastqc -o ${projectPath}/01-trimGalore/fastqc
