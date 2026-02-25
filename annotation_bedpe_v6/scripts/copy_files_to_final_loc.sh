#!/bin/bash

if [ $# -ne 9 ]; then
    echo ""
    echo "Usage: $0 SOMATIC_ANALYSIS_DIR ANNO_DIR TN_FILE WES CNV_TOOL_DIR" >&2 
    echo ""
    exit 1
fi

somatic_analysis_dir=$1
anno_dir=$2
tn=$3
wes=$4
cnv_tool_dir=$5
cnv_main=$6
cnv_supp=$7
sv_main=$8
sv_supp=$9

somatic_analysis_dir=${somatic_analysis_dir%/}
echo "Copying to $somatic_analysis_dir ..."

num=`grep -v "^#" $tn | wc -l | awk '{print $1}'`
for s in `seq 1 $num` ;
do
    tumor=`grep -v "^#" $tn | awk -v line=$s 'NR==line && !($1~/^#/) {print $1}'`
    normal=`grep -v "^#" $tn | awk -v line=$s 'NR==line && !($1~/^#/) {print $2}'`

	if [ $wes -eq 1 ]; then #Exomes
	    final_files=$somatic_analysis_dir/$tumor--$normal
	    anno_out_dir=$somatic_analysis_dir/$tumor--$normal/SVAnnotation # should already be created
	    if [ ! -d $anno_out_dir ]; then
		mkdir -p $anno_out_dir
	    fi
	    anno_out_dir_cnv=$somatic_analysis_dir/$tumor--$normal/SVAnnotation/CNV
	    if [ ! -d $anno_out_dir_cnv ]; then
		mkdir -p $anno_out_dir_cnv
	    fi
				
	    #CNV bed files
	    cat $cnv_main $anno_dir/CNV/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.main.bed  > $final_files/$tumor--$normal.cnv.annotated.v6.final.bed
	    cat $cnv_supp $anno_dir/CNV/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.gFeatures.supplemental.bed > $anno_out_dir_cnv/$tumor--$normal.cnv.annotated.v6.supplemental.bed

	    #Focal, largescale, per-gene log2 
	    cp $anno_dir/CNV/$tumor--$normal/qc/$tumor--$normal.cnv.genes.log2 $somatic_analysis_dir/$tumor--$normal/$cnv_tool_dir/

	else
	    final_files=$somatic_analysis_dir/$tumor--$normal
	    anno_out_dir=$somatic_analysis_dir/$tumor--$normal/SVAnnotation
	    if [ ! -d $anno_out_dir ]; then
		mkdir -p $anno_out_dir
	    fi
	    anno_out_dir_cnv=$somatic_analysis_dir/$tumor--$normal/SVAnnotation/CNV
	    if [ ! -d $anno_out_dir_cnv ]; then
		mkdir -p $anno_out_dir_cnv
	    fi

	    #CNV bed files
	    cat $cnv_main $anno_dir/CNV/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.main.bed > $final_files/$tumor--$normal.cnv.annotated.v6.final.bed
	    cat $cnv_supp  $anno_dir/CNV/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.gFeatures.supplemental.bed > $anno_out_dir_cnv/$tumor--$normal.cnv.annotated.v6.supplemental.bed

	    #Full and High-confidence set

	    cat $sv_main $anno_dir/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.splazers3.tumor.normal.bedpe > $final_files/$tumor--$normal.sv.annotated.v6.final.bedpe
	    cat $sv_main $anno_dir/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.splazers3.tumor.normal.somatic.main.bedpe > $final_files/$tumor--$normal.sv.annotated.v6.somatic.final.bedpe
	    cat $sv_supp  $anno_dir/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.supplemental.bedpe > $anno_out_dir/$tumor--$normal.sv.annotated.v6.somatic.supplemental.bedpe

	    cat $sv_main $anno_dir/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.splazers3.tumor.normal.somatic.high.conf.main.bedpe > $final_files/$tumor--$normal.sv.annotated.v6.somatic.high_confidence.final.bedpe
	    cat $sv_supp $anno_dir/$tumor--$normal/$tumor--$normal.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.high.conf.supplemental.bedpe > $anno_out_dir/$tumor--$normal.sv.annotated.v6.somatic.high_confidence.supplemental.bedpe

	    #Focal, largescale, per-gene log2
	    cp $anno_dir/CNV/$tumor--$normal/qc/$tumor--$normal.cnv.genes.log2 $somatic_analysis_dir/$tumor--$normal/$cnv_tool_dir/

	fi
done
