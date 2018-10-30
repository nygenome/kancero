
cd "$(dirname "$0")/gt"

export PATH=/nfs/sw/bcftools/bcftools-1.8/bin:/nfs/sw/bcftools/bcftools-1.8:/nfs/sw/htslib/htslib-1.9/lib:/nfs/sw/htslib/htslib-1.8/include:/nfs/sw/htslib/htslib-1.8/devel:/nfs/sw/htslib/htslib-1.9/htslib:/nfs/sw/htslib/htslib-1.8/bin:/nfs/sw/htslib/htslib-1.8:$PATH
export LD_LIBRARY_PATH=/nfs/sw/htslib/htslib-1.8/devel:/nfs/sw/htslib/htslib-1.8/lib:/nfs/sw/htslib/htslib-1.8
export HTSLIB_DIR=/nfs/sw/htslib/htslib-1.8

final_vcf="out/orig_gt_badname_out.vcf"
gt_badname="gt_badname.vcf"

/nfs/sw/bcftools/bcftools-1.8/bin/bcftools \
merge \
-r chr1 \
--force-samples \
--no-version \
-f PASS,SUPPORT \
-F x \
-m none \
-o ${final_vcf} \
-i called_by:join,num_callers:sum,MNV_ID:join,supported_by:join \
${gt_badname}.gz \
${gt_badname}.gz
# show results
echo ""
echo "prints incorrectly..."
grep -A 1 -B 1 "16759500_G_C" ${final_vcf}

final_vcf="out/gt_name_out.vcf"
gt_name="gt_name.vcf"

/nfs/sw/bcftools/bcftools-1.8/bin/bcftools \
merge \
-r chr1 \
--force-samples \
--no-version \
-f PASS,SUPPORT \
-F x \
-m none \
-o ${final_vcf} \
-i called_by:join,num_callers:sum,MNV_ID:join,supported_by:join \
${gt_name}.gz \
${gt_name}.gz
# show results
echo ""
echo "works..."
grep -A 1 -B 1 "16759500_G_C" ${final_vcf}

