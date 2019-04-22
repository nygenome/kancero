#!/nfs/sw/python/python-2.7.10/bin/python

# Script to generate bamreadcount like features from tumor and normal bam files
####################################
# Version 1 (2017-06-22)
# Kanika Arora (karora@nygenome.org)
# Rashesh Sanghvi (rsanghvi@nygenome.org)
# New York Genome Center
####################################

import pysam
import sys
import argparse
import os
# from Bio import SeqIO
import imp
from Classes import *

# used to be python 2.7.8

class ArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        self.print_help(sys.stderr)
        self.exit(2, '\nERROR: %s\n\n' % (message))

parser = ArgumentParser(prog='parse_bam_generate_features', description='Parses bam file and generates features for positions in VCF file', epilog='', formatter_class=lambda prog: argparse.ArgumentDefaultsHelpFormatter(prog, max_help_position=100, width=150))
parser.add_argument('--tumor_bam', help='Tumor bam file to be parsed.', required=True)
parser.add_argument('--normal_bam', help='Normal bam file to be parsed.', required=True)
parser.add_argument('--vcf', help = 'SNV VCF file.')
#parser.add_argument('--input', help = 'SNV/Indel VCF or TXT file.', required=True)
parser.add_argument('--whitelist', help = 'Input whitelist file.', default=os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])),"Whitelist_Actionable_Variants_12-22-2016.txt"))
parser.add_argument('--output', help = 'Output txt file.', required=True)
parser.add_argument('--repository', help='pipelines/somatic repository.', default=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[0])))))
parser.add_argument('--reference', help='Reference genome FASTA file', default="/gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37.fasta")
parser.add_argument('--min_base_quality', help='Minimum base quality', default=10, type=int)
parser.add_argument('--min_mapping_quality', help='Minimum mapping quality', default=10, type=int)
parser.add_argument('--no_header', help='Do not add header line to output.', action='store_true')
parser.add_argument('--normal_counts_file', help='File with counts and VAF for whitelist position for panel of normals', default=os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])),"whitelist_panel_of_normals_counts.v1.txt"))
parser.add_argument('--qc', help='Output additional columns for alignment qc.', action='store_true')
parser.add_argument('--CA_panel', help='Running on CA panel sample.', action='store_true')
args=parser.parse_args()

TBAM=args.tumor_bam
NBAM=args.normal_bam
REF=args.reference

if args.CA_panel is True:
	VCF=args.whitelist
	PON=args.normal_counts_file
	print("Running CA Panel sample using Whitelist: {0}.".format(args.whitelist))
	print("Using {0} normals file.".format(args.normal_counts_file))
else:
	if args.vcf is None:
		print("ERROR: VCF file is required for Non CA panel samples. Cannot run.")
		sys.exit(1)
	else:
		VCF=args.vcf
	
OUT=args.output
REPOSITORY=args.repository
# REFERENCE=args.reference
# GenomeAccess = imp.load_source('/GenomeAccess',os.path.join(REPOSITORY,'util','GenomeAccess.py'))
# reference = GenomeAccess.openRef(REFERENCE)

### Check if files exist ###
def check_if_exists(file_or_dir_path, type="file"):
    if type=="file":
        if not os.path.isfile(file_or_dir_path):
            print("ERROR: Required file {0} does not exist. Cannot run.".format(file_or_dir_path))
            sys.exit(1)
    elif type=="directory":
        if not os.path.isdir(file_or_dir_path):
            print("ERROR: Required file {0} does not exist. Cannot run.".format(file_or_dir_path))
            sys.exit(1)
    else:
        if not os.path.exists(file_or_dir_path):
            print("ERROR: {0} does not exist. Cannot run.".format(file_or_dir_path))
            sys.exit(1)
check_if_exists(TBAM)
check_if_exists(NBAM)
check_if_exists(VCF)
if args.CA_panel is True:
	check_if_exists(PON)
check_if_exists(REPOSITORY,type="directory")
# check_if_exists(REFERENCE)

def parse_pileup(pileup, SNP, chr, pos, ref, alt, MIN_BQ=10, MIN_MQ=10):
	##read_names = dict()
	alt_read_names = dict()
	ref_read_names = dict()
	other_read_names = dict()
	Insertion = "False";
	Deletion = "False";
	#### Incorporating INDEL calling -rsanghvi#######
	if(len(ref) > 1 and len(alt)!=1):
		print("%i\t%s\t%s  This type of variants are currently Not supported." %(pos, ref, alt))
		return
	if(len(alt) > 1 and len(ref)!=1):
		print("%i\t%s\t%s  This type of variants are currently Not supported." %(pos, ref, alt))
		return
	if(len(ref) == 1 and len(alt)>1):
		Insertion = "True"
	if(len(ref) > 1 and len(alt)==1):
		Deletion = "True"
		#pos+=1     #### TO MATCH THE NEW BAMREADCOUNT

	og_alt=alt
	og_ref=ref
	#### Incorporating INDEL calling -rsanghvi#######
	for pileupcolumn in pileup:
		if pileupcolumn.pos != pos:
			continue
		for pileupread in pileupcolumn.pileups:
                        isDel = pileupread.is_del
                        isrefskip = pileupread.is_refskip
                        if isDel==1 or isrefskip==1:
                            continue
                        pos_in_read = pileupread.query_position
			BQ = pileupread.alignment.query_qualities[pos_in_read]
			MQ = pileupread.alignment.mapping_quality
			dup = pileupread.alignment.is_duplicate
			qc_fail = pileupread.alignment.is_qcfail
                        supp_check = pileupread.alignment.is_supplementary
			base = pileupread.alignment.query_sequence[pos_in_read]
			#print ('\tbase in read %s\t%s' %(pileupread.alignment.query_name, pileupread.alignment.query_sequence[pos_in_read]))
			alt_allele = base
			indel = pileupread.indel
			#isDel = pileupread.is_del    ##### Not working as per pysam documentation.
			#isrefskip = pileupread.is_refskip
			if BQ < MIN_BQ or MQ < MIN_MQ or dup is True or qc_fail is True or supp_check is True:
				continue
			align_start = pileupread.alignment.query_alignment_start
			align_end = pileupread.alignment.query_alignment_end
			align_len = pileupread.alignment.query_alignment_length
			proper_paired = pileupread.alignment.is_proper_pair
			read_name = pileupread.alignment.query_name
			read_length = pileupread.alignment.query_length
			pos_as_frac_read = min(read_length - pos_in_read - 1, pos_in_read)/(float(read_length)/2) ## if base is at center of read, this number will be 1, if base is at end of read, this number will be 0
			pos_as_frac_align = min(pos_in_read - align_start, align_end - pos_in_read - 1)/(float(align_len)/2) ## if base is at center of aligned part of the read, this number will be 1, if base is at end of alignment, this number will be 0
			cigtup=pileupread.alignment.cigartuples
			cig=pileupread.alignment.cigarstring
			NM = pileupread.alignment.get_tag('NM') ## gives edit distance.
			frac_edit_dist = NM/align_len
			SNP.dp+=1


			#### Incorporating INDEL calling -rsanghvi#######			
			if(Deletion == "True"):     #### TO MATCH THE NEW BAMREADCOUNT. The counts are being made from the first base in deletion and not from the Anchor position.
				#ref = og_ref[:1]
				ref = og_ref[:2]
				alt = "-"+og_ref
				base = pileupread.alignment.query_sequence[pos_in_read:pos_in_read+2]
				alt_allele = base
				
			if(Insertion == "True"):
				ref = og_ref
				alt = "+"+og_alt
				
			
			
			if isDel==1 and pileupread.alignment.get_overlap(pos-1,pos) ==0 :   #### TO MATCH THE NEW BAMREADCOUNT. Currently Counts them in the Dept but does not record their Allele. Case where there is deletion before current position.
				#SNP.dp-=1   As discussed with kanika on Jan 17 to count this reads in coverage depth
				continue
			elif isDel==1 :
				base = "-"
				alt_allele = "-"

			##Change the base sequence if there is an INDEL in the read. And count appropriately depending on what the force call mutation is.
			if indel < 0: 
				#base = pileupread.alignment.query_sequence[pos_in_read:pos_in_read+abs(indel)+1]
				base = "-"+pileupread.alignment.query_sequence[pos_in_read]+ReferenceFasta.fetch(reference=chr, start=pos+1, end=pos+abs(indel)+1) ### This represents the sequence that is deleted
				#base = "-"+ReferenceFasta.fetch(reference=chr, start=pos+1, end=pos+abs(indel)+1)
				alt_allele="-"+ReferenceFasta.fetch(reference=chr, start=pos+1, end=pos+abs(indel)+1)
				if(Deletion != "True"): ## If the force call mutation is not deletion, but the read has a deletion, we currently record the deletion in Allele information, but just check the position at hand for ref or alt base
					base = pileupread.alignment.query_sequence[pos_in_read]
					if SNP.allels.has_key(pileupread.alignment.query_sequence[pos_in_read]):
						SNP.allels[pileupread.alignment.query_sequence[pos_in_read]]+=1
					else:
						SNP.allels[pileupread.alignment.query_sequence[pos_in_read]]=1
			elif indel > 0: 
				base = "+"+pileupread.alignment.query_sequence[pos_in_read:pos_in_read+abs(indel)+1]   ### This represents the sequence after the exact insertion in the White list.
				alt_allele="+"+pileupread.alignment.query_sequence[pos_in_read+1:pos_in_read+abs(indel)+1]
				if(Insertion != "True"):  ## If the force call mutation is not insertion, but the read has an insertion, we currently record the deletion in Allele information, but just check the position at hand for ref or alt base
					base = pileupread.alignment.query_sequence[pos_in_read]
					if SNP.allels.has_key(pileupread.alignment.query_sequence[pos_in_read]):
						SNP.allels[pileupread.alignment.query_sequence[pos_in_read]]+=1
					else:
						SNP.allels[pileupread.alignment.query_sequence[pos_in_read]]=1
		
			#### Incorporating INDEL calling -rsanghvi#######
			
			
			if SNP.allels.has_key(alt_allele):
				SNP.allels[alt_allele]+=1
			else:
				SNP.allels[alt_allele]=1

			if base == ref:
				ref_read_names[read_name]=1
				SNP.ref_cnt+=1
				if args.qc is True:
					SNP.ref_BQ.append(BQ)
					SNP.ref_MQ.append(MQ)
					SNP.ref_align_len.append(align_len)
					SNP.ref_pos_as_frac_read.append(pos_as_frac_read)
					SNP.ref_pos_as_frac_align.append(pos_as_frac_align)
					SNP.ref_frac_edit_dist.append(frac_edit_dist)
					if pileupread.alignment.is_reverse is False:
						SNP.ref_fwd+=1
						if proper_paired is True:
							if pileupread.alignment.is_read1:
								SNP.ref_f1r2+=1
							else:
								SNP.ref_f2r1+=1
					else:
						SNP.ref_rev+=1
						if proper_paired is True:
							if pileupread.alignment.is_read1:
								SNP.ref_f2r1+=1
							else:
								SNP.ref_f1r2+=1
			elif base == alt:
				alt_read_names[read_name]=1
				SNP.alt_cnt+=1
				if args.qc is True:
					SNP.alt_BQ.append(BQ)
					SNP.alt_MQ.append(MQ)
					SNP.alt_align_len.append(align_len)
					SNP.alt_pos_as_frac_read.append(pos_as_frac_read)
					SNP.alt_pos_as_frac_align.append(pos_as_frac_align)
					SNP.alt_frac_edit_dist.append(frac_edit_dist)
					if pileupread.alignment.is_reverse is False:
						SNP.alt_fwd+=1
						if proper_paired is True:
							if pileupread.alignment.is_read1:
								SNP.alt_f1r2+=1
							else:
								SNP.alt_f2r1+=1
					else:
						SNP.alt_rev+=1
						if proper_paired is True:
							if pileupread.alignment.is_read1:
								SNP.alt_f2r1+=1
							else:
								SNP.alt_f1r2+=1
			else:
				other_read_names[read_name]=1
				SNP.other_cnt+=1
				if args.qc is True:
					SNP.other_BQ.append(BQ)
					SNP.other_MQ.append(MQ)
					SNP.other_align_len.append(align_len)
					SNP.other_pos_as_frac_read.append(pos_as_frac_read)
					SNP.other_pos_as_frac_align.append(pos_as_frac_align)
					SNP.other_frac_edit_dist.append(frac_edit_dist)
					if pileupread.alignment.is_reverse is False:
						SNP.other_fwd+=1
						if proper_paired is True:
							if pileupread.alignment.is_read1:
								SNP.other_f1r2+=1
							else:
								SNP.other_f2r1+=1
					else:
						SNP.other_rev+=1
						if proper_paired is True:
							if pileupread.alignment.is_read1:
								SNP.other_f2r1+=1
							else:
								SNP.other_f1r2+=1

	for key in ref_read_names.keys():
		if key in alt_read_names:
			del alt_read_names[key]
			del ref_read_names[key]
		if key in other_read_names:
			del other_read_names[key]
			del ref_read_names[key]
	for key in alt_read_names.keys():
		if key in other_read_names:
			del alt_read_names[key]
			del other_read_names[key]

	SNP.uniq_pairs_dp = len(alt_read_names.keys()) + len(ref_read_names.keys()) + len(other_read_names.keys())
	SNP.uniq_ref_cnt = len(ref_read_names.keys())
	SNP.uniq_alt_cnt = len(alt_read_names.keys())
	SNP.uniq_other_cnt = len(other_read_names.keys())
	return SNP

TumorSamFile=pysam.AlignmentFile(TBAM, "rb")
NormalSamFile=pysam.AlignmentFile(NBAM, "rb")
ReferenceFasta=pysam.FastaFile(REF)

if args.CA_panel is True:
	i = open(PON)
	pon_vaf_dict=dict()

	for line in i:
		line = line.strip()
		if line.startswith("#"):
			continue
		toks = line.split()
		#Chr	Pos	ID	Ref	Alt	Info	N_uniq_ref_cnt	N_uniq_alt_cnt	N_uniq_VAF	N_uniq_other_cnt
		if toks[2] not in pon_vaf_dict:
			pon_vaf_dict[toks[2]]=[]
		pon_vaf_dict[toks[2]]+=[float(toks[8])]
	i.close()

f = open(VCF)
o = open(OUT, "w")
seen_header=0
if args.no_header is True:
	seen_header=1
for line in f:
	line = line.strip()
	if line.startswith("#"):
		continue
	toks = line.split()
	
	if args.CA_panel is True and toks[2] in pon_vaf_dict:
		if args.qc is True:
			#variant=SomaticSNVIndelQC.CAPanel(toks[0],toks[1],toks[2],toks[3],toks[4],toks[6],toks[7], pon_vaf_dict[toks[2]])
			variant=SomaticSNVIndelQC(toks[0],toks[1],toks[2],toks[3],toks[4],toks[6],toks[7], pon_vaf_dict[toks[2]])
		else:
			variant=SomaticSNVIndel(toks[0],toks[1],toks[2],toks[3],toks[4], pon_vaf_dict[toks[2]])
	else:
		if args.qc is True:
			variant=SomaticSNVIndelQC(toks[0],toks[1],toks[2],toks[3],toks[4],toks[6],toks[7],[])
		else:
			variant=SomaticSNVIndel(toks[0],toks[1],toks[2],toks[3],toks[4],[])
# 	else:
# 		if args.qc is True:
# 			variant=SomaticSNVIndelQC(toks[0],toks[1],toks[2],toks[3],toks[4],toks[6],toks[7])
# 		else:
# 			variant=SomaticSNVIndel(toks[0],toks[1],toks[2],toks[3],toks[4])
		
	
	
	
	T_pileup=TumorSamFile.pileup(toks[0], int(toks[1])-1, int(toks[1]),max_depth=100000) #,stepper='all'
	variant.tumor=parse_pileup(T_pileup, variant.tumor, toks[0], int(toks[1])-1, toks[3], toks[4], MIN_BQ=args.min_base_quality, MIN_MQ=args.min_mapping_quality)
	N_pileup=NormalSamFile.pileup(toks[0], int(toks[1])-1, int(toks[1]),max_depth=100000)
	variant.normal=parse_pileup(N_pileup, variant.normal, toks[0], int(toks[1])-1, toks[3], toks[4], MIN_BQ=args.min_base_quality, MIN_MQ=args.min_mapping_quality)
	if seen_header==0:
		o.write("\t".join(variant.print_header())+"\n")
		seen_header=1
	o.write("\t".join(variant.print_variant())+"\n")
f.close()
o.close()
