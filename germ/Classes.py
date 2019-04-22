#!/nfs/sw/python/python-2.7.10/bin/python
from scipy import stats
from math import log10

# used to be 2.7.8

def compute_phredQual(nor_ref, nor_alt, tum_ref, tum_alt, alt="greater"):
    obs = [[nor_ref, tum_ref],[nor_alt, tum_alt]]
    p_val = stats.fisher_exact(obs, alternative=alt)[1]
    if(p_val == 0.0):
    	p_val = 0.0000000001
    phred_scaled_p_val = str(round(abs(-10 * log10(p_val)),2))
    return phred_scaled_p_val

def get_percentile(array, vaf):
    if len(array) > 0:
    	return stats.percentileofscore(array, vaf)
    else:
	return "NA"

class BamFeatures:
	def __init__(self, prefix):
		self.prefix=prefix
		self.dp = 0
		self.uniq_pairs_dp = 0
		self.uniq_alt_cnt = 0
		self.uniq_ref_cnt = 0
		self.uniq_other_cnt = 0
		self.ref_cnt = 0
		self.alt_cnt = 0
		self.other_cnt = 0
		self.ref_fwd = 0
		self.ref_rev = 0
		self.alt_fwd = 0
		self.alt_rev = 0
		self.other_fwd = 0
		self.other_rev = 0
		self.ref_f1r2 = 0
		self.ref_f2r1 = 0
		self.alt_f1r2 = 0
		self.alt_f2r1 = 0
		self.other_f1r2 = 0
		self.other_f2r1 = 0
		self.ref_BQ = []
		self.alt_BQ = []
		self.other_BQ = []
		self.ref_MQ = []
		self.alt_MQ = []
		self.other_MQ = []
		self.ref_align_len = []
		self.alt_align_len = []
		self.other_align_len = []
		self.ref_pos_as_frac_read = []
		self.alt_pos_as_frac_read = []
		self.other_pos_as_frac_read = []
		self.ref_pos_as_frac_align = []
		self.alt_pos_as_frac_align = []
		self.other_pos_as_frac_align = []
		self.ref_frac_edit_dist = []
		self.alt_frac_edit_dist = []
		self.other_frac_edit_dist = []
		self.allels={}
		
	def get_header(self):
		prefix=self.prefix
		header=['dp','uniq_pairs_dp','ref_cnt','alt_cnt','VAF','other_cnt', 'uniq_ref_cnt', 'uniq_alt_cnt', 'uniq_VAF', 'uniq_other_cnt', 'ref_fwd','ref_rev','alt_fwd','alt_rev','read_strand_bias','ref_f1r2','ref_f2r1','alt_f1r2','alt_f2r1','frag_strand_bias']
		header+=['avg_ref_BQ','avg_alt_BQ','avg_ref_MQ','avg_alt_MQ','avg_ref_align_len','avg_alt_align_len','avg_ref_pos_as_frac_read','avg_alt_pos_as_frac_read','avg_ref_pos_as_frac_align','avg_alt_pos_as_frac_align']
		header+=['avg_ref_frac_edit_dist', 'avg_alt_frac_edit_dist', 'Alleles']
		#for al in self.allels.keys():
		#	header+= [str(al)]
		header = [prefix+"_"+ele for ele in header]
		return header
	
	def get_bamfeatures(self):
		def get_average(array):
			if len(array) == 0:
				return 0
			else:
				return str(round((sum(array))/float(len(array)),2))
		features=[]
		def get_median(lst):
			lst = sorted(lst)
			if len(lst) < 1:
				return 0
			if len(lst) %2 == 1:
				return str(round(lst[((len(lst)+1)/2)-1],2))
			else:
				return str(round(float(sum(lst[(len(lst)/2)-1:(len(lst)/2)+1]))/2.0,2))
		##nor_ref, nor_alt, tum_ref, tum_alt
		if self.dp == 0:
			VAF=0.0
		else:
			VAF=float(self.alt_cnt)/float(self.dp)
			#VAF=float(self.alt_cnt)/float(self.dp)
		if self.uniq_pairs_dp == 0:
			uniq_VAF=0.0
		else:
			uniq_VAF = self.uniq_alt_cnt/float(self.uniq_pairs_dp)
		
		read_strand_bias = compute_phredQual(self.ref_fwd, self.ref_rev, self.alt_fwd, self.alt_rev, alt="two-sided")
		frag_strand_bias = compute_phredQual(self.ref_f1r2, self.ref_f2r1, self.alt_f1r2, self.alt_f2r1, alt="two-sided")
		features += [self.dp, self.uniq_pairs_dp, self.ref_cnt, self.alt_cnt, VAF, self.other_cnt, self.uniq_ref_cnt, self.uniq_alt_cnt, uniq_VAF, self.uniq_other_cnt, self.ref_fwd, self.ref_rev, self.alt_fwd, self.alt_rev, read_strand_bias, self.ref_f1r2, self.ref_f2r1, self.alt_f1r2, self.alt_f2r1, frag_strand_bias]
		features += [get_average(self.ref_BQ), get_average(self.alt_BQ), get_average(self.ref_MQ), get_average(self.alt_MQ)]
		features += [get_average(self.ref_align_len), get_average(self.alt_align_len), get_average(self.ref_pos_as_frac_read), get_average(self.alt_pos_as_frac_read)]
		features += [get_average(self.ref_pos_as_frac_align), get_average(self.alt_pos_as_frac_align), get_average(self.ref_frac_edit_dist), get_average(self.alt_frac_edit_dist)]
		tmp_ft=""
		for alleles in self.allels.keys():
			tmp_ft+=alleles+":"+str(self.allels[alleles])+";"
			
		features += [tmp_ft]
		return features

class SomaticSNVIndelQC:
#     def __init__(self, chr, pos, id, ref, alt, flt, inf):
#         self.chr = chr
#         self.pos = pos
#         self.id = id
#         self.ref = ref
#         self.alt = alt
#         self.flt = flt
#         self.inf = inf
#         self.tumor = BamFeatures(prefix="T")
#         self.normal = BamFeatures(prefix="N")
        
    def __init__(self, chr, pos, id, ref, alt, flt, inf, vaf_arr):
        self.chr = chr
        self.pos = pos
        self.id = id
        self.ref = ref
        self.alt = alt
        self.flt = flt
        self.inf = inf
        self.tumor = BamFeatures(prefix="T")
        self.normal = BamFeatures(prefix="N")
        self.panel_of_normal_vafs = vaf_arr
        
    def print_header(self):
        header=['#Chr','Pos','ID','Ref','Alt','PhredQual', 'Filter', 'Info']
        header+=self.tumor.get_header()
        header+=self.normal.get_header()
        if self.panel_of_normal_vafs:
        	header+=["PanelOfNormals_VAF_Percentile"]
        return header
    def print_variant(self):
        arr=[self.chr, self.pos, self.id, self.ref, self.alt]
        arr.append(compute_phredQual(self.normal.ref_cnt, self.normal.alt_cnt, self.tumor.ref_cnt, self.tumor.alt_cnt))
        arr.append(self.flt)
        arr.append(self.inf)
        arr+=self.tumor.get_bamfeatures()
        arr+=self.normal.get_bamfeatures()
        if self.panel_of_normal_vafs:
        	if float(self.tumor.uniq_pairs_dp) == 0:
        		arr+=[get_percentile(self.panel_of_normal_vafs, 0)]
        	else:
        		arr+=[get_percentile(self.panel_of_normal_vafs, self.tumor.uniq_alt_cnt/float(self.tumor.uniq_pairs_dp))]
        return map(str,arr)


##########################################################################################
##########################################################################################
class SomaticSNVIndel:
    # def __init__(self, chr, pos, id, ref, alt):
#         self.chr = chr
#         self.pos = pos
#         self.id = id
#         self.ref = ref
#         self.alt = alt
#         self.tumor = AlleleCountFeatures(prefix="T")
#         self.normal = AlleleCountFeatures(prefix="N")
        
    def __init__(self, chr, pos, id, ref, alt, vaf_arr):
        self.chr = chr
        self.pos = pos
        self.id = id
        self.ref = ref
        self.alt = alt
        self.tumor = AlleleCountFeatures(prefix="T")
        self.normal = AlleleCountFeatures(prefix="N")
        self.panel_of_normal_vafs = vaf_arr
        
    def print_header(self):
        header=['#Chr','Pos','ID','Ref','Alt']
        header+=self.tumor.get_header()
        header+=self.normal.get_header()
        if self.panel_of_normal_vafs:
        	header+=["PanelOfNormals_VAF_Percentile"]
        return header
    def print_variant(self):
        arr=[self.chr, self.pos, self.id, self.ref, self.alt]
        arr+=self.tumor.get_bamfeatures()
        arr+=self.normal.get_bamfeatures()
        if self.panel_of_normal_vafs:
        	if float(self.tumor.uniq_pairs_dp) == 0:
        		arr+=[get_percentile(self.panel_of_normal_vafs, 0)]
        	else:
        		arr+=[get_percentile(self.panel_of_normal_vafs, self.tumor.uniq_alt_cnt/float(self.tumor.uniq_pairs_dp))]
        return map(str,arr)

class AlleleCountFeatures:
        def __init__(self, prefix):
			self.prefix=prefix
			self.dp = 0
			self.uniq_pairs_dp = 0
			self.uniq_alt_cnt = 0
			self.uniq_ref_cnt = 0
			self.uniq_other_cnt = 0
			self.ref_cnt = 0
			self.alt_cnt = 0
			self.other_cnt = 0
			self.allels={}

		
        def get_header(self):
                prefix=self.prefix
                header=['dp','uniq_pairs_dp','ref_cnt','alt_cnt','VAF','other_cnt', 'uniq_ref_cnt', 'uniq_alt_cnt', 'uniq_VAF', 'uniq_other_cnt', 'Alleles']
		header = [prefix+"_"+ele for ele in header]
		return header

        def get_bamfeatures(self):
                def get_average(array):
                        if len(array) == 0:
                                return 0
                        else:
                                return str(round((sum(array))/float(len(array)),2))
                features=[]
                def get_median(lst):
                        lst = sorted(lst)
                        if len(lst) < 1:
                                return 0
                        if len(lst) %2 == 1:
                                return str(round(lst[((len(lst)+1)/2)-1],2))
                        else:
                                return str(round(float(sum(lst[(len(lst)/2)-1:(len(lst)/2)+1]))/2.0,2))
                ##nor_ref, nor_alt, tum_ref, tum_alt
                if self.dp == 0:
                        VAF=0.0
                else:
                        VAF=float(self.alt_cnt)/float(self.dp)
                        #VAF=float(self.alt_cnt)/float(self.dp)
                if self.uniq_pairs_dp == 0:
                        uniq_VAF=0.0
                else:
                        uniq_VAF = self.uniq_alt_cnt/float(self.uniq_pairs_dp)
                features += [self.dp, self.uniq_pairs_dp, self.ref_cnt, self.alt_cnt, VAF, self.other_cnt, self.uniq_ref_cnt, self.uniq_alt_cnt, uniq_VAF, self.uniq_other_cnt]
		tmp_ft=""
		for alleles in self.allels.keys():
                        tmp_ft+=alleles+":"+str(self.allels[alleles])+";"
		features += [tmp_ft]
		return features

##########################################################################################
##########################################################################################
