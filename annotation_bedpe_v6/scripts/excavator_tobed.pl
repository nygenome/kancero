#!/usr/bin/perl
use strict;
use warnings;
use FileHandle;
use Getopt::Long;
use Pod::Usage;
use File::Basename;

if (@ARGV == 0) {pod2usage(-verbose => 0);}
my $opt = {
'sv' => undef,
'output_bed' => undef
};

my $result = GetOptions($opt,
'sv=s',
'output_bed=s') || pod2usage(-verbose => 0);

my $fh = new FileHandle;
my $fh_out = new FileHandle;
$fh->open("$opt->{'sv'}") || die "Cannot open file $opt->{'sv'} for reading\n";
$fh_out->open(">$opt->{'output_bed'}") || die "Cannot open file $opt->{'output_bed'} for reading\n";
#Chromosome      Position        Start   End     Log2R   SegMean
#1       762183  762097  762270  0.0156423529599287      0.0737986314636914
#1       861385  861281  861490  0.0763010374041163      0.0737986314636914
#1       865691  865591  865791  0.0512813980530659      0.0737986314636914
#1       866411  866325  866498  1.5218174659275 0.0737986314636914

my $first_line = `grep -v "^Chrom" $opt->{'sv'} 2> /dev/null | head -1`;
chomp $first_line;
my @tmp = split(/\t/, $first_line);
my $chr = $tmp[0];
my $start = $tmp[2];
my $end = $tmp[3];
my $seg_mean = $tmp[5];
my $final_end = $end;

print $fh_out "#chr\tstart\tend\ttype\tinfo\n";
while(<$fh>)
{
	next if ($_ =~ /^Chrom/);
	chomp;
	my @tmp = split(/\t/, $_);
	my $curr_chr = $tmp[0];
	my $curr_start = $tmp[2];
	my $curr_end = $tmp[3];
	my $curr_seg_mean = $tmp[5];

	while ($curr_seg_mean eq $seg_mean and $curr_chr eq $chr)
	{
		$final_end = $curr_end;
		if (eof($fh))
		{
			last;
		}
		my $next_line = <$fh>;
		chomp $next_line;
		my @tmp1 = split(/\t/, $next_line);
		$curr_chr = $tmp1[0];
		$curr_start = $tmp1[2];
		$curr_end = $tmp1[3];
		$curr_seg_mean = $tmp1[5];
	}
	if ($seg_mean < -0.235)
	{
		print $fh_out "$chr\t$start\t$final_end\tDEL\t$seg_mean\n";
	}
	elsif ($seg_mean > 0.2)
	{
		print $fh_out "$chr\t$start\t$final_end\tDUP\t$seg_mean\n";
	}
	else
	{
		print $fh_out "$chr\t$start\t$final_end\tNEU\t$seg_mean\n";
	}
	$chr = $curr_chr;
	$start = $curr_start;
	$end = $curr_end;
	$seg_mean = $curr_seg_mean;
	$final_end = $end;
}
$fh->close();
$fh_out->close();


=head1 NAME

excavator_tobed.pl - generates contiguous amplified/deleted/copy-neutral segments from Excavator's HSLM files 

=head1 SYNOPSIS

B<excavator_tobed.pl> B<-sv> B<-output_bed> 
