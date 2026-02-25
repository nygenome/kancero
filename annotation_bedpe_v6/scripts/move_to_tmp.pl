#!/usr/bin/perl

use strict;
use warnings;
use Getopt::Long ;
use File::Glob ':glob' ;
use File::Basename ;
use File::Path;

my $project_dir = "";
my $out_dir = ""; # <proj_dir>/SVAnnotation directory 

GetOptions("project_dir|p=s" => \$project_dir,
	   "out_dir|o:s" => \$out_dir
    );


($project_dir ne "") or die "No project directory specified\n" ;
($out_dir ne "") or die "No out directory specified\n" ;


# at the end, move sv annotation directory to tmp folder for deletion
my $out_dir_name = basename($out_dir);
if (!-d "$project_dir/tmp/$out_dir_name") {
       mkpath("$project_dir/tmp/$out_dir_name");
}   
my $cmd="mv $out_dir/* $project_dir/tmp/$out_dir_name";
system($cmd);
$cmd="rmdir $out_dir";
system($cmd);
   
