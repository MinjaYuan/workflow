#!/usr/bin/env perl
use strict;

die "perl $0 <tfam> <pheno.table> >pheno.emmax.table\n" unless @ARGV==2;
my $tfam = shift;
my $trait = shift;

my %trait;
open IN, $trait || die $!;
while(<IN>){
    chomp;
    next if /^\s*$/;
    my @t = split /\s+/;
    next if scalar(@t) != 2;
    # Check if the second column is numeric
    if($t[1] =~ /^-?[0-9]+(?:\.[0-9]*)?$/){
        $trait{$t[0]} = $t[1];
    } else {
        $trait{$t[0]} = "NA";
    }
}
close IN;

open FM, $tfam || die $!;
while(<FM>){
    chomp;
    next if /^\s*$/;
    my @t = split /\s+/;
    if(exists $trait{$t[0]}){
        print "$t[0]\t$t[0]\t$trait{$t[0]}\n";
    } else {
        print "$t[0]\t$t[0]\tNA\n";
    }
}
close FM;
