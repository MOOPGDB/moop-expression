#!/usr/bin/perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin;
use JSON::PP;

# count_expression_test.pl [path/to/count_expression.pl]
#
# Hermetic test of the counting step: a stand-in featureCounts (writes made-up counts by BAM name and
# -s setting) in a temp dir; asserts the per-sample strand rule, TPM from exon-union length, NA for a
# gene with no length, the qc/provenance files, reuse of earlier counts, and that hand notes survive.
# Exit 0 = all pass.
#
# Why the strand rule exists: the Nvec htseq counts of every stranded library assigned 3-7% of reads
# (2026-10-09); recounting MOLNG-1180 reverse-stranded gave 42-57% (2026-12-02).

my $script = shift // "$FindBin::Bin/../count_expression.pl";
my ($passed, $failed) = (0, 0);
sub check {
  my ($ok, $what, $detail) = @_;
  if ($ok) { $passed++; }
  else { $failed++; print "FAIL: $what\n" . (defined $detail ? "      got: $detail\n" : ''); }
}

my $dir = tempdir(CLEANUP => 1);
sub write_file {
  my ($path, $text) = @_;
  (my $parent = $path) =~ s{/[^/]+$}{};
  system('mkdir', '-p', $parent) == 0 or die "mkdir $parent\n";
  open my $fh, '>', $path or die "cant write $path: $!\n";
  print $fh $text;
  close $fh;
}
sub read_file {
  my ($path) = @_;
  open my $fh, '<', $path or return '';
  local $/;
  my $text = <$fh>;
  close $fh;
  return $text;
}
sub read_tsv {
  my ($path) = @_;
  my @lines = split /\n/, read_file($path);
  my @columns = split /\t/, shift(@lines) // '', -1;
  my %rows;
  foreach my $line (@lines) {
    my @cells = split /\t/, $line, -1;
    my %row;
    foreach my $index (0 .. $#columns) {
      $row{ $columns[$index] } = $cells[$index] // '';
    }
    $rows{ $cells[0] } = \%row;
  }
  return (\@columns, \%rows);
}

## A stand-in featureCounts. Counts per BAM kind (rev = reverse-stranded library, uns = unstranded,
## amb = neither clearly) and -s setting; 1000 reads per BAM; G0 has no exons (length 0).
my %FIXTURE = (
  rev => { 0 => [50, 100], 1 => [1, 2],   2 => [50, 100] },
  uns => { 0 => [100, 200], 1 => [50, 100], 2 => [50, 100] },
  amb => { 0 => [60, 120], 1 => [20, 40], 2 => [40, 80] },
);
my $fixture_json = encode_json(\%FIXTURE);
my $stub = "$dir/bin/featureCounts";
## the Perl running this test, not /usr/bin/perl (which may lack JSON::PP)
write_file($stub, <<"STUB");
#!$^X
use strict;
use warnings;
use JSON::PP;
my \$fixture = decode_json('$fixture_json');
if (\@ARGV && \$ARGV[0] eq '-v') { print STDERR "\\nfeatureCounts v9.9.9\\n\\n"; exit 0; }
open my \$calls, '>>', '$dir/calls.log' or die;
print \$calls "\@ARGV\\n";
close \$calls;
my (\$strand, \$out, \@bams);
my \$paired_mode = 0;
while (\@ARGV) {
  my \$arg = shift \@ARGV;
  if (\$arg eq '-p') { \$paired_mode = 1; }
  elsif (\$arg eq '--countReadPairs') { }
  elsif (\$arg eq '-s') { \$strand = shift \@ARGV; }
  elsif (\$arg eq '-o') { \$out = shift \@ARGV; }
  elsif (\$arg =~ /^-(?:T|a|t|g)\$/) { shift \@ARGV; }
  else { push \@bams, \$arg; }
}
## like featureCounts 2.0.2: a paired BAM (PAIRED in its path) needs -p, a single-end one refuses it
foreach my \$bam (\@bams) {
  my \$is_paired = \$bam =~ /PAIRED/ ? 1 : 0;
  if (\$is_paired && !\$paired_mode) { print STDERR "ERROR: Paired-end reads were detected in single-end read library : \$bam\n"; exit 255; }
  if (!\$is_paired && \$paired_mode) { print STDERR "ERROR: Single-end reads were detected in paired-end read library : \$bam\n"; exit 255; }
}
open my \$fh, '>', \$out or die;
print \$fh "# Program:featureCounts v9.9.9\\n";
print \$fh join("\\t", qw(Geneid Chr Start End Strand Length), \@bams), "\\n";
my \@rows = (['G2', 1000, 1], ['G1', 500, 0], ['G0', 0, undef]);
foreach my \$row (\@rows) {
  my \@cells;
  foreach my \$bam (\@bams) {
    my (\$kind) = \$bam =~ m{KIND_(rev|uns|amb)};
    push \@cells, defined \$row->[2] ? \$fixture->{\$kind}{\$strand}[ \$row->[2] ] : 0;
  }
  print \$fh join("\\t", \$row->[0], 'chr1', 1, 10, '+', \$row->[1], \@cells), "\\n";
}
close \$fh;
open my \$sh, '>', "\$out.summary" or die;
print \$sh join("\\t", 'Status', \@bams), "\\n";
my (\@assigned, \@unassigned);
foreach my \$bam (\@bams) {
  my (\$kind) = \$bam =~ m{KIND_(rev|uns|amb)};
  my \$n = \$fixture->{\$kind}{\$strand}[0] + \$fixture->{\$kind}{\$strand}[1];
  push \@assigned, \$n;
  push \@unassigned, 1000 - \$n;
}
print \$sh join("\\t", 'Assigned', \@assigned), "\\n";
print \$sh join("\\t", 'Unassigned_NoFeatures', \@unassigned), "\\n";
close \$sh;
STUB
chmod 0755, $stub;
write_file("$dir/genes.gtf", "chr1\tx\texon\t1\t10\t.\t+\t.\tgene_id \"G1\";\n");

## STAR folders: 1 = reverse library, 2 = unstranded library, 3 = ambiguous
foreach my $sample ([1, 'rev'], [2, 'uns'], [3, 'amb']) {
  my ($n, $kind) = @$sample;
  write_file("$dir/alignments/$n/$n.Aligned.sortedByCoord.out.bam", "bam");
  write_file("$dir/alignments/$n/$n.Log.out", "STAR version=2.7.3a\ngenomeDir      /genomes/X/     ~RE-DEFINED\n");
}
## the stub reads a BAM's library kind from KIND_<kind> in its path
foreach my $sample ([1, 'rev'], [2, 'uns'], [3, 'amb']) {
  my ($n, $kind) = @$sample;
  write_file("$dir/bams/KIND_$kind$n.bam", "bam");
}

sub run_count {
  my ($bundle, @args) = @_;
  (my $name = $bundle) =~ s{.*/}{};
  my $command = join(' ', 'perl', $script, "--bundle $bundle", "--gtf $dir/genes.gtf", "--work $dir/work/$name",
                     "--alignments $dir/alignments", "--featurecounts $stub", @args, '2>&1');
  my $output = `$command`;
  return ($? >> 8, $output);
}
sub calls {
  my @lines = split /\n/, read_file("$dir/calls.log");
  return scalar @lines;
}

# ---- a reverse and an unstranded library in one project, named by a bam column
my $bundle = "$dir/data/Org/Asm/GS/expression/EXP1";
write_file("$bundle/samples.tsv", "sample_id\tgroup\tbam\n"
  . "P.2\tb\t$dir/bams/KIND_uns2.bam\nP.1\ta\t$dir/bams/KIND_rev1.bam\n");
write_file("$bundle/provenance.json", encode_json({ notes => 'MM samples are male (expression data)', genes => 1 }));
my ($rc, $output) = run_count($bundle);
check($rc == 0, 'counts a mixed project', $output);
check(scalar($output =~ /MIXED library types/), 'mixed library types are reported', $output);
check(calls() == 3, 'featureCounts ran once per strand setting', calls());
check(-s "$dir/work/EXP1/fc_s2.txt" && !-e "$dir/data/Org/Asm/GS/expression_work", 'featureCounts output goes to --work only');

my ($qc_columns, $qc) = read_tsv("$bundle/qc.tsv");
check($qc->{'P.1'}{strandedness} eq 'reverse', 'reverse library detected', $qc->{'P.1'}{strandedness});
check($qc->{'P.2'}{strandedness} eq 'unstranded', 'unstranded library detected', $qc->{'P.2'}{strandedness});
check($qc->{'P.1'}{assigned_to_genes} == 150 && $qc->{'P.1'}{total_reads} == 1000, 'assigned and total reads',
      "$qc->{'P.1'}{assigned_to_genes} / $qc->{'P.1'}{total_reads}");
check($qc->{'P.1'}{pct_assigned_forward} eq '0.3' && $qc->{'P.1'}{pct_assigned_reverse} eq '15.0',
      'the evidence for each setting is in qc.tsv');
my $has_counter = 0;
foreach my $column (@$qc_columns) {
  $has_counter++ if $column eq 'Unassigned_NoFeatures';
}
check($has_counter == 1, "featureCounts' counters are qc columns");

my ($count_columns, $counts) = read_tsv("$bundle/counts.tsv");
check("@$count_columns" eq 'gene_id P.2 P.1', 'columns in samples.tsv order', "@$count_columns");
check(join(',', sort keys %$counts) eq 'G0,G1,G2', 'one row per gene');
check(read_file("$bundle/counts.tsv") =~ /^gene_id[^\n]*\nG0\t[^\n]*\nG1\t[^\n]*\nG2\t/, 'genes in byte order');
check($counts->{G2}{'P.1'} == 100 && $counts->{G2}{'P.2'} == 200, "each sample's counts come from its own setting",
      "$counts->{G2}{'P.1'} / $counts->{G2}{'P.2'}");
my (undef, $tpm) = read_tsv("$bundle/tpm.tsv");
check($tpm->{G1}{'P.1'} eq '500000.000' && $tpm->{G2}{'P.1'} eq '500000.000',
      'TPM = count / length, scaled to a million', "$tpm->{G1}{'P.1'} / $tpm->{G2}{'P.1'}");
check($tpm->{G0}{'P.1'} eq 'NA', 'a gene with no length has NA TPM', $tpm->{G0}{'P.1'});

my $provenance = decode_json(read_file("$bundle/provenance.json"));
check(($provenance->{notes} // '') eq 'MM samples are male (expression data)', 'hand notes in provenance.json are kept');
check($provenance->{genes} == 3, 'generated fields are replaced', $provenance->{genes});
check($provenance->{quantifier_version} eq '9.9.9', 'featureCounts version recorded', $provenance->{quantifier_version});
check($provenance->{aligner_version} eq '', 'no STAR facts invented for a BAM named outside a STAR folder',
      $provenance->{aligner_version});
check($provenance->{strandedness}{'P.1'} eq 'reverse', 'strand per sample recorded');
check(length($provenance->{annotation_gtf_md5}) == 32, 'GTF md5 recorded');

## a rerun with the same samples reuses the counts; --recount does not
($rc, $output) = run_count($bundle);
check($rc == 0 && calls() == 3, 'a rerun reuses the earlier counts', calls());
($rc, $output) = run_count($bundle, '--recount');
check($rc == 0 && calls() == 6, '--recount counts again', calls());

# ---- an ambiguous library stops the run; --strand decides it and the run warns
my $bundle2 = "$dir/data/Org/Asm/GS/expression/EXP2";
write_file("$bundle2/samples.tsv", "sample_id\tgroup\tbam\nQ.3\tc\t$dir/bams/KIND_amb3.bam\n");
($rc, $output) = run_count($bundle2);
check($rc != 0 && $output =~ /Cannot decide the strand/ && $output =~ /Q\.3/, 'an ambiguous sample stops the run', $output);
check(!-e "$bundle2/counts.tsv", 'nothing written when the strand is undecided');
($rc, $output) = run_count($bundle2, '--strand 2');
check($rc == 0, '--strand 2 decides it', $output);
check(scalar($output =~ /WARN Q\.3: --strand 2/), 'and says the counts do not clearly agree', $output);
my (undef, $qc2) = read_tsv("$bundle2/qc.tsv");
check($qc2->{'Q.3'}{strand_decided} eq 'given', 'qc.tsv says the strand was given, not measured');

# ---- sample ids <project>.<N> find STAR folder N's BAM
my $bundle3 = "$dir/data/Org/Asm/GS/expression/EXP3";
write_file("$bundle3/samples.tsv", "sample_id\tgroup\nR.9\tx\n");
($rc, $output) = run_count($bundle3);
check($rc != 0 && $output =~ m{no BAM at \Q$dir\E/alignments/9/9\.Aligned\.sortedByCoord\.out\.bam}, 'a missing BAM is named', $output);

# ---- a STAR folder's BAM: genome and STAR version from its Log.out
write_file("$dir/alignments_KIND_rev/5/5.Aligned.sortedByCoord.out.bam", "bam");
write_file("$dir/alignments_KIND_rev/5/5.Log.out", "STAR version=2.7.3a\ngenomeDir      /genomes/X/     ~RE-DEFINED\n");
my $bundle4 = "$dir/data/Org/Asm/GS/expression/EXP4";
write_file("$bundle4/samples.tsv", "sample_id\tgroup\nS.5\tx\n");
my $command4 = join(' ', 'perl', $script, "--bundle $bundle4", "--gtf $dir/genes.gtf", "--work $dir/work/EXP4",
                    "--alignments $dir/alignments_KIND_rev", "--featurecounts $stub", '2>&1');
my $output4 = `$command4`;
check($? == 0, 'counts a STAR-folder sample', $output4);
my $provenance4 = decode_json(read_file("$bundle4/provenance.json") || '{}');
check(($provenance4->{aligner_version} // '') eq '2.7.3a' && ($provenance4->{genome} // '') eq '/genomes/X/',
      'STAR version and genome from Log.out', ($provenance4->{aligner_version} // '') . ' / ' . ($provenance4->{genome} // ''));

# ---- paired-end BAMs (STAR given both mates): counted with -p --countReadPairs; a mix stops
write_file("$dir/bams/PAIRED_KIND_rev7.bam", "bam");
write_file("$dir/bams/PAIRED_KIND_rev8.bam", "bam");
my $bundle_p = "$dir/bundles/PAIRED";
write_file("$bundle_p/samples.tsv", "sample_id\tgroup\tbam\nR.7\tr\t$dir/bams/PAIRED_KIND_rev7.bam\nR.8\tr\t$dir/bams/PAIRED_KIND_rev8.bam\n");
my ($status_p, $output_p) = run_count($bundle_p);
check($status_p == 0, 'a paired-end bundle is counted', $output_p);
my $prov_p = -s "$bundle_p/provenance.json" ? decode_json(read_file("$bundle_p/provenance.json")) : {};
check(($prov_p->{library_layout} // '') =~ /^paired-end/, 'provenance says paired-end', $prov_p->{library_layout} // '');
check(($prov_p->{quantifier_params} // '') =~ /-p --countReadPairs/, 'provenance gives -p --countReadPairs', $prov_p->{quantifier_params} // '');
my $bundle_m = "$dir/bundles/MIXED";
write_file("$bundle_m/samples.tsv", "sample_id\tgroup\tbam\nM.7\tr\t$dir/bams/PAIRED_KIND_rev7.bam\nM.1\tr\t$dir/bams/KIND_rev1.bam\n");
my ($status_m, $output_m) = run_count($bundle_m);
check($status_m != 0 && $output_m =~ /mixes single-end and paired-end/, 'a bundle mixing single- and paired-end BAMs stops', $output_m);

# ---- unit CPM (experiment.json "unit": "CPM", e.g. 3' Tag-Seq): count / sample total x 1e6, no gene length
my $bundle_c = "$dir/bundles/CPM";
write_file("$bundle_c/samples.tsv", "sample_id\tgroup\tbam\nC.1\ta\t$dir/bams/KIND_rev1.bam\n");
write_file("$bundle_c/experiment.json", encode_json({ label => 'x', unit => 'CPM' }));
my ($status_c, $output_c) = run_count($bundle_c);
check($status_c == 0, 'a CPM bundle is counted', $output_c);
my (undef, $cpm) = read_tsv("$bundle_c/tpm.tsv");
check(($cpm->{G2}{'C.1'} // '') eq '666666.667' && ($cpm->{G1}{'C.1'} // '') eq '333333.333',
      'CPM = count / sample total x 1e6, not divided by length', ($cpm->{G2}{'C.1'} // '') . ' / ' . ($cpm->{G1}{'C.1'} // ''));
check(($cpm->{G0}{'C.1'} // '') eq '0.000', 'CPM needs no length: a gene with no exons is 0, not NA', $cpm->{G0}{'C.1'} // '');
my $prov_c = -s "$bundle_c/provenance.json" ? decode_json(read_file("$bundle_c/provenance.json")) : {};
check(($prov_c->{unit} // '') eq 'CPM' && ($prov_c->{cpm} // '') =~ /no gene length/ && !exists $prov_c->{tpm},
      'provenance says CPM and how', ($prov_c->{unit} // '') . ' / ' . ($prov_c->{cpm} // ''));
check(($provenance->{unit} // '') eq 'TPM', 'no unit in experiment.json = TPM', $provenance->{unit} // '');
check(decode_json(read_file("$bundle_c/experiment.json"))->{unit} eq 'CPM', 'experiment.json is not touched');

## a unit the script cannot compute stops before anything is written
my $bundle_u = "$dir/bundles/RPKM";
write_file("$bundle_u/samples.tsv", "sample_id\tgroup\tbam\nU.1\ta\t$dir/bams/KIND_rev1.bam\n");
write_file("$bundle_u/experiment.json", encode_json({ label => 'x', unit => 'RPKM' }));
my ($status_u, $output_u) = run_count($bundle_u);
check($status_u != 0 && $output_u =~ /unit 'RPKM'/ && !-e "$bundle_u/counts.tsv", 'an unknown unit stops the run', $output_u);

print "$passed passed, $failed failed\n";
exit($failed ? 1 : 0);
