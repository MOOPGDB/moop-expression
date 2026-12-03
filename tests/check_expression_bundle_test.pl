#!/usr/bin/env perl
# Tests for check_expression_bundle.pl: one good bundle, then one bundle per rule broken.
#   perl tests/check_expression_bundle_test.pl
use strict;
use warnings;
use File::Temp qw(tempdir);
use File::Path qw(make_path);
use File::Basename qw(dirname);

my $script = dirname(__FILE__) . '/../check_expression_bundle.pl';
my $dir = tempdir(CLEANUP => 1);
my ($passed, $failed) = (0, 0);

sub check {
  my ($ok, $name, $detail) = @_;
  if ($ok) { $passed++; return; }
  $failed++;
  print "FAIL: $name\n";
  print "      got: $detail\n" if defined $detail;
}

sub write_file {
  my ($file, $text) = @_;
  make_path(dirname($file));
  open my $fh, '>', $file or die "$file: $!";
  print $fh $text;
  close $fh;
}

## gene set: G1..G3 genes (root features), T1 a transcript
my $gs = "$dir/Org/ASM/GS";
write_file("$gs/features.tsv", "## Genus: X\nG1\tgene\t\t\tA\t\nG2\tgene\t\t\tB\t\nG3\tgene\t\t\tC\t\nT1\tmRNA\tG1\tgene\tA\t\n");

my %GOOD = (
  'experiment.json' => qq({"label": "Test (Lab)", "unit": "TPM", "access_level": "PUBLIC", "detect_threshold": 1}\n),
  'samples.tsv'     => "sample_id\tgroup\treplicate\nS1\ta\t1\nS2\ta\t2\n",
  'tpm.tsv'         => "gene_id\tS1\tS2\nG1\t500000.000\t250000.000\nG2\t500000.000\t750000.000\nG3\t0.000\t0.000\n",
  'counts.tsv'      => "gene_id\tS1\tS2\nG1\t10\t5\nG2\t10\t15\nG3\t0\t0\n",
  'qc.tsv'          => "sample_id\tpct_assigned\nS1\t50.0\nS2\t48.0\n",
);

sub make_bundle {
  my ($name, %changes) = @_;
  my %files = (%GOOD, %changes);
  foreach my $file (keys %files) {
    next unless defined $files{$file};
    write_file("$gs/expression/$name/$file", $files{$file});
  }
  return "$gs/expression/$name";
}

sub run_check {
  my ($bundle) = @_;
  my $output = `perl $script $bundle 2>&1`;
  return ($? >> 8, $output);
}

my ($status, $output) = run_check(make_bundle('good'));
check($status == 0 && $output =~ /^OK    good/m && $output !~ /ERROR|WARNING/, 'a good bundle passes', $output);
check($output =~ /2 samples, 3 rows, 3 of 3 genes have a row/, 'coverage is reported', $output);

my @cases = (
  ['1: experiment.json is not valid JSON', 'experiment.json' => "{label: x\n"],
  ['2: experiment.json has no label', 'experiment.json' => qq({"label": " ", "access_level": "PUBLIC"}\n)],
  ['3: tpm.tsv missing', 'tpm.tsv' => undef],
  ['4: samples.tsv missing', 'samples.tsv' => undef],
  ['5: samples.tsv header lacks group', 'samples.tsv' => "sample_id\tcondition\nS1\ta\nS2\ta\n"],
  ['6: samples.tsv names samples that are not tpm.tsv columns', 'samples.tsv' => "sample_id\tgroup\nS1\ta\nS2\ta\nS9\tb\n"],
  ['7: tpm.tsv columns not listed in samples.tsv', 'samples.tsv' => "sample_id\tgroup\nS1\ta\n"],
  ['8: tpm.tsv ids that are not genes', 'tpm.tsv' => "gene_id\tS1\tS2\nG1\t500000\t250000\nG2\t500000\t750000\nT1\t0\t0\n"],
  ['9: tpm.tsv header does not start with gene_id', 'tpm.tsv' => "S1\tS2\nG1\t500000\t250000\nG2\t500000\t750000\n"],
  ['9: tpm.tsv line 1 is a comment', 'tpm.tsv' => "# made by R\ngene_id\tS1\tS2\nG1\t1e6\t1e6\n"],
  ['10: tpm.tsv rows with quotes', 'tpm.tsv' => qq(gene_id\tS1\tS2\n"G1"\t500000\t250000\nG2\t500000\t750000\n)],
  ['11: tpm.tsv values not empty, NA or a non-negative number', 'tpm.tsv' => "gene_id\tS1\tS2\nG1\tNaN\t250000\nG2\t500000\t-1\n"],
  ['12: tpm.tsv rows with the wrong number of cells', 'tpm.tsv' => "gene_id\tS1\tS2\nG1\t500000\nG2\t500000\t750000\n"],
  ['13: tpm.tsv ids listed twice', 'tpm.tsv' => "gene_id\tS1\tS2\nG1\t500000\t250000\nG1\t500000\t750000\n"],
  ['15: detect_threshold is not a number', 'experiment.json' => qq({"label": "T", "access_level": "PUBLIC", "detect_threshold": "1"}\n)],
);
foreach my $case (@cases) {
  my ($expect, %changes) = @$case;
  (my $name = "e$expect") =~ s/[^A-Za-z0-9]+/_/g;
  my ($case_status, $case_output) = run_check(make_bundle(substr($name, 0, 40), %changes));
  (my $pattern = $expect) =~ s/^(\d+): //;
  my $rule = $1;
  check($case_status == 1 && $case_output =~ /ERROR   \Q$rule\E: \Q$pattern\E/, "rule $expect is an ERROR", $case_output);
}

## rule 14: compressed tpm
my $gz = make_bundle('gz', 'tpm.tsv' => undef);
write_file("$gz/tpm.tsv.gz", "x");
($status, $output) = run_check($gz);
check($status == 1 && $output =~ /ERROR   14:/, 'rule 14: a compressed tpm.tsv is an ERROR', $output);

my @warnings = (
  ['16', 'experiment.json' => qq({"label": "T"}\n)],
  ['18', 'samples.tsv' => "sample_id\tgroup\nS1\ta\nS2\t\n"],
  ['19', 'experiment.json' => qq({"label": "T", "access_level": "PUBLIC", "unit": "transcripts per million"}\n)],
  ['20', 'tpm.tsv' => "gene_id\tS1\tS2\nG2\t500000\t750000\nG1\t500000\t250000\n",
         'counts.tsv' => "gene_id\tS1\tS2\nG2\t10\t15\nG1\t10\t5\n"],
  ['21', 'counts.tsv' => undef],
  ['22', 'tpm.tsv' => "gene_id\tS1\tS2\nG1\t5\t250000\nG2\t5\t750000\nG3\t0\t0\n"],
  ['23', 'qc.tsv' => "sample_id\tpct_assigned\nS1\t50.0\nS2\t4.0\n"],
);
foreach my $case (@warnings) {
  my ($rule, %changes) = @$case;
  my ($case_status, $case_output) = run_check(make_bundle("w$rule", %changes));
  check($case_status == 0 && $case_output =~ /WARNING $rule:/ && $case_output !~ /ERROR /,
        "rule $rule is a WARNING and the exit is 0", $case_output);
}
## rule 22: a counted gene with TPM 0
($status, $output) = run_check(make_bundle('w22b', 'counts.tsv' => "gene_id\tS1\tS2\nG1\t10\t5\nG2\t10\t15\nG3\t0\t7\n"));
check($output =~ /WARNING 22: count and TPM disagree on zero: G3\/S2 count 7 tpm 0/ ? 0 : 1,
      'a count rounded to TPM 0.000 is not listed', $output);
($status, $output) = run_check(make_bundle('w22c', 'counts.tsv' => "gene_id\tS1\tS2\nG1\t0\t5\nG2\t10\t15\nG3\t0\t0\n"));
check($output =~ /WARNING 22: count and TPM disagree on zero: G1\/S1 count 0 tpm 500000/, 'count 0 with TPM > 0 is listed', $output);

## rule 22 applies to CPM too (counts / sample total x 1e6 also sums to a million)
($status, $output) = run_check(make_bundle('w22cpm', 'experiment.json' => qq({"label": "T", "unit": "CPM", "access_level": "PUBLIC"}\n),
  'tpm.tsv' => "gene_id\tS1\tS2\nG1\t5\t250000\nG2\t5\t750000\nG3\t0\t0\n"));
check($output =~ /WARNING 22: CPM column sum/, 'a CPM column not summing to a million is a rule 22 warning', $output);
($status, $output) = run_check(make_bundle('cpmok', 'experiment.json' => qq({"label": "T", "unit": "CPM", "access_level": "PUBLIC"}\n)));
check($status == 0 && $output !~ /WARNING/, 'a good CPM bundle passes', $output);

## rule 24: a time course whose `time` the site cannot read (group/stage mention a time) -> bars, warn
($status, $output) = run_check(make_bundle('w24', 'samples.tsv' => "sample_id\tgroup\treplicate\nS1\tgastrula (24hpf)\t1\nS2\tplanula (5dpf)\t1\n"));
check($status == 0 && $output =~ /WARNING 24: .*time.* 2 sample/, 'rule 24: times in group names but no time column is a WARNING', $output);
($status, $output) = run_check(make_bundle('w24b', 'samples.tsv' => "sample_id\tgroup\treplicate\ttime\nS1\tgastrula (24hpf)\t1\t24hpf\nS2\tplanula (5dpf)\t1\t5 days\n"));
check($output !~ /WARNING 24/, 'rule 24: readable times (24hpf, 5 days) are fine', $output);
($status, $output) = run_check(make_bundle('w24c', 'samples.tsv' => "sample_id\tgroup\treplicate\ttime\nS1\tgastrula (24hpf)\t1\t24\nS2\tadult female\t1\t\n"));
check($output =~ /WARNING 24: .*1 sample.*S1/ && $output !~ /S2/, 'rule 24: a bare number is unreadable; an adult with no time is not flagged', $output);
($status, $output) = run_check(make_bundle('w24d', 'samples.tsv' => "sample_id\tgroup\treplicate\ttime\nS1\tegg (-20min)\t1\t-20min\nS2\t0hpf\t1\t0min\n"));
check($output !~ /WARNING 24/, 'rule 24: minutes and a minus sign are readable', $output);

## --gene-set: every bundle; exit 1 when any has an error
($status, $output) = run_check("--gene-set $gs");
check($status == 1 && $output =~ /bundle\(s\): \d+ with errors/, '--gene-set checks every bundle and exits 1 on errors', $output);

print "$passed passed, $failed failed\n";
exit($failed ? 1 : 0);
