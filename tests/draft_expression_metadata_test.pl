#!/usr/bin/perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin;
use JSON::PP;

# draft_expression_metadata_test.pl [path/to/draft_expression_metadata.pl]
#
# Hermetic test of the expression metadata drafter: a made-up STAR folder, core report, track
# sheet, master description and ENA report in a temp dir; asserts who each sample is, where its
# descriptive fields come from, the display order and what review.tsv flags. Exit 0 = all pass.
#
# Why it exists: on 2026-10-21, 22 of 24 Nvec samples in two projects carried another sample's
# label because labels followed a list's order instead of the reads. The fixture reproduces that
# shift (track 1 holds ctrl-2's reads but the sheet calls it ctrl-1) and pins the fix.

my $script = shift // "$FindBin::Bin/../draft_expression_metadata.pl";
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
  my @rows;
  foreach my $line (@lines) {
    my @cells = split /\t/, $line, -1;
    my %row;
    foreach my $index (0 .. $#columns) {
      $row{ $columns[$index] } = $cells[$index] // '';
    }
    push @rows, \%row;
  }
  return @rows;
}
sub sample_ids {
  my (@rows) = @_;
  my @ids;
  foreach my $row (@rows) {
    push @ids, $row->{sample_id};
  }
  return "@ids";
}
sub star_log {
  my ($n, @files) = @_;
  write_file("$dir/alignments/$n/$n.Log.out",
    "STAR version=2.7.3a\nSTAR --readFilesIn " . join(',', @files) . " --genomeDir g\n"
    . 'readFilesIn                   ' . join(',', @files) . "        ~RE-DEFINED\n");
}
sub run_drafter {
  my (@args) = @_;
  my $command = join(' ', 'perl', $script, @args, '2>&1');
  my $output = `$command`;
  check($? == 0, "drafter runs: @args", $output);
  return $output;
}
sub run_drafter_fails {
  my (@args) = @_;
  my $command = join(' ', 'perl', $script, @args, '2>&1');
  my $output = `$command`;
  check($? != 0, "drafter refuses: @args", $output);
  return $output;
}

# ---- in-house project PROJX: reads in alphabetical index order, the sheet labels shifted
my $raw = "$dir/raw/PROJX/FLOWCELL";
star_log(1, "$raw/n_1_AAA.fastq.gz");                      # ctrl-2's reads, sheet says ctrl-1
star_log(2, "$raw/n_1_CCC.fastq.gz");                      # kd-1, labelled right
star_log(3, "$raw/n_1_GGG.fastq.gz");                      # ctrl-1's reads, sheet says ctrl-2
star_log(5, "$raw/n_1_TTT.fastq.gz");                      # a ChIP input: not in the bundle
star_log(7, "$dir/raw/OTHER/FC/n_1_AAA.fastq.gz");          # another project
mkdir "$dir/alignments/29_counts";                          # a rerun folder: not a sample
write_file("$raw/Sample_Report.csv",
  "output,order,sample name,illumina index\n"
  . "n_1_GGG.fastq.gz,PROJX,ctrl-1,GGG\nn_1_AAA.fastq.gz,PROJX,ctrl-2,AAA\n"
  . "n_1_CCC.fastq.gz,PROJX,kd-1,CCC\nn_1_TTT.fastq.gz,PROJX,input-1,TTT\n");
my @sheet_columns = qw(TRACK_ID NAME technique developmental-stage tissue condition accession ACCESS NGS_file source);
my @sheet_rows = (
  [qw(PROJX.1.pos.bw ctrl-1.pos RNASeq), 'planula', '', 'control-A', '', 'PUBLIC', 'n_1_GGG.fastq.gz', 'Lab X'],
  [qw(PROJX.1.neg.bw ctrl-1.neg RNASeq), 'planula', '', 'control-A', '', 'PUBLIC', 'n_1_GGG.fastq.gz', 'Lab X'],
  [qw(PROJX.2.pos.bw kd-1.pos RNASeq),   'planula', '', 'knockdown', '', 'PUBLIC', 'n_1_CCC.fastq.gz', 'Lab X'],
  [qw(PROJX.3.pos.bw ctrl-2.pos RNASeq), 'planula', '', 'control-B', '', 'PUBLIC', 'n_1_AAA.fastq.gz', 'Lab X'],
  [qw(PROJX.5.bw input-1 ChIPSeq),       'planula', '', 'input',     '', 'COLLABORATOR', '', 'Lab X'],
);
my $sheet = join("\t", @sheet_columns) . "\r\n";
foreach my $row (@sheet_rows) {
  $sheet .= join("\t", @$row) . "\r\n";
}
$sheet .= "# combo block\tignored\r\n##### Combo Tracks: Updated 2026\r\nPROJX.9.bw\tafter the end\r\n";
write_file("$dir/sheet.tsv", $sheet);
write_file("$dir/master.txt",
  "## Project: OTHER\n## Summary: not this one\n\n"
  . "## Project: PROJX\n## Source: Lab X\n## Summary: knockdown in planula\n## Citaion: PMID:123\n"
  . "## Experiment: A knockdown experiment\n$raw/n_1_AAA.fastq.gz\n");

## default --names sheet: the shifted sheet is refused, nothing written
my $refused = run_drafter_fails('--project PROJX', "--alignments $dir/alignments", "--sheet $dir/sheet.tsv",
                                "--out $dir/out_shift");
check(scalar($refused =~ /LABEL SHIFT/), 'a label shift stops the default (sheet) run', $refused);
check(scalar($refused =~ /PROJX\.1: the reads are 'ctrl-2'/) && scalar($refused =~ /PROJX\.3: the reads are 'ctrl-1'/),
      'both shifted samples are named', $refused);
check(!-e "$dir/out_shift/samples.tsv", 'nothing is written when a shift is found');

## --names core: the reads' names (the rule before 2026-12-02)
run_drafter('--project PROJX', "--alignments $dir/alignments", "--sheet $dir/sheet.tsv",
            "--master $dir/master.txt", "--out $dir/out_x", '--names core');
my @samples = read_tsv("$dir/out_x/samples.tsv");
my $ids = sample_ids(@samples);
check($ids eq 'PROJX.3 PROJX.1 PROJX.2', 'RNA samples only, ctrl group first (its describing row comes first), replicates in order', $ids);
my %by_id;
foreach my $sample (@samples) {
  $by_id{ $sample->{sample_id} } = $sample;
}
check(($by_id{'PROJX.1'}{name} // '') eq 'ctrl-2', 'sample 1 is named from its reads (core report), not the sheet', $by_id{'PROJX.1'}{name});
check(($by_id{'PROJX.1'}{name_source} // '') eq 'core_report', 'name source recorded');
check(($by_id{'PROJX.1'}{group} // '') eq 'ctrl' && ($by_id{'PROJX.1'}{replicate} // '') eq '2', 'ctrl-2 -> group ctrl, replicate 2');
check(($by_id{'PROJX.1'}{condition} // '') eq 'control-B', "sample 1's condition comes from the sheet row named ctrl-2", $by_id{'PROJX.1'}{condition});
check(($by_id{'PROJX.3'}{condition} // '') eq 'control-A', "sample 3's condition comes from the sheet row named ctrl-1", $by_id{'PROJX.3'}{condition});
check(($by_id{'PROJX.1'}{track_keys} // '') eq 'PROJX.1.pos.bw;PROJX.1.neg.bw', 'track files stay with the sample number', $by_id{'PROJX.1'}{track_keys});
check(($by_id{'PROJX.1'}{sheet_name} // '') eq 'ctrl-1', 'the sheet name is kept for comparison');

my @review = read_tsv("$dir/out_x/review.tsv");
my %checks;
foreach my $entry (@review) {
  $checks{"$entry->{sample_id} $entry->{check}"} = 1;
}
check($checks{'PROJX.1 sheet_name_differs'} && $checks{'PROJX.3 sheet_name_differs'}, 'both shifted samples are flagged');
check(!$checks{'PROJX.2 sheet_name_differs'}, 'the right label is not flagged');
check($checks{'PROJX.1 sheet_fastq_differs'}, "the sheet's FASTQ for track 1 is not what STAR aligned");
check($checks{'PROJX.5 skipped_not_rnaseq'}, 'the ChIP library is skipped and listed');
check(sample_ids(@review) !~ /PROJX\.9\b/ && !$by_id{'PROJX.9'}, 'rows after the Combo Tracks header are ignored');

my $experiment = decode_json(read_file("$dir/out_x/experiment.json"));
check($experiment->{label} eq 'Knockdown in planula (Lab X)', 'label from the master summary and lab', $experiment->{label});
check($experiment->{citation} eq 'PMID:123', 'a misspelt master key (Citaion) is still read', $experiment->{citation});
check($experiment->{access_level} eq 'PUBLIC', 'access level: the RNA samples agree on PUBLIC', $experiment->{access_level});
check(read_file("$dir/out_x/experiment.json") =~ /^\{\n  "label"/, 'experiment.json keys in the spec order');

## a person's edits are never overwritten
write_file("$dir/out_x/samples.tsv", "edited by hand\n");
my $output = run_drafter('--project PROJX', "--alignments $dir/alignments", "--sheet $dir/sheet.tsv", "--out $dir/out_x", '--names core');
check(read_file("$dir/out_x/samples.tsv") eq "edited by hand\n", 'an existing samples.tsv is left alone');
check(scalar($output =~ /nothing new/), 'and the run says so', $output);

# ---- public project PRJNA1: names from ENA, by the run accession in the FASTQ name
star_log(11, "$dir/raw/PRJNA1/SRR100.fastq.gz");
star_log(12, "$dir/raw/PRJNA1/SRR101.fastq.gz");
star_log(13, "$dir/raw/PRJNA1/SRR102.fastq.gz");
write_file("$dir/ena.tsv",
  "run_accession\tsample_accession\tsample_title\tstudy_title\tlibrary_strategy\n"
  . "SRR101\tSAMN2\tgastrula (24 hpf) replicate 1 (A study)\tA study\tRNA-Seq\n"
  . "SRR100\tSAMN1\tgastrula (24 hpf) replicate 2 (A study)\tA study\tRNA-Seq\n"
  . "SRR102\tSAMN3\tH3K4me3 gastrula (A study)\tA study\tChIP-Seq\n");
run_drafter('--project PRJNA1', "--alignments $dir/alignments", "--ena $dir/ena.tsv", "--out $dir/out_p");
my @public = read_tsv("$dir/out_p/samples.tsv");
my $public_ids = sample_ids(@public);
check($public_ids eq 'PRJNA1.12 PRJNA1.11', 'ENA ChIP-Seq run skipped; replicate 1 first', $public_ids);
check(($public[0]{group} // '') eq 'gastrula (24 hpf)' && ($public[0]{replicate} // '') eq '1',
      'ENA title -> group without the study title and replicate', "$public[0]{group} / $public[0]{replicate}");
check(($public[0]{biosample} // '') eq 'SAMN2' && ($public[0]{run_accession} // '') eq 'SRR101', 'run and biosample from ENA');
my $public_experiment = decode_json(read_file("$dir/out_p/experiment.json"));
check($public_experiment->{project_accession} eq 'PRJNA1', 'a BioProject id is the project accession');
check($public_experiment->{access_level} eq 'COLLABORATOR', 'no sheet: access defaults to COLLABORATOR', $public_experiment->{access_level});

# ---- in-house project PROJY: the sheet CORRECTS the core (MOLNG-1180 31/32/38, 2026-12-02), new columns
my $raw_y = "$dir/raw/PROJY/FC";
star_log(21, "$raw_y/s_2_1_AAA.fastq.gz", "$raw_y/s_3_1_AAA.fastq.gz");   # core: FemaleMesentery_MM1
star_log(22, "$raw_y/s_2_1_CCC.fastq.gz", "$raw_y/s_3_1_CCC.fastq.gz");   # core: FemaleMesentery_FM1
star_log(23, "$raw_y/s_2_1_GGG.fastq.gz");                                # not in the core report
write_file("$raw_y/Sample_Report.csv",
  "output,order,sample name\n"
  . "s_2_1_AAA.fastq.gz,PROJY,FemaleMesentery_MM1\ns_3_1_AAA.fastq.gz,PROJY,FemaleMesentery_MM1\n"
  . "s_2_1_CCC.fastq.gz,PROJY,FemaleMesentery_FM1\ns_3_1_CCC.fastq.gz,PROJY,FemaleMesentery_FM1\n");
write_file("$dir/sheet_y.tsv",
  join("\t", qw(TRACK_ID NAME technique stage sex time_point treatment tissue ACCESS bioproject NGS_file CATEGORY source experiment)) . "\n"
  . join("\t", 'PROJY.21.pos.bw', 'MaleMesentery_MM1.pos', 'RNASeq', 'adult', 'male', '', '', 'mesentery', 'PUBLIC', 'PRJNA9', 'everything, pasted', 'Gene Expression / Lab Y / Sex-specific expression', 'Lab Y', 'Find sex genes') . "\n"
  . join("\t", 'PROJY.22.pos.bw', 'FemaleMesentery_FM1.pos', 'RNASeq', 'adult', 'female', '72 hpf', 'shRNA x', 'mesentery', 'PUBLIC', 'PRJNA9', '', 'Gene Expression / Lab Y / Sex-specific expression', 'Lab Y', 'Find sex genes') . "\n"
  . join("\t", 'PROJY.23.pos.bw', 'Whole_1.pos', 'RNASeq', 'adult', '', '', '', '', 'PUBLIC', 'PRJNA9', '', 'Gene Expression / Lab Y / Sex-specific expression', 'Lab Y', 'Find sex genes') . "\n");
write_file("$dir/master_y.txt", "## Project: PROJY\n## Source: Lab Y xyz\n## Summary: a block copied from another project\n## Citaion: PMID:777\n");
run_drafter('--project PROJY', "--alignments $dir/alignments", "--sheet $dir/sheet_y.tsv", "--master $dir/master_y.txt",
            "--out $dir/out_y");
my %y;
foreach my $sample (read_tsv("$dir/out_y/samples.tsv")) {
  $y{ $sample->{sample_id} } = $sample;
}
check(($y{'PROJY.21'}{name} // '') eq 'MaleMesentery_MM1' && ($y{'PROJY.21'}{name_source} // '') eq 'sheet',
      "a corrected sheet name wins over the core's", "$y{'PROJY.21'}{name} / $y{'PROJY.21'}{name_source}");
check(($y{'PROJY.21'}{core_name} // '') eq 'FemaleMesentery_MM1', "the core's name is kept beside it", $y{'PROJY.21'}{core_name});
check(($y{'PROJY.21'}{sex} // '') eq 'male' && ($y{'PROJY.21'}{stage} // '') eq 'adult',
      'sex and stage from the renamed sheet columns', "$y{'PROJY.21'}{sex} / $y{'PROJY.21'}{stage}");
check(($y{'PROJY.22'}{time} // '') eq '72 hpf' && ($y{'PROJY.22'}{treatment} // '') eq 'shRNA x',
      'time_point -> time, treatment kept', "$y{'PROJY.22'}{time} / $y{'PROJY.22'}{treatment}");
check(($y{'PROJY.23'}{name} // '') eq 'Whole_1', 'a sample the core report does not list keeps its sheet name');
my %y_checks;
foreach my $entry (read_tsv("$dir/out_y/review.tsv")) {
  $y_checks{"$entry->{sample_id} $entry->{check}"} = 1;
}
check($y_checks{'PROJY.21 core_name_differs'}, 'the correction is listed for review');
check(!$y_checks{'PROJY.22 core_name_differs'}, 'an agreeing name is not listed');
check($y_checks{'PROJY.23 name_from_sheet_only'}, 'an unchecked name is listed');
check($y_checks{'PROJY.21 sheet_fastq_differs'}, 'a pasted NGS_file cell is listed, not trusted');
my $experiment_y = decode_json(read_file("$dir/out_y/experiment.json"));
check($experiment_y->{project_accession} eq 'PRJNA9', 'project accession from the sheet bioproject column', $experiment_y->{project_accession});
check($experiment_y->{label} eq 'Sex-specific expression (Lab Y)', 'label from the sheet CATEGORY and source, not a stale master block',
      $experiment_y->{label});
check($experiment_y->{summary} eq 'Find sex genes' && $experiment_y->{lab} eq 'Lab Y', 'summary and lab from the sheet',
      "$experiment_y->{summary} / $experiment_y->{lab}");
check($experiment_y->{citation} eq 'PMID:777', 'the master fills what the sheet leaves empty', $experiment_y->{citation});

# ---- a public project with a sheet: the SRR in the sheet checks each sample, not ENA's short title
write_file("$dir/sheet_p.tsv", join("\t", qw(TRACK_ID NAME technique accession)) . "\n"
  . join("\t", 'PRJNA1.11.bw', 'gastrula_rep1', 'RNASeq', 'SRR100') . "\n"
  . join("\t", 'PRJNA1.12.bw', 'gastrula_rep2', 'RNASeq', 'SRR101') . "\n");
run_drafter('--project PRJNA1', "--alignments $dir/alignments", "--ena $dir/ena.tsv", "--sheet $dir/sheet_p.tsv",
            "--out $dir/out_p2");
my %p2;
foreach my $sample (read_tsv("$dir/out_p2/samples.tsv")) {
  $p2{ $sample->{sample_id} } = $sample;
}
check(($p2{'PRJNA1.11'}{name} // '') eq 'gastrula_rep1' && ($p2{'PRJNA1.11'}{name_source} // '') eq 'sheet (run accession checked)',
      "a sheet name whose SRR matches the reads' run is verified", "$p2{'PRJNA1.11'}{name} / $p2{'PRJNA1.11'}{name_source}");
my %p2_checks;
foreach my $entry (read_tsv("$dir/out_p2/review.tsv")) {
  $p2_checks{"$entry->{sample_id} $entry->{check}"} = 1;
}
check(!$p2_checks{'PRJNA1.11 core_name_differs'} && !$p2_checks{'PRJNA1.11 name_from_sheet_only'},
      "ENA's differing title is not listed when the run accession matches");
write_file("$dir/sheet_p3.tsv", join("\t", qw(TRACK_ID NAME technique accession)) . "\n"
  . join("\t", 'PRJNA1.11.bw', 'gastrula_rep1', 'RNASeq', 'SRR101') . "\n"
  . join("\t", 'PRJNA1.12.bw', 'gastrula_rep2', 'RNASeq', 'SRR100') . "\n");
my $refused_p = run_drafter_fails('--project PRJNA1', "--alignments $dir/alignments", "--ena $dir/ena.tsv",
                                  "--sheet $dir/sheet_p3.tsv", "--out $dir/out_p3");
check(scalar($refused_p =~ /LABEL SHIFT/) && scalar($refused_p =~ /PRJNA1\.11: the reads are run SRR100; the sheet says this track is run SRR101/),
      'swapped run accessions stop the run', $refused_p);

# ---- a paired-end library aligned one read at a time (Smith WH_Bell, 2026-12-02)
my $raw_w = "$dir/raw/PROJW/FC";
star_log(41, "$raw_w/0h_A_ACG_L001_R1_001.fastq.gz", "$raw_w/0h_A_ACG_L001_R1_002.fastq.gz");   # R1 only: fine
star_log(42, "$raw_w/0h_A_ACG_L001_R2_001.fastq.gz", "$raw_w/0h_A_ACG_L001_R2_002.fastq.gz");   # its mate
star_log(43, "$raw_w/1h_A_GGT_L001_R1_001.fastq.gz", "$raw_w/1h_A_GGT_L001_R2_001.fastq.gz");   # mixed
write_file("$dir/alignments/44/44.Log.out", "STAR version=2.7.3a\n"
  . "readFilesIn    $raw_w/2h_A_TTA_L001_R1_001.fastq.gz   $raw_w/2h_A_TTA_L001_R2_001.fastq.gz     ~RE-DEFINED\n");   # a real pair
run_drafter('--project PROJW', "--alignments $dir/alignments", "--out $dir/out_w");
my %w_checks;
foreach my $entry (read_tsv("$dir/out_w/review.tsv")) {
  $w_checks{"$entry->{sample_id} $entry->{check}"} = 1;
}
check($w_checks{'PROJW.42 read2_only'}, 'a sample aligned from read-2 files only is listed');
check(!$w_checks{'PROJW.41 read2_only'}, 'its read-1 partner is not');
check($w_checks{'PROJW.43 read1_and_read2_mixed'}, 'read-1 and read-2 files aligned as single-end are listed');
check(!$w_checks{'PROJW.44 read1_and_read2_mixed'}, 'a properly paired alignment is not listed');

# ---- a two-part CATEGORY names only the lab: no "Lab Z (Lab Z)" title
my $raw_z = "$dir/raw/PROJZ/FC";
star_log(31, "$raw_z/SRR900.fastq.gz");
write_file("$dir/sheet_z.tsv", join("\t", qw(TRACK_ID NAME technique CATEGORY source summary)) . "\n"
  . join("\t", 'PROJZ.31.bw', 'adult_1', 'RNASeq', 'Gene Expression / Lab Z', 'Lab Z', 'adult polyps') . "\n");
run_drafter('--project PROJZ', "--alignments $dir/alignments", "--sheet $dir/sheet_z.tsv", "--out $dir/out_z");
my $experiment_z = decode_json(read_file("$dir/out_z/experiment.json"));
check($experiment_z->{label} eq 'Adult polyps (Lab Z)', 'a two-part CATEGORY falls back to the sheet summary', $experiment_z->{label});

print "$passed passed, $failed failed\n";
exit($failed ? 1 : 0);
