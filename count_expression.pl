#!/usr/bin/perl
# Count reads per gene for one expression bundle and write its matrices.
#
#   count_expression.pl --bundle <dir> --alignments <STAR dir> --gtf <annotation.gtf>
#       --work <dir> [--threads 8] [--strand auto|0|1|2] [--featurecounts featureCounts] [--recount]
#
#   --bundle      the experiment folder, .../<gene_set>/expression/<experiment>/, holding a samples.tsv
#                 (draft_expression_metadata.pl writes one). Its sample_id column says which samples
#                 are counted and in which order; sample <project>.<N> is the STAR folder <N>. An
#                 optional `bam` column names a sample's BAM instead.
#   --alignments  STAR output, one folder per sample: <dir>/<N>/<N>.Aligned.sortedByCoord.out.bam
#   --gtf         the gene set's annotation as GTF (exon lines with gene_id = the gene set's gene ids)
#   --work        where featureCounts output goes: a working folder, never the build data folder
#                 (make_bundle.sh uses COUNTS_WORK/<organism>/<assembly>/<gene_set>/<experiment>). Reused
#                 on a rerun when the samples, the GTF and the settings are unchanged; --recount counts again.
#   --strand      auto (default): decided per sample from the counts (below). 0/1/2 = featureCounts -s
#                 for every sample (unstranded / forward / reverse); auto's verdict is still reported.
#
# The contract is EXPRESSION_BUNDLE_SPEC.md, moop website repo. Writes into --bundle:
#   counts.tsv       raw counts, gene x sample, genes in byte order
#   tpm.tsv          values in the bundle's unit (experiment.json "unit"; absent = TPM), 3 decimals:
#                      TPM  from counts and exon-union gene length (featureCounts' Length column is the
#                           union of a gene's exons, the spec's length); NA where length is 0
#                      CPM  count / the sample's total gene count x 1e6, no length. For 3'-end libraries
#                           (3' Tag-Seq, QuantSeq, 10x pseudobulk): one read per molecule, whatever the
#                           gene's length, so dividing by length would rank long genes far too low.
#   qc.tsv           per sample: strand chosen, reads assigned, % assigned under each strand
#                    setting, and featureCounts' Unassigned_* counters for the chosen one
#   provenance.json  how it was made. A "notes" value already there is kept (hand-written notes,
#                    e.g. why a sample's name differs from the core report).
# samples.tsv and experiment.json are never touched.
#
# WHY STRAND IS MEASURED, NOT ASSUMED: the Nvec counts made with htseq-count assigned 3-7% of reads
# for every stranded library against ~40% for unstranded ones (2026-10-09). Recounted 2026-12-02
# (MOLNG-1180): reverse 42-57% vs forward 3% -- the old counts had used the wrong strand. A project
# can also mix library types (Technau _ss libraries), so each sample is decided on its own:
#   the larger of forward / reverse assignment is >= 3x the smaller -> stranded, that way round;
#   within 1.5x                                                     -> unstranded;
#   in between                                                      -> stop and ask for --strand.
# Every sample is counted all three ways (one featureCounts run per setting), so the evidence for
# each decision is in qc.tsv.
#
# Multimapping and multi-overlapping reads are not counted (featureCounts' default, as htseq-count's).
#
# LAYOUT: constants at file level, all work in main(), main(); is the last line (the file-scope
# trap, tests/check_perl_file_scope.pl).
use strict;
use warnings;
use Getopt::Long;
use JSON::PP;
use Digest::MD5;
use File::Basename qw(basename dirname);
use File::Path qw(make_path);
use POSIX qw(strftime);

## featureCounts -s values, in order, and what each is called in qc.tsv and provenance.json
my @STRANDS = (0, 1, 2);
my %STRAND_NAME = (0 => 'unstranded', 1 => 'forward', 2 => 'reverse');
## auto strand rule (see the header)
my $STRANDED_RATIO   = 3;
my $UNSTRANDED_RATIO = 1.5;
## units tpm.tsv can hold (experiment.json "unit"; absent = TPM)
my %UNITS = (TPM => 1, CPM => 1);
## a sample whose chosen setting assigns less than this share of its reads is flagged in qc.tsv
my $LOW_ASSIGNMENT = 0.10;
## featureCounts settings that every count uses; part of the reuse check
my @FC_FIXED = ('-t', 'exon', '-g', 'gene_id');
## added for paired-end BAMs (STAR given both mates): count each fragment once
my @FC_PAIRED = ('-p', '--countReadPairs');

sub main {
  my %opt = (threads => 8, strand => 'auto', featurecounts => 'featureCounts');
  GetOptions(\%opt, 'bundle=s', 'alignments=s', 'gtf=s', 'work=s', 'threads=i', 'strand=s',
             'featurecounts=s', 'recount') or die usage();
  die usage() unless $opt{bundle} && $opt{gtf} && $opt{work};
  die "--strand must be auto, 0, 1 or 2\n" unless $opt{strand} =~ /^(auto|0|1|2)$/;
  die "No GTF at $opt{gtf}\n" unless -s $opt{gtf};
  my $bundle = $opt{bundle};
  $bundle =~ s{/+$}{};
  my $experiment = basename($bundle);
  my $work = $opt{work};

  ## the unit is the bundle's own (the site reads the same field), decided before any counting
  my $experiment_json = read_json_if_present("$bundle/experiment.json");
  my $unit = $experiment_json->{unit} // 'TPM';
  die "$bundle/experiment.json: unit '$unit' cannot be computed from counts (TPM or CPM)\n" unless $UNITS{$unit};

  my @samples = read_samples("$bundle/samples.tsv", $opt{alignments});
  make_path($work) unless -d $work;

  my %fc;
  foreach my $strand (@STRANDS) {
    $fc{$strand} = run_featurecounts(\%opt, $work, $strand, \@samples);
  }

  my $lengths = $fc{0}{lengths};
  my @genes = sort keys %$lengths;
  die "featureCounts found no genes in $opt{gtf}\n" unless @genes;

  ## strand per sample
  my (@problems, %chosen_count);
  foreach my $sample (@samples) {
    my %share;
    foreach my $strand (@STRANDS) {
      my $summary = $fc{$strand}{summary}{ $sample->{bam} };
      $share{$strand} = $summary->{_total} ? $summary->{Assigned} / $summary->{_total} : 0;
    }
    $sample->{share} = \%share;
    my $auto = auto_strand(\%share);
    $sample->{auto} = $auto;
    if ($opt{strand} eq 'auto') {
      if (!defined $auto) {
        push @problems, sprintf("%s: forward %.1f%%, reverse %.1f%% assigned -- neither clearly stranded nor unstranded",
                                $sample->{id}, 100 * $share{1}, 100 * $share{2});
        next;
      }
      $sample->{strand} = $auto;
    } else {
      $sample->{strand} = $opt{strand};
      if (!defined $auto || $auto != $opt{strand}) {
        printf STDERR "WARN %s: --strand %s (%s), but the counts look %s\n", $sample->{id}, $opt{strand},
          $STRAND_NAME{ $opt{strand} }, defined $auto ? $STRAND_NAME{$auto} : 'ambiguous';
      }
    }
    my $summary = $fc{ $sample->{strand} }{summary}{ $sample->{bam} };
    die "$sample->{id}: no read was assigned to a gene; cannot compute $unit\n" unless $summary->{Assigned};
    $chosen_count{ $sample->{strand} }++;
  }
  if (@problems) {
    die "Cannot decide the strand of " . scalar(@problems) . " sample(s); rerun with --strand 0|1|2:\n"
      . indented_lines(\@problems);
  }

  ## matrices
  my @ids;
  foreach my $sample (@samples) {
    push @ids, $sample->{id};
  }
  my $counts_text = join("\t", 'gene_id', @ids) . "\n";
  my $tpm_text    = $counts_text;
  ## per-sample denominator: TPM sums count/length over genes with a length; CPM sums the counts
  my %rate_total;
  foreach my $sample (@samples) {
    my $counts = $fc{ $sample->{strand} }{counts}{ $sample->{bam} };
    my $total = 0;
    foreach my $gene (@genes) {
      if ($unit eq 'CPM') {
        $total += $counts->{$gene};
      } elsif ($lengths->{$gene} > 0) {
        $total += $counts->{$gene} / $lengths->{$gene};
      }
    }
    $rate_total{ $sample->{id} } = $total;
  }
  my $no_length = 0;
  foreach my $gene (@genes) {
    my (@count_cells, @tpm_cells);
    my $length = $lengths->{$gene};
    $no_length++ unless $length > 0;
    foreach my $sample (@samples) {
      my $count = $fc{ $sample->{strand} }{counts}{ $sample->{bam} }{$gene};
      push @count_cells, $count;
      if ($unit eq 'CPM') {
        push @tpm_cells, sprintf('%.3f', $count / $rate_total{ $sample->{id} } * 1e6);
      } else {
        push @tpm_cells, $length > 0
          ? sprintf('%.3f', $count / $length / $rate_total{ $sample->{id} } * 1e6)
          : 'NA';
      }
    }
    $counts_text .= join("\t", $gene, @count_cells) . "\n";
    $tpm_text    .= join("\t", $gene, @tpm_cells) . "\n";
  }

  ## qc
  my @counters;
  {
    my %seen;
    foreach my $sample (@samples) {
      foreach my $status (@{ $fc{ $sample->{strand} }{statuses} }) {
        push @counters, $status unless $status eq 'Assigned' || $seen{$status}++;
      }
    }
  }
  my $qc_text = join("\t", qw(sample_id strandedness strand_decided assigned_to_genes total_reads pct_assigned
                              pct_assigned_unstranded pct_assigned_forward pct_assigned_reverse low_assignment),
                     @counters) . "\n";
  foreach my $sample (@samples) {
    my $summary = $fc{ $sample->{strand} }{summary}{ $sample->{bam} };
    my $share = $sample->{share};
    my @cells = ($sample->{id}, $STRAND_NAME{ $sample->{strand} }, $opt{strand} eq 'auto' ? 'auto' : 'given',
                 $summary->{Assigned}, $summary->{_total}, pct($share->{ $sample->{strand} }),
                 pct($share->{0}), pct($share->{1}), pct($share->{2}),
                 $share->{ $sample->{strand} } < $LOW_ASSIGNMENT ? 'yes' : '');
    foreach my $counter (@counters) {
      push @cells, $summary->{$counter} // 0;
    }
    $qc_text .= join("\t", @cells) . "\n";
  }

  ## provenance
  my $old = read_json_if_present("$bundle/provenance.json");
  my %strandedness;
  foreach my $sample (@samples) {
    $strandedness{ $sample->{id} } = $STRAND_NAME{ $sample->{strand} };
  }
  my $star = star_facts($samples[0]);
  my $provenance = {
    genome              => $star->{genome},
    annotation_gtf      => $opt{gtf},
    annotation_gtf_md5  => md5_of($opt{gtf}),
    aligner             => 'STAR',
    aligner_version     => $star->{version},
    quantifier          => 'featureCounts',
    quantifier_version  => featurecounts_version($opt{featurecounts}),
    quantifier_params   => join(' ', 'featureCounts', @FC_FIXED, ($fc{0}{layout} eq 'paired' ? @FC_PAIRED : ()),
                                '-s <per sample>')
                           . ' (multimapping and multi-overlapping reads not counted)',
    library_layout      => $fc{0}{layout} eq 'paired' ? 'paired-end: counts are fragments (read pairs)' : 'single-end: counts are reads',
    strandedness        => \%strandedness,
    strand_rule         => $opt{strand} eq 'auto'
                           ? "auto per sample: stranded when forward/reverse assignment differ >= ${STRANDED_RATIO}x, "
                             . "unstranded within ${UNSTRANDED_RATIO}x (qc.tsv has the shares)"
                           : "given: -s $opt{strand} for every sample",
    unit                => $unit,
    samples             => scalar(@samples),
    genes               => scalar(@genes),
    genes_without_length => $no_length,
    run_by              => $ENV{USER} // '',
    run_date            => strftime('%Y-%m-%d', localtime),
    script              => 'count_expression.pl',
  };
  if ($unit eq 'CPM') {
    $provenance->{cpm} = "counts / the sample's total gene count, x 1e6 (no gene length: one read per molecule in a 3'-end library)";
  } else {
    $provenance->{tpm} = 'counts / exon-union gene length (featureCounts Length), scaled to 1e6 per sample';
  }
  $provenance->{notes} = $old->{notes} if defined $old->{notes};
  my $json = JSON::PP->new->canonical->pretty;

  write_file("$bundle/counts.tsv", $counts_text);
  write_file("$bundle/tpm.tsv", $tpm_text);
  write_file("$bundle/qc.tsv", $qc_text);
  write_file("$bundle/provenance.json", $json->encode($provenance));

  my @strand_parts;
  foreach my $strand (sort keys %chosen_count) {
    push @strand_parts, "$STRAND_NAME{$strand} $chosen_count{$strand}";
  }
  my $low = 0;
  foreach my $sample (@samples) {
    $low++ if $sample->{share}{ $sample->{strand} } < $LOW_ASSIGNMENT;
  }
  printf STDERR "%s: %d samples x %d genes; strand: %s%s%s\n", $experiment, scalar(@samples), scalar(@genes),
    join(', ', @strand_parts), (keys %chosen_count > 1 ? ' (MIXED library types)' : ''),
    ($low ? "; $low sample(s) below " . (100 * $LOW_ASSIGNMENT) . '% assigned (qc.tsv low_assignment)' : '');
  print STDERR "wrote counts.tsv, tpm.tsv, qc.tsv, provenance.json in $bundle\n";
}

sub usage {
  return "Usage: $0 --bundle <experiment dir with samples.tsv> --alignments <STAR dir> --gtf <file.gtf> "
       . "--work <dir> [--threads 8] [--strand auto|0|1|2] [--featurecounts path] [--recount]\n";
}

## samples.tsv -> [{ id, bam }], in file order.
sub read_samples {
  my ($file, $alignments) = @_;
  open my $fh, '<', $file or die "Cannot read $file: $! (draft it first: draft_expression_metadata.pl)\n";
  my $header = <$fh>;
  die "$file: empty\n" unless defined $header;
  $header =~ s/\r?\n$//;
  my @columns = split /\t/, $header, -1;
  my %index;
  foreach my $i (0 .. $#columns) {
    $index{ $columns[$i] } = $i;
  }
  die "$file: no sample_id column\n" unless defined $index{sample_id};
  my (@samples, %seen);
  while (my $line = <$fh>) {
    $line =~ s/\r?\n$//;
    next if $line eq '';
    my @cells = split /\t/, $line, -1;
    my $id = $cells[ $index{sample_id} ];
    die "$file: sample $id listed twice\n" if $seen{$id}++;
    my $bam = defined $index{bam} ? ($cells[ $index{bam} ] // '') : '';
    if ($bam eq '') {
      die "$file: sample_id '$id' does not end in .<N>, and there is no bam column to name its BAM\n"
        unless $id =~ /\.(\d+)$/;
      die "--alignments is needed to find $id\'s BAM\n" unless $alignments;
      $bam = "$alignments/$1/$1.Aligned.sortedByCoord.out.bam";
    }
    die "$id: no BAM at $bam\n" unless -s $bam;
    push @samples, { id => $id, bam => $bam };
  }
  close $fh;
  die "$file: no samples\n" unless @samples;
  return @samples;
}

## One featureCounts run for one strand setting, reused when nothing changed. Returns
## { counts => {bam => {gene => n}}, lengths => {gene => bp}, summary => {bam => {status => n, _total}}, statuses => [...] }.
sub run_featurecounts {
  my ($opt, $work, $strand, $samples) = @_;
  my $out = "$work/fc_s$strand.txt";
  my (@bams, @bam_keys);
  foreach my $sample (@$samples) {
    push @bams, $sample->{bam};
    push @bam_keys, "bam $sample->{bam} " . (stat $sample->{bam})[9];
  }
  my $key = join("\n", 'gtf ' . $opt->{gtf}, 'gtf_size ' . (-s $opt->{gtf}), 'gtf_mtime ' . (stat $opt->{gtf})[9],
                 'fixed ' . join(' ', @FC_FIXED), "strand $strand", @bam_keys) . "\n";
  my $key_file = "$out.key";
  my $reuse = !$opt->{recount} && -s $out && -s "$out.summary" && -s $key_file && read_text($key_file) eq $key;
  if ($reuse) {
    print STDERR "featureCounts -s $strand: reusing $out\n";
  } else {
    print STDERR "featureCounts -s $strand: counting " . scalar(@bams) . " BAM(s)\n";
    unlink $key_file, "$out.layout";
    my $log = "$out.log";
    ## Single-end first. featureCounts refuses a paired-end BAM without -p and a single-end BAM with it,
    ## so its own refusal tells the layout: paired BAMs are counted with -p --countReadPairs (one count
    ## per fragment). A bundle mixing the two stops here.
    my $layout = 'single';
    my $status = featurecounts_once($opt, $strand, $out, $log, \@bams, []);
    if ($status != 0 && read_text($log) =~ /Paired-end reads were detected/i) {
      $layout = 'paired';
      $status = featurecounts_once($opt, $strand, $out, $log, \@bams, \@FC_PAIRED);
      if ($status != 0 && read_text($log) =~ /Single-end reads were detected/i) {
        die "featureCounts -s $strand: this bundle mixes single-end and paired-end BAMs; "
          . "make one bundle per library layout\n";
      }
    }
    if ($status != 0) {
      my @lines = split /\n/, read_text($log);
      my $first = @lines > 8 ? @lines - 8 : 0;
      my $shown = '';
      foreach my $line (@lines[$first .. $#lines]) {
        $shown .= "  | $line\n";
      }
      die "featureCounts -s $strand failed (exit $status); $log ends:\n$shown";
    }
    write_file("$out.layout", "$layout\n");
    write_file($key_file, $key);
  }
  my $result = parse_featurecounts($out, \@bams);
  $result->{layout} = -s "$out.layout" ? (read_text("$out.layout") =~ /paired/ ? 'paired' : 'single') : 'single';
  return $result;
}

## One featureCounts call; returns its exit status (0 = success).
sub featurecounts_once {
  my ($opt, $strand, $out, $log, $bams, $extra) = @_;
  my @command = ($opt->{featurecounts}, @FC_FIXED, @$extra, '-s', $strand, '-T', $opt->{threads},
                 '-a', $opt->{gtf}, '-o', $out, @$bams);
  my @quoted;
  foreach my $word (@command) {
    push @quoted, shell_quote($word);
  }
  system(join(' ', @quoted) . ' > ' . shell_quote($log) . ' 2>&1');
  return $? >> 8;
}

sub parse_featurecounts {
  my ($out, $bams) = @_;
  my (%counts, %lengths, %summary, @statuses);
  open my $fh, '<', $out or die "Cannot read $out: $!\n";
  my @columns;
  while (my $line = <$fh>) {
    next if $line =~ /^#/;
    chomp $line;
    my @cells = split /\t/, $line, -1;
    if (!@columns) {
      @columns = @cells;
      die "$out: unexpected header\n" unless $columns[0] eq 'Geneid' && $columns[5] eq 'Length';
      my %have;
      foreach my $column (@columns[6 .. $#columns]) {
        $have{$column} = 1;
      }
      foreach my $bam (@$bams) {
        die "$out: no column for $bam (stale output? rerun with --recount)\n" unless $have{$bam};
      }
      next;
    }
    my $gene = $cells[0];
    $lengths{$gene} = $cells[5];
    foreach my $i (6 .. $#columns) {
      $counts{ $columns[$i] }{$gene} = $cells[$i];
    }
  }
  close $fh;
  open my $sh, '<', "$out.summary" or die "Cannot read $out.summary: $!\n";
  my $header = <$sh>;
  chomp $header;
  my @summary_columns = split /\t/, $header, -1;
  while (my $line = <$sh>) {
    chomp $line;
    my @cells = split /\t/, $line, -1;
    my $status = $cells[0];
    push @statuses, $status;
    foreach my $i (1 .. $#summary_columns) {
      $summary{ $summary_columns[$i] }{$status} = $cells[$i];
      $summary{ $summary_columns[$i] }{_total} += $cells[$i];
    }
  }
  close $sh;
  return { counts => \%counts, lengths => \%lengths, summary => \%summary, statuses => \@statuses };
}

## The strand setting the counts point to, or undef when they are ambiguous.
sub auto_strand {
  my ($share) = @_;
  my ($forward, $reverse) = ($share->{1}, $share->{2});
  my ($high, $low) = $forward >= $reverse ? ($forward, $reverse) : ($reverse, $forward);
  return undef if $high == 0;
  return ($forward >= $reverse ? 1 : 2) if $low == 0 || $high / $low >= $STRANDED_RATIO;
  return 0 if $high / $low <= $UNSTRANDED_RATIO;
  return undef;
}

## Genome folder and STAR version from the first sample's Log.out (beside its BAM).
sub star_facts {
  my ($sample) = @_;
  my %facts = (genome => '', version => '');
  ## only a STAR-named BAM has its Log.out beside it (a BAM from a samples.tsv bam column may not)
  (my $log = $sample->{bam}) =~ s/Aligned\.sortedByCoord\.out\.bam$/Log.out/ or return \%facts;
  open my $fh, '<', $log or return \%facts;
  while (my $line = <$fh>) {
    $facts{version} = $1 if $facts{version} eq '' && $line =~ /^STAR version=(\S+)/;
    if ($line =~ /^genomeDir\s+(\S+)/) {
      $facts{genome} = $1;
      last;
    }
  }
  close $fh;
  return \%facts;
}

sub featurecounts_version {
  my ($program) = @_;
  my $text = `$program -v 2>&1`;
  return $text =~ /featureCounts\s+v?(\S+)/ ? $1 : '';
}

sub md5_of {
  my ($file) = @_;
  open my $fh, '<', $file or die "Cannot read $file: $!\n";
  binmode $fh;
  my $digest = Digest::MD5->new->addfile($fh)->hexdigest;
  close $fh;
  return $digest;
}

sub read_json_if_present {
  my ($file) = @_;
  return {} unless -s $file;
  my $data = eval { decode_json(read_text($file)) };
  die "$file exists but is not valid JSON ($@); fix or remove it\n" unless ref $data eq 'HASH';
  return $data;
}

sub indented_lines {
  my ($lines) = @_;
  my $text = '';
  foreach my $line (@$lines) {
    $text .= "  $line\n";
  }
  return $text;
}

sub pct {
  my ($share) = @_;
  return sprintf('%.1f', 100 * $share);
}

sub shell_quote {
  my ($text) = @_;
  $text =~ s/'/'\\''/g;
  return "'$text'";
}

sub read_text {
  my ($path) = @_;
  open my $fh, '<', $path or die "Cannot read $path: $!\n";
  local $/;
  my $text = <$fh>;
  close $fh;
  return $text;
}

sub write_file {
  my ($path, $text) = @_;
  open my $fh, '>', "$path.tmp" or die "Cannot write $path.tmp: $!\n";
  print $fh $text;
  close $fh or die "Cannot write $path.tmp: $!\n";
  rename "$path.tmp", $path or die "Cannot rename $path.tmp: $!\n";
}

main();
