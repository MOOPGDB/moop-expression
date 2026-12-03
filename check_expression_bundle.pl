#!/usr/bin/env perl
# Check expression bundles before they are shipped: the rules the web site's code applies
# (notes/EXPRESSION_CHECKER_FROM_WEB_2026-12-02.md, from lib/expression_functions.php) plus the spec
# (notes/EXPRESSION_BUNDLE_SPEC.md). Read-only.
#
#   check_expression_bundle.pl <bundle_dir> [<bundle_dir> ...]
#   check_expression_bundle.pl --gene-set <gene_set_dir>        every <gene_set_dir>/expression/*/
#
# A bundle is <gene_set_dir>/expression/<experiment>/. The gene set's gene ids are the root features of
# <gene_set_dir>/features.tsv (what the site loads), or --features <file>.
#
# ERROR   = the site hides the experiment, or a gene's page shows nothing or breaks, with no message.
# WARNING = works, but someone should look.
# Exit 1 when any bundle has an ERROR (copy2moop refuses to ship); warnings alone exit 0.
#
# Rule numbers follow the web note. Rule 22's recomputation of TPM from counts needs gene lengths, which a
# bundle does not carry; it checks instead that a gene counted 0 has TPM 0 and a counted gene has TPM > 0.
use strict;
use warnings;
use Getopt::Long;
use JSON::PP;

my $ACCESS_LEVELS = qr/^(?:PUBLIC|COLLABORATOR|IP_IN_RANGE|ADMIN)$/;
my $UNIT_OK       = qr/^[A-Za-z][A-Za-z0-9 .\/-]{0,11}$/;
my $VALUE_OK      = qr/^(?:|NA|(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)$/;
my $EXAMPLES      = 5;
## rule 24: a `time` cell the site reads (lib/expression_functions.php moop_expression_hours(), web note
## notes/EXPRESSION_TIME_COLUMN_FROM_WEB_2026-12-03.md): a number then a unit, optional space, any case
my $TIME_READABLE = qr/^\s*-?\d+(?:\.\d+)?\s*(?:hpf|h|hr|hrs|hours?|min|mins|minutes?|dpf|d|days?)\s*$/i;
## ... and a group or stage that mentions a time (so the experiment looks like a time course)
my $TIME_MENTION  = qr/\d+\s*(?:hpf|dpf|h|min)\b/i;

main();

sub main {
  my ($gene_set_dir, $features_file, $help);
  GetOptions('gene-set=s' => \$gene_set_dir, 'features=s' => \$features_file, 'help' => \$help)
    or usage(1);
  usage(0) if $help;
  my @bundles = @ARGV;
  if (defined $gene_set_dir) {
    $gene_set_dir =~ s{/+$}{};
    opendir my $dh, "$gene_set_dir/expression" or die "No expression folder in $gene_set_dir\n";
    foreach my $entry (sort readdir $dh) {
      next if $entry =~ /^\./;
      push @bundles, "$gene_set_dir/expression/$entry" if -d "$gene_set_dir/expression/$entry";
    }
    closedir $dh;
  }
  usage(1) unless @bundles;

  my %gene_cache;
  my ($bundles_with_errors, $total_errors, $total_warnings) = (0, 0, 0);
  foreach my $bundle (@bundles) {
    $bundle =~ s{/+$}{};
    (my $gs_dir = $bundle) =~ s{/expression/[^/]+$}{};
    my $features = $features_file // "$gs_dir/features.tsv";
    $gene_cache{$features} //= read_gene_ids($features);
    my $report = check_bundle($bundle, $gene_cache{$features});
    print_report($bundle, $report);
    $bundles_with_errors++ if @{ $report->{errors} };
    $total_errors   += @{ $report->{errors} };
    $total_warnings += @{ $report->{warnings} };
  }
  printf "\n%d bundle(s): %d with errors (%d error(s)), %d warning(s)\n",
    scalar(@bundles), $bundles_with_errors, $total_errors, $total_warnings;
  exit($bundles_with_errors ? 1 : 0);
}

sub usage {
  my ($status) = @_;
  open my $fh, '<', $0 or die;
  while (my $line = <$fh>) {
    last unless $line =~ /^#/;
    next if $line =~ /^#!/;
    $line =~ s/^# ?//;
    print $line;
  }
  exit $status;
}

## Gene uniquenames: root features (no parent) of features.tsv.
sub read_gene_ids {
  my ($file) = @_;
  open my $fh, '<', $file or die "Cannot read gene set features $file: $!\n";
  my %genes;
  while (my $line = <$fh>) {
    next if $line =~ /^#/;
    chomp $line;
    my @cells = split /\t/, $line, -1;
    next unless @cells >= 3;
    $genes{ $cells[0] } = 1 if $cells[2] eq '';
  }
  close $fh;
  die "$file: no root (gene) features\n" unless %genes;
  return \%genes;
}

sub check_bundle {
  my ($bundle, $genes) = @_;
  my $report = { errors => [], warnings => [], notes => [] };
  my $error   = sub { push @{ $report->{errors} },   join('', @_) };
  my $warning = sub { push @{ $report->{warnings} }, join('', @_) };
  my $note    = sub { push @{ $report->{notes} },    join('', @_) };

  ## experiment.json (rules 1, 2, 15, 16, 19)
  my $experiment;
  my $json_file = "$bundle/experiment.json";
  if (!-e $json_file) {
    $error->('1: experiment.json missing');
  } else {
    my $text = read_text($json_file);
    $experiment = eval { decode_json($text) };
    if (!defined $experiment) {
      $error->('1: experiment.json is not valid JSON');
    } elsif (ref $experiment ne 'HASH') {
      $error->('1: experiment.json is not an object');
      undef $experiment;
    }
  }
  my $unit = 'TPM';
  if ($experiment) {
    my $label = $experiment->{label};
    $error->('2: experiment.json has no label') if !defined $label || ref $label || $label !~ /\S/;
    if (exists $experiment->{detect_threshold} && defined $experiment->{detect_threshold}) {
      my $threshold = $experiment->{detect_threshold};
      ## a JSON string, even "1", is read as 0 by the page
      my $is_number = !ref $threshold && JSON::PP->new->allow_nonref->encode($threshold) !~ /^"/;
      $error->("15: detect_threshold is not a number: ", JSON::PP->new->allow_nonref->encode($threshold))
        unless $is_number;
    }
    my $access = $experiment->{access_level};
    if (!defined $access || $access !~ $ACCESS_LEVELS) {
      $warning->('16: access_level ', (defined $access ? "'$access'" : 'missing'),
                 ' -- the experiment is ADMINS-ONLY until an admin sets it on the site (metadata/access_rules.json)');
    }
    if (defined $experiment->{unit}) {
      if ($experiment->{unit} =~ $UNIT_OK) {
        $unit = $experiment->{unit};
      } else {
        $warning->("19: unit '$experiment->{unit}' is not a short unit name; the site shows TPM");
      }
    }
  }

  ## tpm.tsv (rules 3, 9-14)
  my $tpm_file = "$bundle/tpm.tsv";
  my $tpm;
  if (-e "$tpm_file.gz" && !-e $tpm_file) {
    $error->('14: tpm.tsv is compressed (tpm.tsv.gz); the page reads plain text');
  } elsif (!-r $tpm_file) {
    $error->('3: tpm.tsv missing or unreadable');
  } else {
    $tpm = read_matrix($tpm_file, 'tpm.tsv', $error, $warning, $genes, 1);
  }

  ## samples.tsv (rules 4-7, 18)
  my $samples_file = "$bundle/samples.tsv";
  if (!-e $samples_file) {
    $error->('4: samples.tsv missing');
  } else {
    check_samples($samples_file, $tpm, $error, $warning);
  }

  ## counts.tsv (rule 21, part of 22)
  my $counts;
  if (!-e "$bundle/counts.tsv") {
    $warning->('21: counts.tsv absent (required by the spec; no page reads it)');
  } elsif ($tpm) {
    $counts = read_matrix("$bundle/counts.tsv", 'counts.tsv', $error, $warning, $genes, 0);
  }

  ## column sums and count/value agreement (rule 22), when the unit sums to a million per sample (TPM, CPM)
  if ($tpm && ($unit eq 'TPM' || $unit eq 'CPM')) {
    my @bad_sums;
    foreach my $index (0 .. $#{ $tpm->{samples} }) {
      my $sum = $tpm->{sums}[$index];
      push @bad_sums, sprintf('%s %.0f', $tpm->{samples}[$index], $sum) if abs($sum - 1e6) > 1e3;
    }
    $warning->("22: $unit column sum not ~1,000,000 (+-0.1%): ", examples(\@bad_sums)) if @bad_sums;
    if ($counts) {
      check_counts_vs_tpm($counts, $tpm, $warning);
    }
  }

  ## coverage (rule 17)
  if ($tpm) {
    my $n_genes = scalar keys %$genes;
    my $with_row = $tpm->{known_ids};
    my $share = $n_genes ? 100 * $with_row / $n_genes : 0;
    $note->(sprintf('%d samples, %d rows, %d of %d genes have a row (%.1f%%)',
                    scalar @{ $tpm->{samples} }, $tpm->{rows}, $with_row, $n_genes, $share));
    $warning->(sprintf('17: only %.1f%% of the gene set\'s genes have a row', $share)) if $share < 50;
  }

  ## qc.tsv (rule 23)
  check_qc("$bundle/qc.tsv", $warning) if -e "$bundle/qc.tsv";
  return $report;
}

## Reads a gene x sample matrix the way the page does: line 1 is the header and must start with the id
## column; every row parsed. Returns { samples, columns => {sample => index}, rows, known_ids, sums,
## values => {gene => [cells]} } or undef when the header is unusable.
sub read_matrix {
  my ($file, $name, $error, $warning, $genes, $is_tpm) = @_;
  open my $fh, '<', $file or do { $error->("3: cannot read $name: $!"); return undef; };
  my $header = <$fh>;
  if (!defined $header) {
    $error->("3: $name is empty");
    return undef;
  }
  $header =~ s/\r?\n$//;
  my @head = split /\t/, $header, -1;
  if ($header =~ /^#/) {
    $error->("9: $name line 1 is a comment, not the header (the page takes line 1 as the header)");
    return undef;
  }
  if ($head[0] ne 'gene_id') {
    $error->("9: $name header does not start with gene_id (first cell '$head[0]'); an R write.table() header "
           . '(one cell short) loses the first sample');
  }
  if ($header =~ /"/) {
    $error->("10: $name header has quotes");
  }
  my @samples = @head[1 .. $#head];
  if (!@samples) {
    $error->("3: $name header has no sample columns");
    return undef;
  }
  my (%seen, @duplicates, @unknown, @short, @bad_values, @quoted, @unsorted);
  my @sums = (0) x @samples;
  my ($rows, $known, $previous) = (0, 0, undef);
  my %values;
  while (my $line = <$fh>) {
    $line =~ s/\r?\n$//;
    next if $line eq '';
    $rows++;
    my @cells = split /\t/, $line, -1;
    my $id = $cells[0];
    if (@cells != @head) {
      push @short, "$id (" . scalar(@cells) . ' cells, header ' . scalar(@head) . ')';
      next;
    }
    push @quoted, $id if $line =~ /"/;
    if ($seen{$id}++) {
      push @duplicates, $id;
      next;
    }
    if ($genes->{$id}) {
      $known++;
    } else {
      push @unknown, $id;
    }
    push @unsorted, "$previous > $id" if defined $previous && ($previous cmp $id) > 0;
    $previous = $id;
    foreach my $index (1 .. $#cells) {
      my $cell = $cells[$index];
      if ($cell !~ $VALUE_OK) {
        push @bad_values, "$id/$head[$index]='$cell'";
        next;
      }
      $sums[ $index - 1 ] += $cell if $cell ne '' && $cell ne 'NA';
    }
    $values{$id} = [ @cells[1 .. $#cells] ];
  }
  close $fh;
  $error->("12: $name rows with the wrong number of cells: " . examples(\@short)) if @short;
  $error->("10: $name rows with quotes: " . examples(\@quoted)) if @quoted;
  $error->("13: $name ids listed twice (the page uses the first): " . examples(\@duplicates)) if @duplicates;
  $error->("11: $name values not empty, NA or a non-negative number: " . examples(\@bad_values)) if @bad_values;
  if (@unknown) {
    my $message = sprintf('%s ids that are not genes of the gene set: %d of %d (no data on those genes\' pages): %s',
                          $name, scalar @unknown, $rows, examples(\@unknown));
    $is_tpm ? $error->("8: $message") : $warning->("8: $message");
  }
  $warning->("20: $name rows not byte-sorted: " . examples(\@unsorted)) if @unsorted;
  return { samples => \@samples, rows => $rows, known_ids => $known, sums => \@sums, values => \%values };
}

sub check_samples {
  my ($file, $tpm, $error, $warning) = @_;
  open my $fh, '<', $file or do { $error->("4: cannot read samples.tsv: $!"); return; };
  my $header = <$fh>;
  if (!defined $header) {
    $error->('4: samples.tsv is empty');
    return;
  }
  $header =~ s/\r?\n$//;
  my @head = split /\t/, $header, -1;
  my ($id_col, $group_col, $time_col, $stage_col);
  foreach my $index (0 .. $#head) {
    $id_col    = $index if lc $head[$index] eq 'sample_id';
    $group_col = $index if lc $head[$index] eq 'group';
    $time_col  = $index if lc $head[$index] eq 'time';
    $stage_col = $index if lc $head[$index] eq 'stage';
  }
  if (!defined $id_col || !defined $group_col) {
    $error->('5: samples.tsv header lacks ' . join(' and ', (defined $id_col ? () : 'sample_id'),
                                                          (defined $group_col ? () : 'group')));
    return;
  }
  my %in_tpm;
  if ($tpm) {
    foreach my $sample (@{ $tpm->{samples} }) {
      $in_tpm{$sample} = 1;
    }
  }
  my (%listed, @not_in_tpm, @twice, @no_group, @time_unread);
  while (my $line = <$fh>) {
    $line =~ s/\r?\n$//;
    next if $line eq '';
    my @cells = split /\t/, $line, -1;
    my $id = $cells[$id_col] // '';
    push @twice, $id if $listed{$id}++;
    push @not_in_tpm, $id if $tpm && !$in_tpm{$id};
    push @no_group, $id if ($cells[$group_col] // '') !~ /\S/;
    ## rule 24: the group or stage names a time, but `time` is missing or not readable
    my $mentions = ($cells[$group_col] // '') =~ $TIME_MENTION
                   || (defined $stage_col && ($cells[$stage_col] // '') =~ $TIME_MENTION);
    my $time = defined $time_col ? ($cells[$time_col] // '') : '';
    push @time_unread, $id if $mentions && $time !~ $TIME_READABLE;
  }
  close $fh;
  $error->('6: samples.tsv names samples that are not tpm.tsv columns: ' . examples(\@not_in_tpm)) if @not_in_tpm;
  $error->('6: samples.tsv names a sample twice: ' . examples(\@twice)) if @twice;
  if ($tpm) {
    my @missing;
    foreach my $sample (@{ $tpm->{samples} }) {
      push @missing, $sample unless $listed{$sample};
    }
    $error->('7: tpm.tsv columns not listed in samples.tsv: ' . examples(\@missing)) if @missing;
  }
  $warning->('18: samples with an empty group (shown under their own name): ' . examples(\@no_group)) if @no_group;
  $warning->(sprintf("24: looks like a time course but `time` is %s for %d sample(s) -- the site will draw bars "
                     . "(time = a number and a unit: 24hpf, 80min, 5 dpf): %s",
                     defined $time_col ? 'missing/unreadable' : 'not a column', scalar(@time_unread), examples(\@time_unread)))
    if @time_unread;
}

## Part of rule 22: same samples and genes as tpm.tsv; a gene counted 0 has TPM 0, a counted gene TPM > 0.
sub check_counts_vs_tpm {
  my ($counts, $tpm, $warning) = @_;
  if (join("\t", @{ $counts->{samples} }) ne join("\t", @{ $tpm->{samples} })) {
    $warning->('22: counts.tsv and tpm.tsv have different sample columns');
    return;
  }
  my (@disagree, @missing);
  foreach my $gene (sort keys %{ $tpm->{values} }) {
    my $count_row = $counts->{values}{$gene};
    if (!$count_row) {
      push @missing, $gene;
      next;
    }
    my $tpm_row = $tpm->{values}{$gene};
    foreach my $index (0 .. $#$tpm_row) {
      my ($count, $value) = ($count_row->[$index], $tpm_row->[$index]);
      next if $value eq 'NA' || $value eq '' || $count eq '';
      if (($count == 0) != ($value == 0)) {
        push @disagree, "$gene/$tpm->{samples}[$index] count $count tpm $value";
      }
    }
  }
  $warning->('22: genes in tpm.tsv but not counts.tsv: ' . examples(\@missing)) if @missing;
  ## TPM is written to 3 decimals: a count of 1 on a long gene in a deep library can round to 0.000
  my @real;
  foreach my $entry (@disagree) {
    push @real, $entry unless $entry =~ /count [1-9]\d* tpm 0(?:\.0+)?$/;
  }
  $warning->('22: count and TPM disagree on zero: ' . examples(\@real)) if @real;
}

## Rule 23: a sample assigned far less than the bundle's others (the wrong-strand case: 3-7% vs ~40%).
sub check_qc {
  my ($file, $warning) = @_;
  open my $fh, '<', $file or return;
  my $header = <$fh>;
  return unless defined $header;
  chomp $header;
  my @head = split /\t/, $header, -1;
  my ($id_col, $pct_col);
  foreach my $index (0 .. $#head) {
    $id_col  = $index if $head[$index] eq 'sample_id';
    $pct_col = $index if $head[$index] eq 'pct_assigned';
  }
  return unless defined $id_col && defined $pct_col;
  my @shares;
  while (my $line = <$fh>) {
    chomp $line;
    my @cells = split /\t/, $line, -1;
    push @shares, [ $cells[$id_col], $cells[$pct_col] ] if ($cells[$pct_col] // '') =~ /^[\d.]+$/;
  }
  close $fh;
  return unless @shares >= 2;
  my @values;
  foreach my $share (@shares) {
    push @values, $share->[1];
  }
  my @sorted = sort { $a <=> $b } @values;
  my $median = $sorted[ int(@sorted / 2) ];
  my @low;
  foreach my $share (@shares) {
    push @low, "$share->[0] $share->[1]%" if $share->[1] < 10 || $share->[1] < $median / 2;
  }
  $warning->(sprintf('23: samples assigned far below the others (median %.1f%%): %s', $median, examples(\@low)))
    if @low;
}

sub examples {
  my ($list) = @_;
  my $n = scalar @$list;
  my $shown = join(', ', @{$list}[0 .. ($n > $EXAMPLES ? $EXAMPLES - 1 : $n - 1)]);
  return $n > $EXAMPLES ? "$shown, ... ($n in all)" : $shown;
}

sub print_report {
  my ($bundle, $report) = @_;
  my $status = @{ $report->{errors} } ? 'ERROR' : @{ $report->{warnings} } ? 'WARN ' : 'OK   ';
  (my $name = $bundle) =~ s{.*/}{};
  print "$status $name\n";
  foreach my $line (@{ $report->{notes} }) {
    print "        $line\n";
  }
  foreach my $line (@{ $report->{errors} }) {
    print "  ERROR   $line\n";
  }
  foreach my $line (@{ $report->{warnings} }) {
    print "  WARNING $line\n";
  }
}

sub read_text {
  my ($file) = @_;
  open my $fh, '<', $file or die "Cannot read $file: $!\n";
  local $/;
  my $text = <$fh>;
  close $fh;
  return $text;
}
