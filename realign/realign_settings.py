"""Settings for the realign/ Python scripts: read from expression.conf (bash KEY=value lines, $VAR allowed),
the same file make_bundle.sh uses. Found as -c FILE / --conf FILE on the command line (taken out of sys.argv),
else ./expression.conf in the folder you run from: the same rules as lib/conf.sh in every MOOP tool repo.
See expression.conf.example (section "realign/")."""
import os
import subprocess
import sys


def find_conf(name='expression.conf'):
    """-c FILE, --conf FILE or --conf=FILE anywhere in sys.argv (removed from it), else ./<name>."""
    conf, rest, args = None, [], sys.argv[1:]
    while args:
        a = args.pop(0)
        if a in ('-c', '--conf'):
            if not args:
                raise SystemExit(f'ERROR: {a} needs a file name')
            conf = args.pop(0)
        elif a.startswith('--conf='):
            conf = a[len('--conf='):]
        else:
            rest.append(a)
    sys.argv[1:] = rest
    if conf is None:
        conf = os.path.join(os.getcwd(), name)
        if not os.path.isfile(conf):
            raise SystemExit(f'ERROR: no settings file: give -c FILE, or run from the folder that has {name} '
                             '(see expression.conf.example)')
    if not os.path.isfile(conf):
        raise SystemExit(f'ERROR: cannot read settings file {conf}')
    conf = os.path.abspath(conf)
    print(f'config: {conf}', file=sys.stderr)
    return conf


def load(*keys):
    conf = find_conf()
    script = 'source "$1" >/dev/null; shift; for key; do printf "%s\\0" "${!key:-}"; done'
    result = subprocess.run(['bash', '-c', script, 'bash', conf, *keys],
                            capture_output=True, text=True, check=True)
    values = dict(zip(keys, result.stdout.split('\0')))
    missing = [key for key in keys if not values.get(key)]
    if missing:
        raise SystemExit(f'ERROR: set {", ".join(missing)} in {conf} (see expression.conf.example)')
    return values
