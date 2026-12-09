"""Settings for the realign/ Python scripts: read from expression.conf (bash KEY=value lines, $VAR allowed),
the same file make_bundle.sh uses. Found as $EXPRESSION_CONF, else ./expression.conf in the folder you run from.
See expression.conf.example (section "realign/")."""
import os
import subprocess


def load(*keys):
    conf = os.environ.get('EXPRESSION_CONF') or os.path.join(os.getcwd(), 'expression.conf')
    if not os.path.isfile(conf):
        raise SystemExit(f'ERROR: no settings file {conf} (run from the working folder, or set EXPRESSION_CONF; '
                         'see expression.conf.example)')
    script = 'source "$1" >/dev/null; shift; for key; do printf "%s\\0" "${!key:-}"; done'
    result = subprocess.run(['bash', '-c', script, 'bash', conf, *keys],
                            capture_output=True, text=True, check=True)
    values = dict(zip(keys, result.stdout.split('\0')))
    missing = [key for key in keys if not values.get(key)]
    if missing:
        raise SystemExit(f'ERROR: set {", ".join(missing)} in {conf} (see expression.conf.example)')
    return values
